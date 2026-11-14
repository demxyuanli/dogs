//! Pcurve conversion and edge bookkeeping for `FixGap2d`.

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::convert::ParameterisationType;
use occt_core::kernel::geomabs::Shape;
use occt_core::precision::PCONFUSION;
use occt_geom::approx::ApproxCurve2d;
use occt_geom::approx_same_parameter::{u_resolution, v_resolution};
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::{curve_to_bspline_curve_bspl, DEFAULT_PARAMETERISATION};
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::iterator::cumulated_children;
use crate::shape::{Edge, Face, Vertex};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::transfer_params::copy_nm_vertex_edge;
use crate::tgeometry::{GeometryRegistry, VertexGeom};
pub(super) fn empty_copied_vertex_tol(v: &Vertex, tol: f64) -> Vertex {
    let mut nv = Vertex::new();
    let p = BRepTool::vertex_point(v);
    nv.set_point(p);
    nv.set_tolerance(tol);
    nv.0.set_orientation(v.0.orientation());
    nv.0.set_location(v.0.location());
    let _ = VertexGeom {
        point: p,
        tolerance: tol,
    };
    nv
}

pub(super) fn set_pcurve_range(edge: &Edge, face: &Face, first: f64, last: f64) {
    let key = GeometryRegistry::shape_key(&face.0);
    GeometryRegistry::global().set_pcurve_range(&edge.0, key, first, last);
}

pub(super) fn keep_nm_vertices(ctx: &mut SharedReShape, old_e: &Edge, new_e: &Edge) {
    for child in cumulated_children(&old_e.0) {
        if child.shape_type() != ShapeType::Vertex {
            continue;
        }
        let ori = child.orientation();
        if ori != Orientation::Internal && ori != Orientation::External {
            continue;
        }
        let Some(old_v) = Vertex::wrap(child.clone()) else {
            continue;
        };
        if let Some(anew) = copy_nm_vertex_edge(&old_v, new_e, old_e) {
            ctx.replace(&old_v.0, &anew.0);
        }
    }
}

pub(super) fn convert_pcurve_to_bsp(
    pc: &dyn Curve2d,
    first: f64,
    last: f64,
    face: &Face,
    analyzer_precision: f64,
) -> Option<Geom2dBSplineCurve> {
    if let Some(mut bsp) = pc.bspline_copy2d() {
        let mut fbsp = bsp.first_parameter();
        let mut lbsp = bsp.last_parameter();
        let mut segment = false;
        if first > fbsp {
            fbsp = first;
            segment = true;
        }
        if last < lbsp {
            lbsp = last;
            segment = true;
        }
        if segment {
            let _ = bsp.segment(fbsp, lbsp, PCONFUSION);
        }
        return Some(bsp);
    }
    if pc.gp_circ2d().is_some()
        || pc.gp_elips2d().is_some()
        || pc.gp_hypr2d().is_some()
        || pc.gp_parab2d().is_some()
    {
        let surf = BRepTool::face_surface(face)?;
        let tolu = u_resolution(surf.as_ref(), analyzer_precision);
        let tolv = v_resolution(surf.as_ref(), analyzer_precision);
        let c: Arc<dyn Curve2d> = Arc::from(pc.clone_dyn());
        let conv = ApproxCurve2d::new(c, first, last, tolu, tolv, Shape::C1, 9, 1000).ok()?;
        if conv.is_done() || conv.has_result() {
            return conv.curve().cloned();
        }
        return None;
    }
    let trimmed: Arc<dyn Curve2d> = if !pc.is_periodic() {
        let f = first.max(pc.first_parameter());
        let l = last.min(pc.last_parameter());
        Arc::new(Geom2dTrimmedCurve::new(Arc::from(pc.clone_dyn()), f, l))
    } else {
        Arc::new(Geom2dTrimmedCurve::new(
            Arc::from(pc.clone_dyn()),
            first,
            last,
        ))
    };
    curve_to_bspline_curve_bspl(trimmed.as_ref(), DEFAULT_PARAMETERISATION)
        .or_else(|| curve_to_bspline_curve_bspl(trimmed.as_ref(), ParameterisationType::TgtThetaOver2))
}

pub(super) fn domain_for_pcurve(pc: &dyn Curve2d, first: f64, last: f64, reversed: bool) -> (f64, f64) {
    let mut domfirst = first;
    let mut domlast = last;
    if pc.bspline_poles2d().is_some() || pc.bezier_nb_poles().is_some() {
        domfirst = pc.first_parameter();
        domlast = pc.last_parameter();
    } else if pc.gp_lin2d().is_some() || pc.gp_parab2d().is_some() || pc.gp_hypr2d().is_some() {
        let diff = domlast - domfirst;
        if reversed {
            domfirst -= 10.0 * diff;
        } else {
            domlast += 10.0 * diff;
        }
    } else if pc.gp_circ2d().is_some() || pc.gp_elips2d().is_some() {
        domfirst = 0.0;
        domlast = TAU;
    }
    (domfirst, domlast)
}

