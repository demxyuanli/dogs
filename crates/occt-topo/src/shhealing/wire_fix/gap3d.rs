//! `ShapeFix_Wire::FixGap3d` (`ShapeFix_Wire_1.cxx:154-861`).

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use occt_core::convert::ParameterisationType;
use occt_core::gp::GpPnt;
use occt_core::kernel::geomabs::Shape;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::approx::ApproxCurve3d;
use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::convert_bspl::{bspline_copy, curve_to_bspline_curve};
use occt_geom::curve::Curve;
use occt_geom::extrema_pc::extrema_ext_pc_range;
use occt_geom::geom_api::ExtremaCurveCurve;
use occt_geom::trimmed::GeomTrimmedCurveBasis;
use occt_geom2d::curve::Curve2d;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::iterator::cumulated_children;
use crate::shape::{Edge, Vertex, Wire};
use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_FAIL1, SHAPEEXTEND_FAIL2, SHAPEEXTEND_OK};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::shape_build_edge::ShapeBuildEdge;
use crate::shhealing::transfer_params::copy_nm_vertex_edge;
use crate::shhealing::wire_fix::{
    copy_replace_vertices_with, first_vertex, last_vertex, wire_edges_nb, wire_set_edge_composed,
    WireFixModes,
};
use crate::tgeometry::{EdgeGeom, GeometryRegistry, VertexGeom};
use crate::topo_tools::is_same;

use super::gaps::{adjust_on_periodic3d, peel_curve3d};
use super::reorder_connected::wiredata_storage_index;

/// `ShapeFix_Wire::FixGap3d` (`cxx:154-861`).
///
/// Returns `myLastFixStatus` bits (caller ORs into `myStatusGaps3d`).
pub fn fix_gap3d(
    wire: &mut Wire,
    ctx: &mut SharedReShape,
    precision: f64,
    num: usize,
    convert: bool,
    _modes: &WireFixModes,
) -> i32 {
    let mut last = SHAPEEXTEND_OK;
    let nb = wire_edges_nb(wire);
    if nb < 1 {
        return last;
    }
    let n2 = if num > 0 { num } else { nb };
    let n1 = if n2 > 1 { n2 - 1 } else { nb };
    let edges = crate::topo_tools::edges_of_wire(wire);
    if n1 == 0 || n2 == 0 || n1 > edges.len() || n2 > edges.len() {
        last |= SHAPEEXTEND_FAIL1;
        return last;
    }

    let e1_raw = edges[n1 - 1].clone();
    let e2_raw = edges[n2 - 1].clone();
    let tmp1 = ctx.apply(&e1_raw.0);
    let tmp2 = ctx.apply(&e2_raw.0);
    let Some(e1) = Edge::wrap(tmp1) else {
        last |= SHAPEEXTEND_FAIL1;
        return last;
    };
    let Some(e2) = Edge::wrap(tmp2) else {
        last |= SHAPEEXTEND_FAIL1;
        return last;
    };

    let Some((c1_full, cfirst1, clast1)) = ShapeAnalysisEdge::curve3d(&e1) else {
        last |= SHAPEEXTEND_FAIL1;
        return last;
    };
    let Some((c2_full, cfirst2, clast2)) = ShapeAnalysisEdge::curve3d(&e2) else {
        last |= SHAPEEXTEND_FAIL1;
        return last;
    };

    let cpnt1 = c1_full.d0(clast1);
    let cpnt2 = c2_full.d0(cfirst2);
    let gap = cpnt1.distance(&cpnt2);
    if !convert && gap <= precision {
        return last;
    }

    let reversed1 = e1.0.orientation() == Orientation::Reversed;
    let reversed2 = e2.0.orientation() == Orientation::Reversed;

    let Some(v1) = last_vertex(&e1) else {
        last |= SHAPEEXTEND_FAIL1;
        return last;
    };
    let Some(v2) = first_vertex(&e2) else {
        last |= SHAPEEXTEND_FAIL1;
        return last;
    };
    let mut vpnt = if is_same(&v1.0, &v2.0) {
        BRepTool::vertex_point(&v1)
    } else {
        let p1 = BRepTool::vertex_point(&v1);
        let p2 = BRepTool::vertex_point(&v2);
        GpPnt::new(
            (p1.x() + p2.x()) * 0.5,
            (p1.y() + p2.y()) * 0.5,
            (p1.z() + p2.z()) * 0.5,
        )
    };

    let (mut first1, mut last1) = if reversed1 {
        (clast1, cfirst1)
    } else {
        (cfirst1, clast1)
    };
    let (mut first2, mut last2) = if reversed2 {
        (clast2, cfirst2)
    } else {
        (cfirst2, clast2)
    };

    let (mut c1, trimmed1, _offset1) = peel_curve3d(c1_full);
    let (mut c2, trimmed2, _offset2) = peel_curve3d(c2_full);

    let mut done1 = false;
    let mut done2 = false;

    if convert {
        if cpnt1.distance(&vpnt) < precision && cpnt2.distance(&vpnt) < precision {
            return last;
        }
        let nbcurv = if n1 == n2 { 1 } else { 2 };
        let mut bsp1: Option<GeomBSplineCurve> = None;
        let mut bsp2: Option<GeomBSplineCurve> = None;
        for j in 1..=nbcurv {
            let (c, first, last) = if j == 1 {
                if cpnt1.distance(&vpnt) < precision {
                    if n1 == n2 {
                        if cpnt2.distance(&vpnt) < precision {
                            continue;
                        }
                    } else {
                        continue;
                    }
                }
                (c1.as_ref(), first1, last1)
            } else {
                if cpnt2.distance(&vpnt) < precision {
                    continue;
                }
                (c2.as_ref(), first2, last2)
            };

            let bsp = convert_curve_to_bsp(c, first, last, precision);
            if j == 1 {
                bsp1 = bsp;
            } else {
                bsp2 = bsp;
            }
        }

        if bsp1.is_none() {
            vpnt = cpnt1;
        } else if bsp2.is_none() {
            vpnt = cpnt2;
        }

        if let Some(mut bsp) = bsp1 {
            if bsp.degree() == 1 {
                let _ = bsp.increase_degree(2);
            }
            if n1 == n2 {
                bsp.set_pole(0, vpnt);
                let np = bsp.nb_poles();
                bsp.set_pole(np - 1, vpnt);
            } else if reversed1 {
                bsp.set_pole(0, vpnt);
            } else {
                let np = bsp.nb_poles();
                bsp.set_pole(np - 1, vpnt);
            }
            first1 = bsp.first_parameter();
            last1 = bsp.last_parameter();
            c1 = Arc::new(bsp);
            done1 = true;
        }
        if let Some(mut bsp) = bsp2 {
            if bsp.degree() == 1 {
                let _ = bsp.increase_degree(2);
            }
            if reversed2 {
                let np = bsp.nb_poles();
                bsp.set_pole(np - 1, vpnt);
            } else {
                bsp.set_pole(0, vpnt);
            }
            first2 = bsp.first_parameter();
            last2 = bsp.last_parameter();
            c2 = Arc::new(bsp);
            done2 = true;
        }
    } else if n1 == n2 {
        if c1.gp_circ().is_some() || c1.gp_ellipse().is_some() {
            let diff = PI - (clast1 - cfirst2).abs() * 0.5;
            first1 -= diff;
            last1 += diff;
            done1 = true;
        }
    } else {
        let (mut domfirst1, mut domlast1) = domain_for_curve(c1.as_ref(), first1, last1, reversed1);
        let (mut domfirst2, mut domlast2) = domain_for_curve(c2.as_ref(), first2, last2, reversed2);

        let mut ipar1 = clast1;
        let mut ipar2 = cfirst2;

        let mut u1 = ipar1;
        let mut u2 = ipar2;
        if let Some((u, _)) = project_best(&vpnt, c1.as_ref(), domfirst1, domlast1) {
            u1 = u;
        }
        if let Some((u, _)) = project_best(&vpnt, c2.as_ref(), domfirst2, domlast2) {
            u2 = u;
        }
        u1 = adjust_on_periodic3d(c1.as_ref(), reversed1, first1, last1, u1);
        u2 = adjust_on_periodic3d(c2.as_ref(), !reversed2, first2, last2, u2);
        let p1 = c1.d0(u1);
        let p2 = c2.d0(u2);
        if p1.distance(&p2) <= gap
            && (cfirst1 - u1).abs() > PCONFUSION
            && (clast2 - u2).abs() > PCONFUSION
            && (((u1 > first1) && (u1 < last1))
                || ((u2 > first2) && (u2 < last2))
                || (cpnt1.distance(&p1) <= gap)
                || (cpnt2.distance(&p2) <= gap))
        {
            ipar1 = u1;
            ipar2 = u2;
            done1 = true;
            done2 = true;
        }

        if !done1 {
            if reversed1 {
                domfirst1 = ipar1;
                domlast1 = last1;
            } else {
                domfirst1 = first1;
                domlast1 = ipar1;
            }
            if reversed2 {
                domfirst2 = first2;
                domlast2 = ipar2;
            } else {
                domfirst2 = ipar2;
                domlast2 = last2;
            }

            let extr = ExtremaCurveCurve::with_ranges(
                c1.as_ref(),
                c2.as_ref(),
                domfirst1,
                domlast1,
                domfirst2,
                domlast2,
            );
            if extr.nb_extrema() > 0 {
                if let Some((uu1, uu2)) = extrema_pick_gap(
                    &extr,
                    c1.as_ref(),
                    c2.as_ref(),
                    reversed1,
                    reversed2,
                    first1,
                    last1,
                    first2,
                    last2,
                    cfirst1,
                    clast2,
                    &cpnt1,
                    &cpnt2,
                    &vpnt,
                    gap,
                ) {
                    ipar1 = uu1;
                    ipar2 = uu2;
                    done1 = true;
                    done2 = true;
                }
            }
        }

        if done1 {
            if (ipar1 - clast1).abs() <= f64::EPSILON {
                done1 = false;
            } else {
                if reversed1 {
                    first1 = ipar1;
                } else {
                    last1 = ipar1;
                }
                if trimmed1 {
                    c1 = Arc::new(GeomTrimmedCurveBasis::new(c1, first1, last1));
                }
            }
        }
        if done2 {
            if (ipar2 - cfirst2).abs() <= f64::EPSILON {
                done2 = false;
            } else {
                if reversed2 {
                    last2 = ipar2;
                } else {
                    first2 = ipar2;
                }
                if trimmed2 {
                    c2 = Arc::new(GeomTrimmedCurveBasis::new(c2, first2, last2));
                }
            }
        }
    }

    if done1 || done2 {
        let sbe = ShapeBuildEdge;
        let new_v2 = empty_copied_vertex_tol(&v2, CONFUSION);
        ctx.replace(&v2.0, &new_v2.0);
        let new_v1 = if is_same(&v1.0, &v2.0) {
            let mut v = new_v2.clone();
            v.0.set_orientation(Orientation::Reversed);
            v
        } else {
            let nv = empty_copied_vertex_tol(&v1, CONFUSION);
            ctx.replace(&v1.0, &nv.0);
            nv
        };

        if done1 {
            let new_e1 = copy_replace_vertices_with(&e1, None, Some(&new_v1));
            update_edge_curve3d(&new_e1, c1, first1, last1);
            sbe.set_range3d(&new_e1, first1, last1);
            GeometryRegistry::global().set_edge_tolerance(&new_e1.0, CONFUSION);
            GeometryRegistry::global().set_same_range(&new_e1.0, false);
            keep_nm_vertices(ctx, &e1, &new_e1);
            ctx.replace(&e1.0, &new_e1.0);
            let slot = wiredata_storage_index(wire, n1, nb);
            wire_set_edge_composed(wire, slot, &new_e1);
        }
        if done2 {
            let new_e2 = copy_replace_vertices_with(&e2, Some(&new_v2), None);
            update_edge_curve3d(&new_e2, c2, first2, last2);
            sbe.set_range3d(&new_e2, first2, last2);
            GeometryRegistry::global().set_edge_tolerance(&new_e2.0, CONFUSION);
            GeometryRegistry::global().set_same_range(&new_e2.0, false);
            keep_nm_vertices(ctx, &e2, &new_e2);
            ctx.replace(&e2.0, &new_e2.0);
            let slot = wiredata_storage_index(wire, n2, nb);
            wire_set_edge_composed(wire, slot, &new_e2);
        }
        last |= SHAPEEXTEND_DONE1;
    } else if convert {
        last |= SHAPEEXTEND_FAIL2;
    }

    last
}

fn empty_copied_vertex_tol(v: &Vertex, tol: f64) -> Vertex {
    let mut nv = Vertex::new();
    nv.set_point(BRepTool::vertex_point(v));
    nv.set_tolerance(tol);
    nv.0.set_orientation(v.0.orientation());
    nv.0.set_location(v.0.location());
    let _ = VertexGeom {
        point: BRepTool::vertex_point(v),
        tolerance: tol,
    };
    nv
}

fn update_edge_curve3d(edge: &Edge, curve: Arc<dyn Curve>, first: f64, last: f64) {
    let reg = GeometryRegistry::global();
    let mut geom = reg
        .edge_geom(&edge.0)
        .unwrap_or_else(|| EdgeGeom::new(curve.clone(), first, last));
    geom.curve = curve;
    geom.first = first;
    geom.last = last;
    geom.tolerance = CONFUSION;
    geom.same_range = false;
    reg.set_edge(&edge.0, geom);
}

fn keep_nm_vertices(ctx: &mut SharedReShape, old_e: &Edge, new_e: &Edge) {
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
            // B.Add is represented by attaching as child of the new edge's TShape
            // through the builder path inside copy_nm_vertex_edge when applicable;
            // always record the reshape substitution.
            ctx.replace(&old_v.0, &anew.0);
            let _ = (new_e,);
        }
    }
}

fn convert_curve_to_bsp(
    c: &dyn Curve,
    first: f64,
    last: f64,
    precision: f64,
) -> Option<GeomBSplineCurve> {
    if c.bspline_poles().is_some() {
        let mut bsp = bspline_copy(c).ok()?;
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
            bsp.segment(fbsp, lbsp, CONFUSION).ok()?;
        }
        return Some(bsp);
    }
    if c.gp_circ().is_some()
        || c.gp_ellipse().is_some()
        || c.gp_hyperbola().is_some()
        || c.gp_parabola().is_some()
    {
        let trimmed: Arc<dyn Curve> = Arc::new(GeomTrimmedCurveBasis::new(
            Arc::from(c.clone_dyn()),
            first,
            last,
        ));
        let conv = ApproxCurve3d::new(trimmed, precision, Shape::C1, 1000, 9).ok()?;
        if conv.is_done() || conv.has_result() {
            return conv.curve().cloned();
        }
        return None;
    }
    let tc: Arc<dyn Curve> = if !super::gaps::curve_is_periodic(c)
    {
        let f = first.max(c.first_parameter());
        let l = last.min(c.last_parameter());
        Arc::new(GeomTrimmedCurveBasis::new(Arc::from(c.clone_dyn()), f, l))
    } else {
        Arc::new(GeomTrimmedCurveBasis::new(Arc::from(c.clone_dyn()), first, last))
    };

    curve_to_bspline_curve(tc.as_ref(), ParameterisationType::TgtThetaOver2).ok()
}

fn domain_for_curve(c: &dyn Curve, first: f64, last: f64, reversed: bool) -> (f64, f64) {
    let mut domfirst = first;
    let mut domlast = last;
    if c.bspline_poles().is_some() || c.bezier_poles().is_some() {
        domfirst = c.first_parameter();
        domlast = c.last_parameter();
    } else if c.gp_line().is_some() || c.gp_parabola().is_some() || c.gp_hyperbola().is_some() {
        let diff = domlast - domfirst;
        if reversed {
            domfirst -= 10.0 * diff;
        } else {
            domlast += 10.0 * diff;
        }
    } else if c.gp_circ().is_some() || c.gp_ellipse().is_some() {
        domfirst = 0.0;
        domlast = TAU;
    }
    (domfirst, domlast)
}

fn project_best(
    p: &GpPnt,
    c: &dyn Curve,
    uinf: f64,
    usup: f64,
) -> Option<(f64, GpPnt)> {
    let sols = extrema_ext_pc_range(c, p, uinf, usup);
    if sols.is_empty() {
        return None;
    }
    let mut best = 0usize;
    let mut mindist = -1.0_f64;
    for (i, s) in sols.iter().enumerate() {
        let dist = p.distance(&s.point);
        if mindist < 0.0 || mindist > dist {
            best = i;
            mindist = dist;
        }
    }
    Some((sols[best].u, sols[best].point))
}

#[allow(clippy::too_many_arguments)]
fn extrema_pick_gap(
    extr: &ExtremaCurveCurve,
    c1: &dyn Curve,
    c2: &dyn Curve,
    reversed1: bool,
    reversed2: bool,
    first1: f64,
    last1: f64,
    first2: f64,
    last2: f64,
    cfirst1: f64,
    clast2: f64,
    cpnt1: &GpPnt,
    cpnt2: &GpPnt,
    vpnt: &GpPnt,
    gap: f64,
) -> Option<(f64, f64)> {
    let mut index1 = 0i32;
    let mut index2 = 0i32;
    let mut pardist1 = -1.0_f64;
    let mut pardist2 = -1.0_f64;
    for i in 1..=extr.nb_extrema() {
        let (mut uu1, mut uu2) = extr.parameters(i);
        uu1 = adjust_on_periodic3d(c1, reversed1, first1, last1, uu1);
        uu2 = adjust_on_periodic3d(c2, !reversed2, first2, last2, uu2);
        let pp1 = c1.d0(uu1);
        let pp2 = c2.d0(uu2);
        if pp1.distance(&pp2) < CONFUSION {
            let pardist = (cfirst1 - uu1).abs();
            if pardist1 < 0.0 || pardist1 > pardist {
                index1 = i;
                pardist1 = pardist;
            }
            let pardist = (clast2 - uu2).abs();
            if pardist2 < 0.0 || pardist2 > pardist {
                index2 = i;
                pardist2 = pardist;
            }
        }
    }
    let (mut uu1, mut uu2) = if index1 != 0 && index2 != 0 {
        let idx = if index1 != index2 {
            let (a1, a2) = extr.parameters(index1);
            let pp1 = GpPnt::new(
                (c1.d0(a1).x() + c2.d0(a2).x()) * 0.5,
                (c1.d0(a1).y() + c2.d0(a2).y()) * 0.5,
                (c1.d0(a1).z() + c2.d0(a2).z()) * 0.5,
            );
            let (b1, b2) = extr.parameters(index2);
            let pp2 = GpPnt::new(
                (c1.d0(b1).x() + c2.d0(b2).x()) * 0.5,
                (c1.d0(b1).y() + c2.d0(b2).y()) * 0.5,
                (c1.d0(b1).z() + c2.d0(b2).z()) * 0.5,
            );
            if pp2.distance(vpnt) < pp1.distance(vpnt) {
                index2
            } else {
                index1
            }
        } else {
            index1
        };
        extr.parameters(idx)
    } else {
        extr.parameters(extr.index())
    };
    uu1 = adjust_on_periodic3d(c1, reversed1, first1, last1, uu1);
    uu2 = adjust_on_periodic3d(c2, !reversed2, first2, last2, uu2);
    let pp1 = c1.d0(uu1);
    let pp2 = c2.d0(uu2);
    if pp1.distance(&pp2) <= gap
        && (cfirst1 - uu1).abs() > PCONFUSION
        && (clast2 - uu2).abs() > PCONFUSION
        && (((uu1 > first1) && (uu1 < last1))
            || ((uu2 > first2) && (uu2 < last2))
            || (cpnt1.distance(&pp1) <= gap)
            || (cpnt2.distance(&pp2) <= gap))
    {
        Some((uu1, uu2))
    } else {
        None
    }
}

// Silence unused Curve2d import if only used via docs.
#[allow(dead_code)]
fn _curve2d_marker(_: &dyn Curve2d) {}
