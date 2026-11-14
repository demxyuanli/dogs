//! GetCurve / GetSurfaceByLS / GetSamplePoints
//! (ShapeAnalysis_CanonicalRecognition.cxx:811-947, :951-985, :1249-1313).

use occt_core::gp::{GpAx3, GpXyz};
use occt_core::kernel::geomabs::{CurveType, SurfaceType};
use occt_core::precision::CONFUSION;
use occt_geom::gcpnts::{curve_length_range, quasi_uniform_abscissa};
use occt_geom::geom_convert::{
    pso_powell_perform, ConvType, CurveToAnaCurve, FuncConeLSDist, FuncCylinderLSDist,
    FuncSphereLSDist,
};
use occt_geom::Curve;
use occt_math::MathVector;
use std::sync::Arc;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Wire};
use crate::topo_tools::edges_of_wire;

use super::helpers::{fill_solver_data, get_ls_gap, set_canonic_parameters};

/// `GeomConvert_CurveToAnaCurve::ConvertToAnalytical`
/// (`GeomConvert_CurveToAnaCurve.cxx:67-95`).
pub(crate) fn convert_curve_to_analytical(
    curv: &Arc<dyn Curve>,
    tol: f64,
    target: CurveType,
    f: f64,
    l: f64,
    gap: &mut f64,
) -> Option<Arc<dyn Curve>> {
    let mut a_conv = CurveToAnaCurve::with_curve(curv.clone());
    a_conv.set_conv_type(ConvType::Target);
    a_conv.set_target(target);
    let mut nf = f;
    let mut nl = l;
    let ana = a_conv.convert_to_analytical(tol, f, l, &mut nf, &mut nl)?;
    *gap = a_conv.gap();
    let _ = (nf, nl);
    Some(ana)
}

/// GetCurve(Edge, ...) (cxx:951-985).
pub(crate) fn get_curve(
    edge: &Edge,
    tol: f64,
    target: CurveType,
    gap: &mut f64,
    status: &mut i32,
) -> Option<Arc<dyn Curve>> {
    *status = 0;
    let Some(a_curv) = BRepTool::edge_curve_world(edge) else {
        *status = 1;
        return None;
    };
    let (f, l) = BRepTool::edge_parameters(edge);
    convert_curve_to_analytical(&a_curv, tol, target, f, l, gap)
}

/// Approximate arc-length sampling of a wire (GetSamplePoints, cxx:1249-1313).
pub(crate) fn get_sample_points(wire: &Wire, tol: f64, max_nb_int: i32) -> Option<Vec<GpXyz>> {
    let a_tol = 1.0e-3_f64.max(tol / 10.0);
    let mut lengths = Vec::new();
    let mut curves: Vec<(Arc<dyn Curve>, f64, f64)> = Vec::new();
    let mut total = 0.0;
    for e in edges_of_wire(wire) {
        if BRepTool::is_degenerated(&e) {
            continue;
        }
        let Some(c) = BRepTool::edge_curve_world(&e) else {
            continue;
        };
        let (f, l) = BRepTool::edge_parameters(&e);
        let clen = curve_length_range(c.as_ref(), f, l, a_tol);
        total += clen;
        lengths.push(clen);
        curves.push((c, f, l));
    }
    if total < tol {
        return None;
    }
    let mut points = Vec::new();
    for (i, (c, f, l)) in curves.iter().enumerate() {
        let clength = lengths[i];
        let mut nb = ((clength / total) * max_nb_int as f64 + 1.0) as i32;
        nb = nb.max(2);
        // `GCPnts_QuasiUniformAbscissa(aC, aNbPoints)` — the port's
        // `quasi_uniform_abscissa` takes interval count = NbPoints - 1.
        let Ok(params) = quasi_uniform_abscissa(c.as_ref(), (nb - 1) as usize) else {
            continue;
        };
        for t in params {
            // Clamp to the edge parameter window when the curve is the world
            // edge curve already ranged to [f,l].
            let u = if t >= *f && t <= *l {
                t
            } else {
                // quasi_uniform_abscissa samples the curve's own first/last;
                // remap proportional into [f,l] when the adaptor range differs.
                let (cf, cl) = (c.first_parameter(), c.last_parameter());
                if (cl - cf).abs() < CONFUSION {
                    *f
                } else {
                    f + (l - f) * (t - cf) / (cl - cf)
                }
            };
            let p = c.d0(u);
            points.push(p.coord);
        }
    }
    if points.is_empty() {
        None
    } else {
        Some(points)
    }
}

/// GetSurfaceByLS (cxx:811-947).
pub(crate) fn get_surface_by_ls(
    wire: &Wire,
    tol: f64,
    target: SurfaceType,
    pos: &mut GpAx3,
    params: &mut [f64],
    gap: &mut f64,
    status: &mut i32,
) -> bool {
    let Some(points) = get_sample_points(wire, tol, 100) else {
        return false;
    };
    *gap = get_ls_gap(&points, target, pos, params);
    if *gap <= tol {
        *status = 0;
        return true;
    }
    let nb_var = match target {
        SurfaceType::Sphere | SurfaceType::Cylinder => 4,
        SurfaceType::Cone => 5,
        _ => return false,
    };
    let mut start = vec![0.0; nb_var];
    let mut f_bnd = vec![0.0; nb_var];
    let mut l_bnd = vec![0.0; nb_var];
    fill_solver_data(target, pos, params, &mut start, &mut f_bnd, &mut l_bnd, 0.2);

    let mut start_v = MathVector::new(1, nb_var);
    let mut f_bnd_v = MathVector::new(1, nb_var);
    let mut l_bnd_v = MathVector::new(1, nb_var);
    for i in 0..nb_var {
        start_v.set_value(i + 1, start[i]);
        f_bnd_v.set_value(i + 1, f_bnd[i]);
        l_bnd_v.set_value(i + 1, l_bnd[i]);
    }

    let a_tol = CONFUSION;
    let _ = a_tol;
    let dir = pos.direction();
    let loc = pos.location();
    match target {
        SurfaceType::Sphere => {
            let func = FuncSphereLSDist::new(&points);
            pso_powell_perform(&func, &mut start_v, &f_bnd_v, &l_bnd_v, None);
        }
        SurfaceType::Cylinder => {
            let func = FuncCylinderLSDist::new(&points, dir);
            pso_powell_perform(
                &func,
                &mut start_v,
                &f_bnd_v,
                &l_bnd_v,
                Some((loc, dir)),
            );
        }
        SurfaceType::Cone => {
            let func = FuncConeLSDist::new(&points, dir);
            pso_powell_perform(
                &func,
                &mut start_v,
                &f_bnd_v,
                &l_bnd_v,
                Some((loc, dir)),
            );
        }
        _ => return false,
    }

    for i in 0..nb_var {
        start[i] = start_v.value(i + 1);
    }
    set_canonic_parameters(target, &start, pos, params);
    *gap = get_ls_gap(&points, target, pos, params);
    if *gap <= tol {
        *status = 0;
        return true;
    }
    // Powell already ran inside pso_powell_perform; re-read location.
    set_canonic_parameters(target, &start, pos, params);
    *gap = get_ls_gap(&points, target, pos, params);
    if *gap <= tol {
        *status = 0;
        true
    } else {
        *status = 1;
        false
    }
}
