//! `BRepBuilderAPI_GTransform::Perform` (`BRepBuilderAPI_GTransform.cxx:47-57`)
//! on one face: `BRepBuilderAPI_NurbsConvert` then
//! `BRepTools_GTrsfModification` pole updates.
//!
//! Surface conversion follows `GeomConvert::SurfaceToBSplineSurface` for a
//! trimmed plane (`GeomConvert_1.cxx:410-432`), a cylinder, cone, sphere, or
//! torus (`:433-543`), a surface of revolution (`:544-644`), a trimmed
//! linear extrusion (`:646-691`), a trimmed Bezier (`:693-730`), and a
//! trimmed B-spline (`:732-768`). A shifted full-period seam uses
//! `CheckAndSegment` (`Geom_BSplineSurface.cxx:880`). A non-periodic edge
//! whose knots miss the edge range is rescaled by `BSplCLib::Reparametrize`
//! (`BRepTools_NurbsConvertModification.cxx:469-476`). An infinite basis that
//! is not elementary and not an extrusion reaches `Iso::MakeApprox`.
//! `Discretise` cuts with `UpdateInU` and `UpdateInV`. A finished square is
//! stored. `Compute3DErrors` runs, then `ConvertBS` returns the B-spline.
//! The trimmed fallthrough (`GeomConvert_1.cxx:771`) and the direct
//! fallthrough (`:935`) call `GeomConvert_ApproxSurface` with tolerance
//! `1e-4`, degree 14, and `PrecisCode` 1. A thrown approximation decrements
//! `GeomAbs_Shape` and tries again (`ShapeConstruct.cxx:301`). A failed iso
//! cuts with `PrefAndRec::Value`. `CutSense` 0 keeps a stored square
//! (`AdvApp2Var_ApproxAFunc2Var.cxx:442`). `D3` stores `D3UUV` when
//! `UOrder == 2` and `D3UVV` when `UOrder == 1`
//! (`GeomConvert_ApproxSurface.cxx:193`). `DN` stores `EvalDN` (`:212`).
//! Offset uses `EvaluateD3` and `EvaluateDN`. `mmapptt_` orders -1, 0, 1,
//! and 2 read `MMAPGSS`, `MMAPGS0`, `MMAPGS1`, and `MMAPGS2`. Jacobi order
//! -1 truncates with `mmtrpj0_` (`AdvApp2Var_MathBase.cxx:9006`).
//! `mmfmtb1_` transposes the IsoU tables
//! (`AdvApp2Var_ApproxF2var.cxx:5634`). `MakeApprox` stays on one 3D
//! subspace (`AdvApp2Var_Iso.cxx:122`). The rational Bezier `Segment` arm
//! runs when weights are stored (`Geom_BezierSurface.cxx:961`).
//! `EvalD0`, `EvalD1`, `EvalD2`, and `EvalDN` use the rational B-spline
//! evaluator
//! (`Geom_BezierSurface.cxx:1425`). `UIso` and `VIso` call `BSplSLib::Iso`
//! and keep curve weights when that direction is rational
//! (`Geom_BezierSurface.cxx:1776`). A trimmed rational Bezier becomes a
//! rational B-spline (`GeomConvert_1.cxx:714`). Curve `Segment` trims
//! weights with the poles (`Geom_BezierCurve.cxx:395`). `SetWeight` turns a
//! curve or surface rational (`Geom_BezierCurve.cxx:455`,
//! `Geom_BezierSurface.cxx:1179`). `SetWeightCol` and `SetWeightRow`
//! rewrite one column or a row span (`Geom_BezierSurface.cxx:1219`,
//! `:1262`). `UReverse` and `VReverse` swap poles and weights
//! (`:1305`, `:1352`). `ExchangeUV` transposes poles and weights
//! (`Geom_BezierSurface.cxx:490`). `Increase` elevates degree through
//! `BSplSLib::IncreaseDegree` (`:532`). Insert and remove pole columns
//! and rows (`Geom_BezierSurface.cxx:652-937`). `SetPole` and column/row
//! setters (`:1047-1175`). Weighted construction (`:416`). Curve
//! `Increase`, insert/remove poles, and `Reverse`
//! (`Geom_BezierCurve.cxx:141`, `:210`, `:298`, `:352`).

use std::sync::Arc;

use occt_core::bspl::banded_interp::knot_sequence;
use occt_core::convert::ParameterisationType;
use occt_core::gp::{GpGTrsf, GpTrsf};
use occt_core::kernel::geomabs::Shape;
use occt_core::precision::CONFUSION;
use occt_geom::bspline_curve::{GeomBSplineCurve, MAX_DEGREE};
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::convert_approx_curve::GeomConvertApproxCurve;
use occt_geom::convert_bspl::{curve_to_bspline_curve, flat_knots, surface_to_bspline_surface};
use occt_geom::rectangular_trimmed::GeomRectangularTrimmedSurface;
use occt_geom::surface_of_revolution::GeomSurfaceOfRevolution;
use occt_geom::trimmed::GeomTrimmedCurve;
use occt_geom::{Curve, Surface};

use occt_topo::brep_tools_modifier::{GTrsfModification, Modifier, NurbsConvertModification};
use occt_topo::shape::TopoShape;

/// `BRepBuilderAPI_GTransform::Perform` on one face (`cxx:47-57`):
/// `NurbsConvert` then `GTrsfModification` through `BRepTools_Modifier`.
pub(in crate::iges_read) fn gtransform_face(face: &mut TopoShape, g: &GpGTrsf) -> Result<(), String> {
    let nurbs = NurbsConvertModification::new();
    let mod_n = Modifier::on_shape_with(face, &nurbs)?;
    let local = mod_n.modified_shape(face)?;
    let gmod = GTrsfModification::new(*g);
    let mod_g = Modifier::on_shape_with(&local, &gmod)?;
    *face = mod_g.modified_shape(&local)?;
    Ok(())
}

pub(in crate::iges_read) fn convert_surface_to_bspline(
    surf: &dyn Surface,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
) -> Result<GeomBSplineSurface, String> {
    let basis = match surf.rectangular_trimmed_basis() {
        Some(basis) => basis,
        None => Arc::from(surf.clone_dyn()),
    };
    let s = basis.as_ref();
    let elementary = (s.gp_pln().is_some() && !s.is_surface_of_revolution())
        || s.gp_cylinder().is_some()
        || s.gp_cone().is_some()
        || s.gp_sphere().is_some()
        || s.gp_torus().is_some();
    if elementary {
        // `ShapeConstruct.cxx:181-185`: trim then `GeomConvert::SurfaceToBSplineSurface`.
        let trimmed = GeomRectangularTrimmedSurface::uv(Arc::from(s.clone_dyn()), uf, ul, vf, vl)
            .map_err(|e| e.to_string())?;
        return surface_to_bspline_surface(&trimmed).map_err(|_| {
            "ConvertSurfaceToBSpline elementary: ShapeConstruct.cxx:185".to_string()
        });
    }
    if s.is_surface_of_linear_extrusion() {
        // `ShapeAlgo_AlgoContainer.cxx:410-418`: Confusion, C1, 100 segments,
        // `Geom_BSplineSurface::MaxDegree`.
        return infinite_extrusion_bspline(s, uf, ul, vf, vl);
    }
    // `ShapeConstruct.cxx:238-255`: a revolution whose generatrix is an offset
    // is rebuilt from `ConvertCurveToBSpline` before the approximation.
    let mut current = basis;
    if current.is_surface_of_revolution() {
        if let Some(generatrix) = current.revolution_basis_curve() {
            if generatrix.offset_curve().is_some() {
                let mut cnt = generatrix.continuity();
                if cnt > Shape::C2 as u8 {
                    cnt = Shape::C2 as u8;
                }
                let axis = current.revolution_axis().ok_or_else(|| {
                    "revolution has no axis: ShapeConstruct.cxx:248".to_string()
                })?;
                let bspl = convert_curve_to_bspline(
                    generatrix.as_ref(),
                    vf,
                    vl,
                    CONFUSION,
                    shape_from_continuity(cnt),
                    100,
                    MAX_DEGREE as i32,
                )?;
                current = Arc::new(GeomSurfaceOfRevolution::new(Arc::new(bspl), axis));
            }
        }
    }
    // `ShapeConstruct.cxx:257-309`: start at C1, and on a thrown approximation
    // decrement the `GeomAbs_Shape` and try again (`:301-305`).
    shapeconstruct_approx(current.as_ref(), uf, ul, vf, vl)
}

/// `ShapeConstruct.cxx:259-309`. `Continuity` is `GeomAbs_C1` (value 2).
/// `G1` and `G2` throw `UContinuity Error` (`AdvApp2Var_ApproxAFunc2Var.cxx:191`)
/// and the catch decrements again. `cnt == 0` does not decrement
/// (`ShapeConstruct.cxx:301-305`); the error is returned so that spin ends.
fn shapeconstruct_approx(
    surf: &dyn Surface,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
) -> Result<GeomBSplineSurface, String> {
    let mut cnt: i32 = Shape::C1 as i32;
    loop {
        let order = match cnt {
            x if x == Shape::C0 as i32 => 0,
            x if x == Shape::C1 as i32 => 1,
            x if x == Shape::C2 as i32 => 2,
            _ => {
                if cnt > 0 {
                    cnt -= 1;
                    continue;
                }
                return Err("AdvApp2Var_ApproxAFunc2Var : UContinuity Error".into());
            }
        };
        match approximate_prefix(
            surf,
            uf,
            ul,
            vf,
            vl,
            order,
            order,
            MAX_DEGREE as i32,
            100,
            0,
            CONFUSION * 0.5,
        ) {
            Ok(built) => return Ok(built),
            Err(_) if cnt > 0 => {
                cnt -= 1;
                continue;
            }
            Err(err) => return Err(err),
        }
    }
}

fn shape_from_continuity(value: u8) -> Shape {
    match value {
        0 => Shape::C0,
        1 => Shape::G1,
        2 => Shape::C1,
        3 => Shape::G2,
        4 => Shape::C2,
        5 => Shape::C3,
        _ => Shape::CN,
    }
}

/// `AdvApp2Var_ApproxAFunc2Var::Init` (`AdvApp2Var_ApproxAFunc2Var.cxx:164-234`).
/// `order_u` / `order_v` are 0, 1, or 2 (`C0` / `C1` / `C2`). IsoV (`ifav = 2`).
fn approximate_prefix(
    surf: &dyn Surface,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
    order_u: i32,
    order_v: i32,
    max_degree: i32,
    max_segments: i32,
    precis: i32,
    tol: f64,
) -> Result<GeomBSplineSurface, String> {
    let iu = order_u;
    let iv = order_v;
    let ndu = (max_degree + 1).max(2 * iu + 2);
    let ndv = (max_degree + 1).max(2 * iv + 2);
    if ndu < 2 * iu + 2 {
        return Err("AdvApp2Var_ApproxAFunc2Var : UMaxDegree Error".into());
    }
    if ndv < 2 * iv + 2 {
        return Err("AdvApp2Var_ApproxAFunc2Var : VMaxDegree Error".into());
    }
    let precis = precis.clamp(0, 3);
    // `GeomConvert_ApproxSurface::Approximate` (`GeomConvert_ApproxSurface.cxx:360-376`):
    // one 3D subspace. The caller passes `Tol3d / 2` or the `GeomConvert_1` `1e-4`.
    let frontier = [tol, tol, tol, tol];
    let ctx = occt_geom::adv_app2var::context_until_roots(
        2, iu, iv, ndu, ndv, precis, 0, 0, 1, &[], &[], &[tol], &[], &[], &[frontier],
    )?;
    occt_geom::adv_app2var::approximate_until_cdi(surf, uf, ul, vf, vl, &ctx, max_segments)
        .map(|result| result.surface)
}

fn infinite_extrusion_bspline(
    extru: &dyn Surface,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
) -> Result<GeomBSplineSurface, String> {
    // `ShapeConstruct.cxx:188-235`. The generatrix is converted on `[UF, UL]`,
    // then each pole row is translated from `Value(UF, 0)` to `Value(UF, V)`.
    let meridian = extru.extrusion_basis_curve().ok_or_else(|| {
        "extrusion has no generatrix: ShapeConstruct.cxx:192".to_string()
    })?;
    let curve = convert_curve_to_bspline(meridian.as_ref(), uf, ul, CONFUSION, Shape::C1, 100, MAX_DEGREE as i32)?;
    let origin = extru.d0(uf, 0.0);
    let at_first = extru.d0(uf, vf);
    let at_last = extru.d0(uf, vl);
    let mut shift_first = GpTrsf::identity();
    shift_first.set_translation_pnts(&origin, &at_first);
    let mut shift_last = GpTrsf::identity();
    shift_last.set_translation_pnts(&origin, &at_last);
    let (u_knots, u_mults) = curve.distinct_knots_and_mults();
    let nu = curve.poles.len();
    let mut poles = Vec::with_capacity(nu);
    let mut weights = Vec::with_capacity(nu);
    for i in 0..nu {
        let w = curve.weight((i as i32) + 1);
        poles.push(vec![
            curve.poles[i].transformed(&shift_first),
            curve.poles[i].transformed(&shift_last),
        ]);
        weights.push(vec![w, w]);
    }
    let period = u_knots.last().copied().unwrap_or(0.0) - u_knots.first().copied().unwrap_or(0.0);
    let flat_u = flat_knots(&u_knots, &u_mults, curve.degree as i32, curve.periodic(), period);
    let flat_v = knot_sequence(&[vf, vl], &[2, 2], 1);
    let mut built = GeomBSplineSurface::rational(poles, weights, flat_u, flat_v, curve.degree, 1)
        .map_err(|e| format!("infinite extrusion BSpline: {e}"))?;
    built.set_u_periodic_flag(curve.periodic());
    built.set_v_periodic_flag(false);
    Ok(built)
}

/// `ShapeConstruct::ConvertCurveToBSpline` (`ShapeConstruct.cxx:61-111`).
fn convert_curve_to_bspline(
    curve: &dyn Curve,
    first: f64,
    last: f64,
    tol: f64,
    continuity: Shape,
    max_segments: i32,
    mut max_degree: i32,
) -> Result<GeomBSplineCurve, String> {
    if curve.bspline_poles().is_some() && !curve.is_geom_trimmed() {
        return Ok(GeomBSplineCurve::from_parts(
            curve.bspline_poles().unwrap().to_vec(),
            curve.bspline_weights().map(|w| w.to_vec()),
            curve.bspline_knots().unwrap_or(&[]).to_vec(),
            curve.nurbs_degree().unwrap_or(1),
            curve.is_periodic(),
        ));
    }
    if curve.gp_circ().is_some()
        || curve.gp_ellipse().is_some()
        || curve.gp_hyperbola().is_some()
        || curve.gp_parabola().is_some()
    {
        max_degree = max_degree.min(6);
    }
    let trimmed = GeomTrimmedCurve::new(Arc::from(curve.clone_dyn()), first, last);
    let approx = GeomConvertApproxCurve::new(&trimmed, tol, continuity, max_segments, max_degree);
    if approx.has_result() {
        return approx.curve().cloned().ok_or_else(|| {
            "GeomConvert_ApproxCurve::Curve: ShapeConstruct.cxx:92".to_string()
        });
    }
    curve_to_bspline_curve(curve, ParameterisationType::QuasiAngular)
        .map_err(|_| "CurveToBSplineCurve: ShapeConstruct.cxx:96".to_string())
}
