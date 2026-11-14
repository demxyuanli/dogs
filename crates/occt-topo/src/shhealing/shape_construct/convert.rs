//! `ShapeConstruct::ConvertCurveToBSpline` / `ConvertSurfaceToBSpline`
//! (`ShapeConstruct.cxx:61-310`).
//!
//! Distinct from [`super::join_curves::convert_curve_to_bspline`], which ports
//! `ShapeConstruct_Curve::ConvertToBSpline`.

use std::sync::Arc;

use occt_core::convert::ParameterisationType;
use occt_core::gp::GpTrsf;
use occt_core::kernel::geomabs::Shape;
use occt_geom::bspline_curve::{GeomBSplineCurve, MAX_DEGREE};
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::convert_bspl::{curve_to_bspline_curve, surface_to_bspline_surface};
use occt_geom::rectangular_trimmed::GeomRectangularTrimmedSurface;
use occt_geom::surface_of_revolution::GeomSurfaceOfRevolution;
use occt_geom::trimmed::GeomTrimmedCurve;
use occt_geom::{Curve, GeomConvertApproxCurve, GeomConvertApproxSurface, Surface};
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::convert_approx_curve::Geom2dConvertApproxCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::curve_to_bspline_curve_bspl;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

/// `ShapeConstruct::ConvertCurveToBSpline` 3d (`ShapeConstruct.cxx:61-111`).
pub fn convert_curve_to_bspline_approx(
    curve: &dyn Curve,
    first: f64,
    last: f64,
    tol3d: f64,
    continuity: Shape,
    max_segments: i32,
    mut max_degree: i32,
) -> Option<GeomBSplineCurve> {
    if curve.bspline_poles().is_some() && !curve.is_geom_trimmed() {
        return Some(GeomBSplineCurve::from_parts(
            curve.bspline_poles()?.to_vec(),
            curve.bspline_weights().map(|w| w.to_vec()),
            curve.bspline_knots()?.to_vec(),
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
    let approx = GeomConvertApproxCurve::new(&trimmed, tol3d, continuity, max_segments, max_degree);
    if approx.has_result() {
        return approx.curve().cloned();
    }
    curve_to_bspline_curve(curve, ParameterisationType::QuasiAngular).ok()
}

/// `ShapeConstruct::ConvertCurveToBSpline` 2d (`ShapeConstruct.cxx:115-150`).
pub fn convert_curve2d_to_bspline_approx(
    curve: &dyn Curve2d,
    first: f64,
    last: f64,
    tol2d: f64,
    continuity: Shape,
    max_segments: i32,
    max_degree: i32,
) -> Option<Geom2dBSplineCurve> {
    let is_conic = curve.gp_circ2d().is_some()
        || curve.gp_elips2d().is_some()
        || curve.gp_hypr2d().is_some()
        || curve.gp_parab2d().is_some();
    if is_conic {
        let trimmed = Geom2dTrimmedCurve::new(Arc::from(curve.clone_dyn()), first, last);
        let approx =
            Geom2dConvertApproxCurve::new(&trimmed, tol2d, continuity, max_segments, max_degree);
        if approx.has_result() {
            return approx.curve().cloned();
        }
        return curve_to_bspline_curve_bspl(&trimmed, ParameterisationType::QuasiAngular);
    }
    if curve.is_bspline2d() {
        return curve.bspline_copy2d();
    }
    curve_to_bspline_curve_bspl(curve, ParameterisationType::QuasiAngular)
}

/// `ShapeConstruct::ConvertSurfaceToBSpline` (`ShapeConstruct.cxx:159-310`).
pub fn convert_surface_to_bspline(
    surf: &dyn Surface,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
    tol3d: f64,
    continuity: Shape,
    max_segments: i32,
    max_degree: i32,
) -> Option<GeomBSplineSurface> {
    let mut basis: Arc<dyn Surface> = match surf.rectangular_trimmed_basis() {
        Some(b) => b,
        None => Arc::from(surf.clone_dyn()),
    };
    let s = basis.as_ref();
    let elementary = (s.gp_pln().is_some() && !s.is_surface_of_revolution())
        || s.gp_cylinder().is_some()
        || s.gp_cone().is_some()
        || s.gp_sphere().is_some()
        || s.gp_torus().is_some();
    if elementary {
        let trimmed =
            GeomRectangularTrimmedSurface::uv(Arc::from(s.clone_dyn()), uf, ul, vf, vl).ok()?;
        return surface_to_bspline_surface(&trimmed).ok();
    }
    if s.is_surface_of_linear_extrusion() {
        return extrusion_to_bspline(s, uf, ul, vf, vl, tol3d, continuity, max_segments, max_degree);
    }
    if s.is_surface_of_revolution() {
        if let Some(generatrix) = s.revolution_basis_curve() {
            if generatrix.offset_curve().is_some() {
                let mut cnt = shape_from_u8(generatrix.continuity());
                if (cnt as u8) > (Shape::C2 as u8) {
                    cnt = Shape::C2;
                }
                let axis = s.revolution_axis()?;
                let bspl = convert_curve_to_bspline_approx(
                    generatrix.as_ref(),
                    vf,
                    vl,
                    tol3d,
                    cnt,
                    max_segments,
                    max_degree,
                )?;
                basis = Arc::new(GeomSurfaceOfRevolution::new(Arc::new(bspl), axis));
            }
        }
    }
    let trimmed = GeomRectangularTrimmedSurface::uv(basis.clone(), uf, ul, vf, vl).ok()?;
    let mut err_spl: Option<GeomBSplineSurface> = None;
    let mut cnt = continuity as i32;
    if cnt > Shape::C3 as i32 {
        cnt = Shape::C3 as i32;
    }
    while cnt >= 0 {
        let a_cont = integer_to_shape(cnt);
        let approx = GeomConvertApproxSurface::new(
            &trimmed,
            tol3d / 2.0,
            a_cont,
            a_cont,
            max_degree,
            max_degree,
            max_segments,
            0,
        );
        if approx.is_done() && approx.max_error() <= tol3d {
            return approx.into_surface();
        }
        if approx.has_result() {
            err_spl = approx.into_surface();
            break;
        }
        if cnt > 0 {
            cnt -= 1;
            continue;
        }
        break;
    }
    err_spl
}

fn extrusion_to_bspline(
    extru: &dyn Surface,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
    tol3d: f64,
    continuity: Shape,
    max_segments: i32,
    max_degree: i32,
) -> Option<GeomBSplineSurface> {
    let mut cnt = continuity;
    if (cnt as u8) > (Shape::C2 as u8) {
        cnt = Shape::C2;
    }
    let meridian = extru.extrusion_basis_curve()?;
    let curve = convert_curve_to_bspline_approx(
        meridian.as_ref(),
        uf,
        ul,
        tol3d,
        cnt,
        max_segments,
        max_degree,
    )?;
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
    let flat_u =
        occt_core::bspl::banded_interp::knot_sequence(&u_knots, &u_mults, curve.degree as i32);
    let flat_v = occt_core::bspl::banded_interp::knot_sequence(&[vf, vl], &[2, 2], 1);
    let mut built =
        GeomBSplineSurface::rational(poles, weights, flat_u, flat_v, curve.degree, 1).ok()?;
    built.set_u_periodic_flag(curve.periodic());
    built.set_v_periodic_flag(false);
    Some(built)
}

fn shape_from_u8(value: u8) -> Shape {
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

fn integer_to_shape(i: i32) -> Shape {
    match i {
        0 => Shape::C0,
        1 => Shape::C1,
        2 => Shape::C2,
        3 => Shape::C3,
        _ => Shape::CN,
    }
}

/// Default MaxDegree used by `ShapeCustom_ConvertToBSpline::NewSurface`.
pub const CONVERT_TO_BSPLINE_MAX_DEGREE: i32 = 15;

/// Convenience wrapper matching ConvertToBSpline NewSurface defaults.
pub fn convert_surface_to_bspline_default(
    surf: &dyn Surface,
    uf: f64,
    ul: f64,
    vf: f64,
    vl: f64,
    continuity: Shape,
) -> Option<GeomBSplineSurface> {
    convert_surface_to_bspline(
        surf,
        uf,
        ul,
        vf,
        vl,
        occt_core::precision::APPROXIMATION,
        continuity,
        10000,
        CONVERT_TO_BSPLINE_MAX_DEGREE.min(MAX_DEGREE as i32),
    )
}
