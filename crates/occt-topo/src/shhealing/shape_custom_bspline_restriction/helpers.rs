//! Continuity helpers and `IsConvert*` probes from
//! `ShapeCustom_BSplineRestriction.cxx:73-323`.

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape;
use occt_geom::Curve;
use occt_geom::Surface;
use occt_geom2d::curve::Curve2d;

use crate::shhealing::shape_custom_restriction_parameters::ShapeCustomRestrictionParameters;

/// `IntegerToGeomAbsShape` (`cxx:73-95`).
pub fn integer_to_geom_abs_shape(i: i32) -> Shape {
    match i {
        0 => Shape::C0,
        1 => Shape::C1,
        2 => Shape::C2,
        3 => Shape::C3,
        _ => Shape::CN,
    }
}

/// `ContToInteger` (`cxx:97-121`).
pub fn cont_to_integer(cont: Shape) -> i32 {
    match cont {
        Shape::C0 | Shape::G1 => 0,
        Shape::C1 | Shape::G2 => 1,
        Shape::C2 => 2,
        Shape::C3 => 3,
        Shape::CN => 4,
    }
}

pub fn shape_from_continuity_u8(c: u8) -> Shape {
    match c {
        0 => Shape::C0,
        1 => Shape::G1,
        2 => Shape::C1,
        3 => Shape::G2,
        4 => Shape::C2,
        5 => Shape::C3,
        _ => Shape::CN,
    }
}

/// `ShapeAnalysis_Curve::IsPeriodic` unwrap (`cxx:1450-1469`).
pub fn curve_is_periodic(c: &dyn Curve) -> bool {
    let mut cur: Arc<dyn Curve> = Arc::from(c.clone_dyn());
    for _ in 0..32 {
        if let Some((basis, _)) = cur.offset_curve() {
            cur = basis;
            continue;
        }
        if cur.is_geom_trimmed() {
            if let Some((basis, _, _)) = cur.untrimmed_basis() {
                cur = basis;
                continue;
            }
        }
        break;
    }
    cur.is_periodic()
}

fn distinct_knot_count(flat: &[f64]) -> i32 {
    if flat.is_empty() {
        return 0;
    }
    let mut n = 1i32;
    for w in flat.windows(2) {
        if (w[1] - w[0]).abs() > 0.0 {
            n += 1;
        }
    }
    n
}

/// `IsConvertCurve3d` (`cxx:123-171`).
pub fn is_convert_curve3d(
    curve: &dyn Curve,
    degree: i32,
    nb_seg: i32,
    rational: bool,
    params: &ShapeCustomRestrictionParameters,
) -> bool {
    if params.conv_curve3d {
        return true;
    }
    if let Some((basis, _, _)) = curve.untrimmed_basis() {
        return is_convert_curve3d(basis.as_ref(), degree, nb_seg, rational, params);
    }
    if let Some((basis, _)) = curve.offset_curve() {
        if params.conv_offset_curv3d {
            return true;
        }
        return is_convert_curve3d(basis.as_ref(), degree, nb_seg, rational, params);
    }
    if let Some(bs) = curve.as_bspline_curve() {
        if bs.degree() as i32 > degree || (bs.distinct_knots().len() as i32 - 1) >= nb_seg {
            return true;
        }
        return rational && bs.is_rational();
    }
    if let Some(poles) = curve.bezier_poles() {
        let deg = poles.len().saturating_sub(1) as i32;
        if deg > degree || (rational && curve.bezier_weights().is_some()) {
            return true;
        }
    }
    false
}

/// `IsConvertCurve2d` (`cxx:279-323`).
pub fn is_convert_curve2d(
    curve: &dyn Curve2d,
    degree: i32,
    nb_seg: i32,
    rational: bool,
    params: &ShapeCustomRestrictionParameters,
) -> bool {
    if params.conv_curve2d {
        return true;
    }
    if let Some(basis) = curve.trimmed_basis() {
        return is_convert_curve2d(basis, degree, nb_seg, rational, params);
    }
    if let Some(basis) = curve.offset_basis() {
        if params.conv_offset_curv2d {
            return true;
        }
        return is_convert_curve2d(basis, degree, nb_seg, rational, params);
    }
    if curve.is_bspline2d() {
        if let Some(bs) = curve.bspline_copy2d() {
            let (knots, _) = bs.distinct_knots_and_mults();
            if bs.degree as i32 > degree || (knots.len() as i32 - 1) > nb_seg {
                return true;
            }
            if rational && bs.is_rational() {
                return true;
            }
        }
        return false;
    }
    if curve.is_bezier2d() {
        if let Some(poles) = curve.poles2d() {
            let deg = poles.len().saturating_sub(1) as i32;
            if deg > degree || (rational && curve.bezier_weights2d().is_some()) {
                return true;
            }
        }
    }
    false
}

/// `IsConvertSurface` (`cxx:173-277`).
pub fn is_convert_surface(
    surface: &dyn Surface,
    degree: i32,
    nb_seg: i32,
    rational: bool,
    params: &ShapeCustomRestrictionParameters,
) -> bool {
    if surface.gp_pln().is_some() && !surface.is_surface_of_revolution() {
        return params.conv_plane;
    }
    if surface.gp_cone().is_some() {
        return params.conv_conical_surf;
    }
    if surface.gp_sphere().is_some() {
        return params.conv_spherical_surf;
    }
    if surface.gp_cylinder().is_some() {
        return params.conv_cylindrical_surf;
    }
    if surface.gp_torus().is_some() {
        return params.conv_toroidal_surf;
    }
    if surface.is_surface_of_revolution() {
        if params.conv_revol_surf {
            return true;
        }
        if let Some(bc) = surface.revolution_basis_curve() {
            return is_convert_curve3d(bc.as_ref(), degree, nb_seg, rational, params);
        }
        return false;
    }
    if surface.is_surface_of_linear_extrusion() {
        if params.conv_extr_surf {
            return true;
        }
        if let Some(bc) = surface.extrusion_basis_curve() {
            return is_convert_curve3d(bc.as_ref(), degree, nb_seg, rational, params);
        }
        return false;
    }
    if let Some(basis) = surface.rectangular_trimmed_basis() {
        return is_convert_surface(basis.as_ref(), degree, nb_seg, rational, params);
    }
    if surface.is_offset_surface() {
        if params.conv_offset_surf {
            return true;
        }
        if let Some(basis) = surface.offset_basis_surface() {
            return is_convert_surface(basis.as_ref(), degree, nb_seg, rational, params);
        }
        return false;
    }
    if surface.is_bspline_surface() {
        let udeg = surface.u_degree();
        let vdeg = surface.v_degree();
        if udeg > degree || vdeg > degree {
            return true;
        }
        // `theSurf->NbUKnots()` / `NbVKnots()` (`ShapeCustom_BSplineRestriction.cxx:248`):
        // the `UKnots()` window, which excludes the wrap knots of the flat
        // `Knots()` sequence in a periodic direction.
        let uk = surface
            .bspline_surface_uknots_window()
            .map_or(1, |k| k.len());
        let vk = surface
            .bspline_surface_vknots_window()
            .map_or(1, |k| k.len());
        if (uk.saturating_sub(1)) * (vk.saturating_sub(1)) > nb_seg as usize {
            return true;
        }
        if rational {
            if let Some((ur, vr)) = surface.bspline_rational_flags() {
                if ur || vr {
                    return true;
                }
            }
        }
        return false;
    }
    if surface.is_bezier_surface() {
        if params.conv_bezier_surf {
            return true;
        }
        if surface.u_degree() > degree || surface.v_degree() > degree {
            return true;
        }
        if rational {
            if let Some((_, ur, vr)) = surface.bezier_weights() {
                if ur || vr {
                    return true;
                }
            }
        }
        return false;
    }
    false
}
