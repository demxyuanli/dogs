//! `GeomConvert::SurfaceToBSplineSurface` (`GeomConvert_1.cxx:342-965`).
//!
//! Lifted from the IGES-inline path in `occt-exchange` (`gtransform.rs` /
//! `elementary_bspline.rs`) into the shared geom API.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::bspl::banded_interp::knot_sequence;
use occt_core::convert::{ConvertError, ParameterisationType};
use occt_core::gp::{GpGTrsf, GpPnt, GpTrsf, GpVec};
use occt_core::precision::{Precision, PCONFUSION};

use crate::bezier_surface::GeomBezierSurface;
use crate::bspline_curve::GeomBSplineCurve;
use crate::bspline_surface::GeomBSplineSurface;
use occt_core::kernel::geomabs::Shape;

use crate::convert_approx_surface::GeomConvertApproxSurface;
use crate::convert_bspl::curve_to_bspline_curve;
use crate::rectangular_trimmed::GeomRectangularTrimmedSurface;
use crate::trimmed::GeomTrimmedCurve;
use crate::Surface;

use super::elementary_surface::elementary_patch;

/// `BSplCLib::KnotSequence` with the periodic prefix
/// (`BSplCLib.cxx:488-539`), shared by elementary / revolution / extrusion arms.
pub fn flat_knots(
    knots: &[f64],
    mults: &[i32],
    degree: i32,
    periodic: bool,
    period: f64,
) -> Vec<f64> {
    let body = knot_sequence(knots, mults, degree);
    if !periodic || knots.len() < 2 {
        return body;
    }
    let m1 = (degree + 1 - mults[0]).max(0);
    let mut prefix = Vec::new();
    let mut j = knots.len() - 2;
    let mut m = 1i32;
    for _ in 0..m1 {
        prefix.push(knots[j] - period);
        m += 1;
        if m > mults[j] && j > 0 {
            j -= 1;
            m = 1;
        }
    }
    prefix.reverse();
    prefix.extend(body);
    prefix
}

/// `GeomConvert::SurfaceToBSplineSurface` (`GeomConvert_1.cxx:342-965`).
pub fn surface_to_bspline_surface(sr: &dyn Surface) -> Result<GeomBSplineSurface, ConvertError> {
    let (u1, u2) = sr.u_range();
    let (v1, v2) = sr.v_range();
    let mut u_first = u1.min(u2);
    let mut u_last = u1.max(u2);
    let mut v_first = v1.min(v2);
    let mut v_last = v1.max(v2);

    // `cxx:354-358`.
    if Precision::is_infinite(u_first)
        || Precision::is_infinite(u_last)
        || Precision::is_infinite(v_first)
        || Precision::is_infinite(v_last)
    {
        return Err(ConvertError::DomainError);
    }

    // `cxx:363-371`: offset with an equivalent surface recurses.
    if sr.is_offset_surface() {
        if let Some(equiv) = sr.offset_equivalent_surface() {
            return surface_to_bspline_surface(equiv.as_ref());
        }
    }

    let s: Arc<dyn Surface> = Arc::from(sr.clone_dyn());

    // `cxx:374-789`: rectangular trimmed arm.
    if let Some(basis) = s.rectangular_trimmed_basis() {
        u_first = u1;
        u_last = u2;
        v_first = v1;
        v_last = v2;
        let mut surf = basis;
        // Nested offset under the trim (`cxx:384-397`).
        if surf.is_offset_surface() {
            if let Some(equiv) = surf.offset_equivalent_surface() {
                surf = equiv;
            }
        }
        // Nested trim (`cxx:399-404`).
        if surf.rectangular_trimmed_basis().is_some() {
            let nested = GeomRectangularTrimmedSurface::uv(
                surf,
                u_first,
                u_last,
                v_first,
                v_last,
            )
            .map_err(|_| ConvertError::ConstructionError)?;
            return surface_to_bspline_surface(&nested);
        }
        return trimmed_basis_to_bspline(sr, surf.as_ref(), u_first, u_last, v_first, v_last);
    }

    // Non-trimmed arm (`cxx:791-961`).
    untrimmed_to_bspline(s.as_ref(), u_first, u_last, v_first, v_last)
}

fn trimmed_basis_to_bspline(
    trimmed: &dyn Surface,
    surf: &dyn Surface,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
) -> Result<GeomBSplineSurface, ConvertError> {
    // Plane (`cxx:410-432`).
    if surf.gp_pln().is_some() && !surf.is_surface_of_revolution() {
        return plane_patch(trimmed, u1, u2, v1, v2);
    }
    // Cylinder / cone / sphere / torus (`cxx:433-543`).
    if let Some(built) = elementary_patch(surf, u1, u2, v1, v2)
        .map_err(|_| ConvertError::ConstructionError)?
    {
        return Ok(built);
    }
    // Revolution (`cxx:544-644`).
    if surf.is_surface_of_revolution() {
        return revolution_bspline(surf, u1, u2, v1, v2);
    }
    // Linear extrusion (`cxx:646-691`).
    if surf.is_surface_of_linear_extrusion() {
        return extrusion_bspline(trimmed, surf, u1, u2, v1, v2);
    }
    // Bezier (`cxx:693-730`).
    if surf.is_bezier_surface() {
        return trimmed_bezier_bspline(surf, u1, u2, v1, v2);
    }
    // BSpline (`cxx:732-768`).
    if surf.is_bspline_surface() {
        return trimmed_bspline(surf, u1, u2, v1, v2);
    }
    // Approx fallthrough (`cxx:771-787`).
    approx_trimmed(trimmed, u1, u2, v1, v2)
}

fn untrimmed_to_bspline(
    surf: &dyn Surface,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
) -> Result<GeomBSplineSurface, ConvertError> {
    // Full elementary sphere / torus (`cxx:794-810`).
    if let Some(built) = elementary_patch(surf, u1, u2, v1, v2)
        .map_err(|_| ConvertError::ConstructionError)?
    {
        return Ok(built);
    }
    // Full revolution (`cxx:812-888`).
    if surf.is_surface_of_revolution() {
        return revolution_bspline(surf, u1, u2, v1, v2);
    }
    // Bezier / BSpline copy (`cxx:890-933` equivalents via osculating).
    if surf.is_bezier_surface() || surf.is_bspline_surface() {
        return surf
            .osculating_bspline()
            .ok_or(ConvertError::ConstructionError);
    }
    // Approx (`cxx:935-961`).
    approx_untrimmed(surf)
}

fn plane_patch(
    surf: &dyn Surface,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
) -> Result<GeomBSplineSurface, ConvertError> {
    // `GeomConvert_1.cxx:410-432`.
    let poles = vec![
        vec![surf.d0(u1, v1), surf.d0(u1, v2)],
        vec![surf.d0(u2, v1), surf.d0(u2, v2)],
    ];
    let knots_u = knot_sequence(&[u1, u2], &[2, 2], 1);
    let knots_v = knot_sequence(&[v1, v2], &[2, 2], 1);
    GeomBSplineSurface::new(poles, knots_u, knots_v, 1, 1)
        .map_err(|_| ConvertError::ConstructionError)
}

fn trimmed_bezier_bspline(
    basis: &dyn Surface,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
) -> Result<GeomBSplineSurface, ConvertError> {
    // `GeomConvert_1.cxx:693-730`.
    let (poles, n_u, n_v) = basis
        .bezier_control_grid()
        .ok_or(ConvertError::ConstructionError)?;
    let mut bez =
        GeomBezierSurface::new(poles, n_u, n_v).map_err(|_| ConvertError::ConstructionError)?;
    if let Some((weights, u_rat, v_rat)) = basis.bezier_weights() {
        bez.adopt_weights(weights, u_rat, v_rat);
    }
    bez.segment(u1, u2, v1, v2);
    bez.converted_bspline()
        .ok_or(ConvertError::ConstructionError)
}

fn trimmed_bspline(
    basis: &dyn Surface,
    mut u1: f64,
    mut u2: f64,
    mut v1: f64,
    mut v2: f64,
) -> Result<GeomBSplineSurface, ConvertError> {
    // `GeomConvert_1.cxx:732-768`.
    let mut bs = basis
        .osculating_bspline()
        .ok_or(ConvertError::ConstructionError)?;
    let (umin, umax) = basis.u_range();
    let (vmin, vmax) = basis.v_range();
    if !basis.is_u_periodic() {
        if u1 < umin {
            u1 = umin;
        }
        if u2 > umax {
            u2 = umax;
        }
    }
    if !basis.is_v_periodic() {
        if v1 < vmin {
            v1 = vmin;
        }
        if v2 > vmax {
            v2 = vmax;
        }
    }
    if basis.is_u_periodic() || basis.is_v_periodic() {
        bs.check_and_segment(u1, u2, v1, v2)
            .map_err(|_| ConvertError::ConstructionError)?;
    } else {
        bs.segment_uv(u1, u2, v1, v2, PCONFUSION, PCONFUSION)
            .map_err(|_| ConvertError::ConstructionError)?;
    }
    Ok(bs)
}

fn extrusion_bspline(
    trimmed: &dyn Surface,
    extru: &dyn Surface,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
) -> Result<GeomBSplineSurface, ConvertError> {
    // `GeomConvert_1.cxx:646-691`.
    let meridian = extru
        .extrusion_basis_curve()
        .ok_or(ConvertError::ConstructionError)?;
    let direction = extru
        .extrusion_direction()
        .ok_or(ConvertError::ConstructionError)?;
    let curve = if trimmed.is_u_closed() {
        curve_to_bspline_curve(meridian.as_ref(), ParameterisationType::TgtThetaOver2)
    } else {
        let span = GeomTrimmedCurve::new(meridian, u1, u2);
        curve_to_bspline_curve(&span, ParameterisationType::TgtThetaOver2)
    }?;
    let (u_knots, u_mults) = curve.distinct_knots_and_mults();
    let along = GpVec::from_xyz(direction.xyz());
    let dv1 = along.multiplied_scalar(v1);
    let dv2 = along.multiplied_scalar(v2);
    let nu = curve.poles.len();
    let mut poles = Vec::with_capacity(nu);
    let mut weights = Vec::with_capacity(nu);
    for i in 0..nu {
        let w = curve.weight((i as i32) + 1);
        poles.push(vec![
            curve.poles[i].translated_vec(&dv1),
            curve.poles[i].translated_vec(&dv2),
        ]);
        weights.push(vec![w, w]);
    }
    let period = u_knots.last().copied().unwrap_or(0.0) - u_knots.first().copied().unwrap_or(0.0);
    let flat_u = flat_knots(&u_knots, &u_mults, curve.degree as i32, curve.periodic(), period);
    let flat_v = knot_sequence(&[v1, v2], &[2, 2], 1);
    let mut built = GeomBSplineSurface::rational(poles, weights, flat_u, flat_v, curve.degree, 1)
        .map_err(|_| ConvertError::ConstructionError)?;
    built.set_u_periodic_flag(curve.periodic());
    built.set_v_periodic_flag(false);
    Ok(built)
}

fn revolution_bspline(
    surf: &dyn Surface,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
) -> Result<GeomBSplineSurface, ConvertError> {
    // `GeomConvert_1.cxx:544-644`.
    let meridian = surf
        .revolution_basis_curve()
        .ok_or(ConvertError::ConstructionError)?;
    let axis = surf
        .revolution_axis()
        .ok_or(ConvertError::ConstructionError)?;
    let v_closed = v_span_closed(surf, v1, v2);
    let curve = if v_closed {
        curve_to_bspline_curve(meridian.as_ref(), ParameterisationType::TgtThetaOver2)
    } else {
        let trimmed = GeomTrimmedCurve::new(meridian, v1, v2);
        curve_to_bspline_curve(&trimmed, ParameterisationType::TgtThetaOver2)
    }?;
    let u_periodic = surf.is_u_periodic() && (u2 - u1 - surf.u_period()).abs() <= PCONFUSION;
    let (nb_u, nb_knots, alfa, periodic) = if u_periodic {
        (6usize, 4usize, PI / 3.0, true)
    } else {
        let spans = (1.2 * (u2 - u1) / PI).trunc() as usize + 1;
        let alfa = (u2 - u1) / (spans as f64 * 2.0);
        (2 * spans + 1, spans + 1, alfa, false)
    };
    let mut u_knots = Vec::with_capacity(nb_knots);
    let mut u_mults = vec![2i32; nb_knots];
    for i in 0..nb_knots {
        u_knots.push(u1 + i as f64 * 2.0 * alfa);
    }
    if !periodic {
        u_mults[0] += 1;
        u_mults[nb_knots - 1] += 1;
    }
    let nv = curve.poles.len();
    let mut meridian_poles = curve.poles.clone();
    let mut poles = vec![vec![GpPnt::new(0.0, 0.0, 0.0); nv]; nb_u];
    let mut weights = vec![vec![1.0; nv]; nb_u];
    let mut iu = 0usize;
    while iu < nb_u {
        let mut rot = GpTrsf::identity();
        rot.set_rotation_ax1(&axis, u1 + iu as f64 * alfa)
            .map_err(|_| ConvertError::ConstructionError)?;
        for j in 0..nv {
            poles[iu][j] = meridian_poles[j].transformed(&rot);
            weights[iu][j] = curve_weight(&curve, j);
        }
        iu += 2;
    }
    let mut aff = GpGTrsf::identity();
    aff.set_affinity_ax1(&axis, 1.0 / alfa.cos());
    for pole in &mut meridian_poles {
        let mut xyz = *pole.xyz();
        aff.transforms(&mut xyz);
        *pole = GpPnt::from_xyz(&xyz);
    }
    let mut iu = 1usize;
    while iu < nb_u {
        let mut rot = GpTrsf::identity();
        rot.set_rotation_ax1(&axis, u1 + iu as f64 * alfa)
            .map_err(|_| ConvertError::ConstructionError)?;
        for j in 0..nv {
            poles[iu][j] = meridian_poles[j].transformed(&rot);
            weights[iu][j] = curve_weight(&curve, j) * alfa.cos();
        }
        iu += 2;
    }
    let knots_u = flat_knots(&u_knots, &u_mults, 2, periodic, u2 - u1);
    let knots_v = curve.knots.clone();
    let mut built = GeomBSplineSurface::rational(poles, weights, knots_u, knots_v, 2, curve.degree)
        .map_err(|_| ConvertError::ConstructionError)?;
    built.set_u_periodic_flag(periodic);
    built.set_v_periodic_flag(curve.periodic());
    Ok(built)
}

fn curve_weight(curve: &GeomBSplineCurve, index: usize) -> f64 {
    curve.weights.as_ref().map(|w| w[index]).unwrap_or(1.0)
}

fn v_span_closed(surf: &dyn Surface, v1: f64, v2: f64) -> bool {
    if !surf.is_v_periodic() {
        return false;
    }
    let length = v2 - v1;
    let period = surf.v_period();
    length > PCONFUSION && (length - (length / period).round() * period).abs() <= PCONFUSION
}

fn max_seg_cn(surf: &dyn Surface) -> Result<i32, ConvertError> {
    // `GeomConvert_1.cxx:785` / `:959`.
    const CN: u8 = 6;
    let nu = surf
        .nb_u_intervals(CN)
        .checked_add(1)
        .ok_or(ConvertError::ConstructionError)?;
    let nv = surf
        .nb_v_intervals(CN)
        .checked_add(1)
        .ok_or(ConvertError::ConstructionError)?;
    nu.checked_mul(nv)
        .and_then(|p| p.checked_mul(4))
        .ok_or(ConvertError::ConstructionError)
}

fn approx_trimmed(
    surf: &dyn Surface,
    u1: f64,
    u2: f64,
    v1: f64,
    v2: f64,
) -> Result<GeomBSplineSurface, ConvertError> {
    // `GeomConvert_1.cxx:771-787`.
    const C2: u8 = 4;
    let order = if surf.nb_u_intervals(C2) > 1 || surf.nb_v_intervals(C2) > 1 {
        Shape::C1
    } else {
        Shape::C2
    };
    let max_seg = max_seg_cn(surf)?;
    let _ = (u1, u2, v1, v2);
    let approx = GeomConvertApproxSurface::new(surf, 1.0e-4, order, order, 14, 14, max_seg, 1);
    approx
        .into_surface()
        .ok_or(ConvertError::ConstructionError)
}

fn approx_untrimmed(surf: &dyn Surface) -> Result<GeomBSplineSurface, ConvertError> {
    // `GeomConvert_1.cxx:935-961`.
    let order_u = if surf.is_cnu(2).unwrap_or(false) {
        Shape::C2
    } else if surf.is_cnu(1).unwrap_or(false) {
        Shape::C1
    } else {
        Shape::C0
    };
    let order_v = if surf.is_cnv(2).unwrap_or(false) {
        Shape::C2
    } else if surf.is_cnv(1).unwrap_or(false) {
        Shape::C1
    } else {
        Shape::C0
    };
    let max_seg = max_seg_cn(surf)?;
    let approx =
        GeomConvertApproxSurface::new(surf, 1.0e-4, order_u, order_v, 14, 14, max_seg, 1);
    approx
        .into_surface()
        .ok_or(ConvertError::ConstructionError)
}
