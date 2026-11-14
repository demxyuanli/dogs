//! Torus / sphere conversion arm of GeomConvert_SurfToAnaSurf.

use std::sync::Arc;

use occt_core::gp::{GpAx3, GpCirc, GpDir, GpSphere, GpTorus};
use crate::circle::GeomCircle;
use crate::curve::Curve;
use crate::sphere::GeomSphere;
use crate::surface::Surface;
use crate::torus::GeomTorus;

use super::super::curve_to_ana_curve::{compute_curve, get_circle};
use super::super::ConvType;

pub(super) fn try_torus_sphere(
    the_surf: &dyn Surface,
    circle: &GeomCircle,
    other_circle: &GeomCircle,
    param1: f64,
    param2: f64,
    a_param1_to_crv: f64,
    a_param2_to_crv: f64,
    toler: f64,
    is_try_u_major: bool,
) -> Option<Arc<dyn Surface>> {
    let r = circle.gp_circ()?.radius();
    let (iso1, iso2) = if is_try_u_major {
        (
            the_surf.v_iso_curve(param1 + (param2 - param1) / 3.0)?,
            the_surf.v_iso_curve(param1 + (param2 - param1) * 2.0 / 3.0)?,
        )
    } else {
        (
            the_surf.u_iso_curve(param1 + (param2 - param1) / 3.0)?,
            the_surf.u_iso_curve(param1 + (param2 - param1) * 2.0 / 3.0)?,
        )
    };
    let mut cf = 0.0;
    let mut cl = 0.0;
    let mut a_gap1 = 0.0;
    let mut a_gap2 = 0.0;
    let crv1 = compute_curve(
        iso1.as_ref(),
        toler,
        a_param1_to_crv,
        a_param2_to_crv,
        &mut cf,
        &mut cl,
        &mut a_gap1,
        ConvType::Target,
        occt_core::kernel::geomabs::CurveType::Circle,
    )?;
    let crv2 = compute_curve(
        iso2.as_ref(),
        toler,
        a_param1_to_crv,
        a_param2_to_crv,
        &mut cf,
        &mut cl,
        &mut a_gap2,
        ConvType::Target,
        occt_core::kernel::geomabs::CurveType::Circle,
    )?;
    let a_circle1 = crv1.gp_circ()?;
    let a_circle2 = crv2.gp_circ()?;
    let r1 = a_circle1.radius();
    let r2 = a_circle2.radius();
    if (r - r1).abs() > toler || (r - r2).abs() > toler {
        return None;
    }
    let a_pnt1 = circle.gp_circ()?.location();
    let a_pnt2 = a_circle1.location();
    let a_pnt3 = a_circle2.location();
    let d0 = a_pnt1.distance(&a_pnt2);
    let d1 = a_pnt1.distance(&a_pnt3);
    if d0 < toler || d1 < toler {
        let main_dir = other_circle.gp_circ()?.position().direction();
        let Ok(axes) = GpAx3::from_point_dir(circle.gp_circ()?.location(), main_dir) else {
            return None;
        };
        let Ok(sph) = GpSphere::new(axes, r) else {
            return None;
        };
        return Some(Arc::new(GeomSphere::new(sph)));
    }
    let mut circ = GpCirc::default();
    if !get_circle(&mut circ, &a_pnt1, &a_pnt2, &a_pnt3) {
        return None;
    }
    let a_major_r = circ.radius();
    let a_center = circ.location();
    let Ok(a_dir) = GpDir::from_xyz(
        &a_pnt1
            .coord
            .subtracted(&a_center.coord)
            .crossed(&a_pnt3.coord.subtracted(&a_center.coord)),
    ) else {
        return None;
    };
    let Ok(an_ax3) = GpAx3::from_point_dir(a_center, a_dir) else {
        return None;
    };
    let Ok(tor) = GpTorus::new(an_ax3, a_major_r, r) else {
        return None;
    };
    Some(Arc::new(GeomTorus::new(tor)))
}
