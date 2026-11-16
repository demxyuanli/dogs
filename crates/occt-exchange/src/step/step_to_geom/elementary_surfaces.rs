//! Elementary surface makers (`StepToGeom.cxx` cone/cylinder/sphere/torus/plane).

use occt_core::gp::{GpAx3, GpCone, GpCylinder, GpSphere, GpTorus};
use occt_core::ANGULAR;
use occt_geom::{GeomCone, GeomCylinder, GeomPlane, GeomSphere, GeomTorus};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{
    ConicalSurface, CylindricalSurface, Plane, SphericalSurface, ToroidalSurface,
};

use super::axis2_from_step;
use super::plane::make_plane as make_plane_from_ax2;

/// `StepToGeom::MakePlane` via typed [`Plane`] (`cxx:1738-1747`).
pub fn make_plane_entity(sp: &Plane, factors: &StepDataFactors) -> Option<GeomPlane> {
    let pln = make_plane_from_ax2(&sp.position, factors)?;
    Some(GeomPlane::new(pln))
}

/// `StepToGeom::MakeCylindricalSurface` (`cxx:1445-1454`).
pub fn make_cylindrical_surface(
    ss: &CylindricalSurface,
    factors: &StepDataFactors,
) -> Option<GeomCylinder> {
    let ax2 = axis2_from_step(&ss.position, factors)?;
    let r = ss.radius * factors.length_factor;
    let cyl = GpCylinder::new(GpAx3::from_ax2(&ax2), r).ok()?;
    Some(GeomCylinder::new(cyl))
}

/// `StepToGeom::MakeConicalSurface` (`cxx:1308-1321`).
pub fn make_conical_surface(ss: &ConicalSurface, factors: &StepDataFactors) -> Option<GeomCone> {
    let ax2 = axis2_from_step(&ss.position, factors)?;
    let r = ss.radius * factors.length_factor;
    // OCC STEP cones use a positive SemiAngle; DirectFaces may still leave a
    // signed value. Take abs so negative exports round-trip (`cxx:1316` scale).
    let ang = (ss.semi_angle * factors.plane_angle_factor)
        .abs()
        .max(ANGULAR);
    let cone = GpCone::new(GpAx3::from_ax2(&ax2), r, ang).ok()?;
    Some(GeomCone::new(cone))
}

/// `StepToGeom::MakeSphericalSurface` (`cxx:1892-1901`).
pub fn make_spherical_surface(
    ss: &SphericalSurface,
    factors: &StepDataFactors,
) -> Option<GeomSphere> {
    let ax2 = axis2_from_step(&ss.position, factors)?;
    let r = ss.radius * factors.length_factor;
    let sph = GpSphere::new(GpAx3::from_ax2(&ax2), r).ok()?;
    Some(GeomSphere::new(sph))
}

/// `StepToGeom::MakeToroidalSurface` (`cxx:2104-2116`).
pub fn make_toroidal_surface(
    ss: &ToroidalSurface,
    factors: &StepDataFactors,
) -> Option<GeomTorus> {
    let ax2 = axis2_from_step(&ss.position, factors)?;
    let lf = factors.length_factor;
    let major = (ss.major_radius * lf).abs();
    let minor = (ss.minor_radius * lf).abs();
    let tor = GpTorus::new(GpAx3::from_ax2(&ax2), major, minor).ok()?;
    Some(GeomTorus::new(tor))
}

/// Re-export gp plane for callers that want `GpPln` (Batch42 `make_plane`).
pub use super::plane::make_plane;
