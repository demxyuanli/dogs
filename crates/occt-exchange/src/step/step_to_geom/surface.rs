//! Typed `StepToGeom::MakeSurface` / `MakeElementarySurface` dispatch
//! (`StepToGeom.cxx:1506-1530`, `1908-1999`).

use std::sync::Arc;

use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::Surface;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{
    BSplineSurfaceWithKnots, ConicalSurface, CylindricalSurface, Plane, SphericalSurface,
    StepGeomHandle, ToroidalSurface,
};

use super::bspline_surface::make_bspline_surface;
use super::elementary_surfaces::{
    make_conical_surface, make_cylindrical_surface, make_plane_entity, make_spherical_surface,
    make_toroidal_surface,
};

/// Typed surface input for `MakeSurface` / `MakeElementarySurface`.
#[derive(Debug, Clone)]
pub enum SurfaceInput {
    Plane(Plane),
    Cylindrical(CylindricalSurface),
    Conical(ConicalSurface),
    Spherical(SphericalSurface),
    Toroidal(ToroidalSurface),
    BSpline(BSplineSurfaceWithKnots),
}

impl SurfaceInput {
    pub fn from_handle(h: &StepGeomHandle) -> Option<Self> {
        match h {
            StepGeomHandle::Plane(p) => Some(Self::Plane((**p).clone())),
            StepGeomHandle::CylindricalSurface(s) => Some(Self::Cylindrical((**s).clone())),
            StepGeomHandle::ConicalSurface(s) => Some(Self::Conical((**s).clone())),
            StepGeomHandle::SphericalSurface(s) => Some(Self::Spherical((**s).clone())),
            StepGeomHandle::ToroidalSurface(s) => Some(Self::Toroidal((**s).clone())),
            StepGeomHandle::BSplineSurfaceWithKnots(s) => Some(Self::BSpline((**s).clone())),
            _ => None,
        }
    }
}

/// `StepToGeom::MakeElementarySurface` (`cxx:1506-1530`).
pub fn make_elementary_surface(
    ss: &SurfaceInput,
    factors: &StepDataFactors,
) -> Option<Arc<dyn Surface>> {
    match ss {
        SurfaceInput::Plane(p) => {
            make_plane_entity(p, factors).map(|s| Arc::new(s) as Arc<dyn Surface>)
        }
        SurfaceInput::Cylindrical(s) => {
            make_cylindrical_surface(s, factors).map(|s| Arc::new(s) as Arc<dyn Surface>)
        }
        SurfaceInput::Conical(s) => {
            make_conical_surface(s, factors).map(|s| Arc::new(s) as Arc<dyn Surface>)
        }
        SurfaceInput::Spherical(s) => {
            make_spherical_surface(s, factors).map(|s| Arc::new(s) as Arc<dyn Surface>)
        }
        SurfaceInput::Toroidal(s) => {
            make_toroidal_surface(s, factors).map(|s| Arc::new(s) as Arc<dyn Surface>)
        }
        SurfaceInput::BSpline(_) => None,
    }
}

/// `StepToGeom::MakeBoundedSurface` BSpline arm (`cxx:497+` → MakeBSplineSurface).
pub fn make_bounded_surface(
    ss: &BSplineSurfaceWithKnots,
    factors: &StepDataFactors,
) -> Option<GeomBSplineSurface> {
    make_bspline_surface(ss, factors)
}

/// `StepToGeom::MakeSurface` (`cxx:1908-1999`) typed dispatch.
///
/// OffsetSurface / SurfaceReplica / SweptSurface remain on the Resolver record
/// path; this covers ElementarySurface + BoundedSurface BSpline for ActorRead.
pub fn make_surface(ss: &SurfaceInput, factors: &StepDataFactors) -> Option<Arc<dyn Surface>> {
    match ss {
        SurfaceInput::BSpline(b) => {
            make_bounded_surface(b, factors).map(|s| Arc::new(s) as Arc<dyn Surface>)
        }
        other => make_elementary_surface(other, factors),
    }
}
