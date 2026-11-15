//! Typed `StepToGeom::MakeSurface` / `MakeElementarySurface` dispatch
//! (`StepToGeom.cxx:1506-1530`, `1908-1999`).

use std::sync::Arc;

use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::{GeomOffsetSurface, Surface};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{
    BSplineSurfaceWithKnots, ConicalSurface, CylindricalSurface, OffsetSurface, Plane,
    SphericalSurface, StepGeomHandle, SurfaceOfLinearExtrusion, SurfaceOfRevolution,
    SurfaceReplica, ToroidalSurface,
};

use super::bspline_surface::make_bspline_surface;
use super::elementary_surfaces::{
    make_conical_surface, make_cylindrical_surface, make_plane_entity, make_spherical_surface,
    make_toroidal_surface,
};
use super::swept_surface::{make_surface_of_linear_extrusion, make_surface_of_revolution};
use super::transformation3d::make_transformation3d;

/// Typed surface input for `MakeSurface` / `MakeElementarySurface`.
#[derive(Debug, Clone)]
pub enum SurfaceInput {
    Plane(Plane),
    Cylindrical(CylindricalSurface),
    Conical(ConicalSurface),
    Spherical(SphericalSurface),
    Toroidal(ToroidalSurface),
    BSpline(BSplineSurfaceWithKnots),
    LinearExtrusion(SurfaceOfLinearExtrusion),
    Revolution(SurfaceOfRevolution),
    Offset(OffsetSurface),
    Replica(SurfaceReplica),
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
            StepGeomHandle::SurfaceOfLinearExtrusion(s) => {
                Some(Self::LinearExtrusion((**s).clone()))
            }
            StepGeomHandle::SurfaceOfRevolution(s) => Some(Self::Revolution((**s).clone())),
            StepGeomHandle::OffsetSurface(s) => Some(Self::Offset((**s).clone())),
            StepGeomHandle::SurfaceReplica(s) => Some(Self::Replica((**s).clone())),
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
        _ => None,
    }
}

/// `StepToGeom::MakeBoundedSurface` BSpline arm (`cxx:497+` → MakeBSplineSurface).
pub fn make_bounded_surface(
    ss: &BSplineSurfaceWithKnots,
    factors: &StepDataFactors,
) -> Option<GeomBSplineSurface> {
    make_bspline_surface(ss, factors)
}

/// OffsetSurface arm (`cxx:1939-1965`).
///
/// C0 basis is repaired via `C0ShapeToC1Shape` (`cxx:1948-1959`); if the
/// repaired surface is still C0 the arm returns null.
fn make_offset_surface(os: &OffsetSurface, factors: &StepDataFactors) -> Option<Arc<dyn Surface>> {
    use occt_core::precision::CONFUSION;
    use occt_topo::brep_lib_make_face::make_face_from_surface;
    use occt_topo::shape_upgrade::{correct_c0_basis, C0Basis};

    let basis_input = SurfaceInput::from_handle(&os.basis_surface)?;
    let mut a_basis = make_surface(&basis_input, factors)?;
    let an_offset = os.distance * factors.length_factor;
    // `continuity() == 0` → GeomAbs_C0 (`Surface::continuity` u8).
    if a_basis.continuity() == 0 {
        // `BRepBuilderAPI_MakeFace(aBasisSurface, Precision::Confusion())`
        // then `ShapeAlgo::AlgoContainer()->C0ShapeToC1Shape` (`cxx:1948-1959`).
        // A non-face repair result leaves the original C0 basis.
        let face = make_face_from_surface(a_basis.clone(), CONFUSION);
        if let Ok(C0Basis::Surface(surf)) =
            correct_c0_basis(&face, a_basis.clone(), an_offset.abs())
        {
            a_basis = surf;
        }
    }
    // `cxx:1961-1964`: only emit offset when basis is no longer C0.
    if a_basis.continuity() != 0 {
        Some(Arc::new(GeomOffsetSurface::new(a_basis, an_offset)) as Arc<dyn Surface>)
    } else {
        None
    }
}

/// SurfaceReplica arm (`cxx:1967-1986`).
fn make_surface_replica(sr: &SurfaceReplica, factors: &StepDataFactors) -> Option<Arc<dyn Surface>> {
    if sr.parent_surface.file_id() == Some(sr.entity_id) {
        return None;
    }
    let parent_input = SurfaceInput::from_handle(&sr.parent_surface)?;
    let mut s1 = make_surface(&parent_input, factors)?;
    let mut t1 = occt_core::gp::GpTrsf::identity();
    if !make_transformation3d(&sr.transformation, &mut t1, factors) {
        return None;
    }
    s1 = Arc::from(s1.transformed(&t1));
    Some(s1)
}

/// `StepToGeom::MakeSurface` (`cxx:1908-1999`) typed dispatch.
pub fn make_surface(ss: &SurfaceInput, factors: &StepDataFactors) -> Option<Arc<dyn Surface>> {
    match ss {
        SurfaceInput::BSpline(b) => {
            make_bounded_surface(b, factors).map(|s| Arc::new(s) as Arc<dyn Surface>)
        }
        SurfaceInput::LinearExtrusion(s) => make_surface_of_linear_extrusion(s, factors),
        SurfaceInput::Revolution(s) => make_surface_of_revolution(s, factors),
        SurfaceInput::Offset(s) => make_offset_surface(s, factors),
        SurfaceInput::Replica(s) => make_surface_replica(s, factors),
        other => make_elementary_surface(other, factors),
    }
}
