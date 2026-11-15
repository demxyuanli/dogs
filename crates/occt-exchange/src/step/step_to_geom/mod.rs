//! `StepToGeom` package (`TKDESTEP/StepToGeom/StepToGeom.cxx`).
//!
//! Typed makers for ActorRead `ComputeTransformation` / `ComputeSRRWT` and
//! StepToTopoDS geometry arms. Inputs are [`crate::step::step_geom`] payloads.

mod axis1;
mod axis2;
mod bspline_curve;
mod bspline_surface;
mod cartesian_point;
mod circle;
mod curve;
mod direction;
mod elementary_surfaces;
mod ellipse;
mod line;
mod plane;
mod surface;
mod swept_surface;
mod transformation3d;
mod trimmed_curve;
mod vector;

pub use axis1::make_axis1_placement;
pub use axis2::{make_axis2_placement, Axis2Placement};
pub use bspline_curve::make_bspline_curve;
pub use bspline_surface::make_bspline_surface;
pub use cartesian_point::{make_cartesian_point, make_cartesian_point2d};
pub use circle::make_circle;
pub use curve::{
    make_bounded_curve, make_circle_curve, make_conic, make_curve, make_ellipse_curve, CurveInput,
};
pub use direction::{make_direction, make_direction2d};
pub use elementary_surfaces::{
    make_conical_surface, make_cylindrical_surface, make_plane_entity, make_spherical_surface,
    make_toroidal_surface,
};
pub use ellipse::make_ellipse;
pub use line::{make_line, make_line2d, Line};
pub use plane::make_plane;
pub use surface::{
    make_bounded_surface, make_elementary_surface, make_surface, SurfaceInput,
};
pub use swept_surface::{make_surface_of_linear_extrusion, make_surface_of_revolution};
pub use transformation3d::make_transformation3d;
pub use trimmed_curve::{extract_parameter, make_trimmed_curve};
pub use vector::{make_vector_with_magnitude, make_vector_with_magnitude2d};

use occt_core::gp::{GpAx2, GpTrsf};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{Axis2Placement3d, CartesianTransformationOperator3d};

/// Convenience: `MakeAxis2Placement` returning `gp_Ax2` (`cxx:169-212`).
pub fn axis2_from_step(
    sa: &Axis2Placement3d,
    factors: &StepDataFactors,
) -> Option<GpAx2> {
    make_axis2_placement(sa, factors).map(|a| a.ax2())
}

/// Convenience: `MakeTransformation3d` (`cxx:2153-2214`).
pub fn trsf_from_step(
    scto: &CartesianTransformationOperator3d,
    factors: &StepDataFactors,
) -> Option<GpTrsf> {
    let mut ct = GpTrsf::identity();
    if make_transformation3d(scto, &mut ct, factors) {
        Some(ct)
    } else {
        None
    }
}
