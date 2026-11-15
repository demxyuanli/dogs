//! `StepToGeom` package (`TKDESTEP/StepToGeom/StepToGeom.cxx`).
//!
//! Typed makers for ActorRead `ComputeTransformation` / `ComputeSRRWT` and
//! StepToTopoDS geometry arms. Inputs are [`crate::step::step_geom`] payloads.

mod axis1;
mod axis2;
mod cartesian_point;
mod direction;
mod line;
mod plane;
mod transformation3d;
mod vector;

pub use axis1::make_axis1_placement;
pub use axis2::{make_axis2_placement, Axis2Placement};
pub use cartesian_point::{make_cartesian_point, make_cartesian_point2d};
pub use direction::{make_direction, make_direction2d};
pub use line::{make_line, make_line2d, Line};
pub use plane::make_plane;
pub use transformation3d::make_transformation3d;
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
