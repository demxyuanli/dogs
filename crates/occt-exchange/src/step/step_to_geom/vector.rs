//! `StepToGeom::MakeVectorWithMagnitude` / `MakeVectorWithMagnitude2d`
//! (`StepToGeom.cxx:2569-2598`).

use occt_core::gp::{GpVec, GpVec2d};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::Vector;

use super::direction::{make_direction, make_direction2d};

/// `StepToGeom::MakeVectorWithMagnitude` (`cxx:2569-2581`).
pub fn make_vector_with_magnitude(sv: &Vector, factors: &StepDataFactors) -> Option<GpVec> {
    let d = make_direction(&sv.orientation)?;
    let xyz = d.xyz().multiplied(sv.magnitude * factors.length_factor);
    Some(GpVec::from_xyz(&xyz))
}

/// `StepToGeom::MakeVectorWithMagnitude2d` (`cxx:2587-2598`) — no length scale.
pub fn make_vector_with_magnitude2d(sv: &Vector) -> Option<GpVec2d> {
    let d = make_direction2d(&sv.orientation)?;
    Some(GpVec2d::from_xy(occt_core::gp::GpXY::new(
        d.x * sv.magnitude,
        d.y * sv.magnitude,
    )))
}
