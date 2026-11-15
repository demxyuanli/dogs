//! `StepToGeom::MakeAxis1Placement` (`StepToGeom.cxx:142-163`).

use occt_core::gp::dir::DirAxis;
use occt_core::gp::{GpAx1, GpDir};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::Axis1Placement;

use super::cartesian_point::make_cartesian_point;
use super::direction::make_direction;

/// `StepToGeom::MakeAxis1Placement` (`cxx:142-163`).
pub fn make_axis1_placement(
    sa: &Axis1Placement,
    factors: &StepDataFactors,
) -> Option<GpAx1> {
    let p = make_cartesian_point(&sa.location, factors)?;
    let mut d = GpDir::from_axis(DirAxis::Z);
    if sa.has_axis() {
        if let Some(axis) = &sa.axis {
            if let Some(d1) = make_direction(axis) {
                d = d1;
            }
        }
    }
    Some(GpAx1::new(p, d))
}
