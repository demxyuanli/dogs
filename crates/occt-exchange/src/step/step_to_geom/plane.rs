//! `StepToGeom::MakePlane` (`StepToGeom.cxx:1738-1747`).

use occt_core::gp::{GpAx3, GpPln};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::Axis2Placement3d;

use super::axis2_from_step;

/// `StepToGeom::MakePlane` (`cxx:1738-1747`).
pub fn make_plane(sp: &Axis2Placement3d, factors: &StepDataFactors) -> Option<GpPln> {
    let ax2 = axis2_from_step(sp, factors)?;
    Some(GpPln::new(GpAx3::from_ax2(&ax2)))
}
