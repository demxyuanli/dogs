//! `StepToGeom::MakeCartesianPoint` / `MakeCartesianPoint2d`
//! (`StepToGeom.cxx:1173-1204`).

use occt_core::gp::{GpPnt, GpPnt2d};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::CartesianPoint;

/// `StepToGeom::MakeCartesianPoint` (`cxx:1173-1186`).
pub fn make_cartesian_point(
    sp: &CartesianPoint,
    factors: &StepDataFactors,
) -> Option<GpPnt> {
    if sp.nb_coordinates() != 3 {
        return None;
    }
    let lf = factors.length_factor;
    let x = sp.coordinates_value(1)? * lf;
    let y = sp.coordinates_value(2)? * lf;
    let z = sp.coordinates_value(3)? * lf;
    Some(GpPnt::new(x, y, z))
}

/// `StepToGeom::MakeCartesianPoint2d` (`cxx:1193-1204`) — no length scale.
pub fn make_cartesian_point2d(
    sp: &CartesianPoint,
    _factors: &StepDataFactors,
) -> Option<GpPnt2d> {
    if sp.nb_coordinates() != 2 {
        return None;
    }
    let x = sp.coordinates_value(1)?;
    let y = sp.coordinates_value(2)?;
    Some(GpPnt2d::new(x, y))
}
