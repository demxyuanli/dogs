//! `StepToGeom::MakeDirection` / `MakeDirection2d` (`StepToGeom.cxx:1461-1499`).

use occt_core::gp::{GpDir, GpDir2d, GpXyz, GpXY};
use occt_core::precision::Precision;
use occt_core::RESOLUTION;

use crate::step::step_geom::Direction;

/// `StepToGeom::MakeDirection` (`cxx:1461-1479`).
pub fn make_direction(sd: &Direction) -> Option<GpDir> {
    if sd.nb_direction_ratios() < 3 {
        return None;
    }
    let x = sd.direction_ratios_value(1)?;
    let y = sd.direction_ratios_value(2)?;
    let z = sd.direction_ratios_value(3)?;
    if Precision::is_infinite(x) || Precision::is_infinite(y) || Precision::is_infinite(z) {
        return None;
    }
    let xyz = GpXyz::new(x, y, z);
    if xyz.square_modulus() <= RESOLUTION * RESOLUTION {
        return None;
    }
    GpDir::from_xyz(&xyz).ok()
}

/// `StepToGeom::MakeDirection2d` (`cxx:1486-1499`).
pub fn make_direction2d(sd: &Direction) -> Option<GpDir2d> {
    if sd.nb_direction_ratios() < 2 {
        return None;
    }
    let x = sd.direction_ratios_value(1)?;
    let y = sd.direction_ratios_value(2)?;
    let xy = GpXY::new(x, y);
    if xy.square_modulus() <= RESOLUTION * RESOLUTION {
        return None;
    }
    GpDir2d::new(x, y).ok()
}
