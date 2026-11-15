//! `StepToGeom::MakeLine` / `MakeLine2d` (`StepToGeom.cxx:1649-1688`).

use occt_core::gp::{GpAx1, GpAx2d, GpDir, GpDir2d, GpLin, GpLin2d};
use occt_core::CONFUSION;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{CartesianPoint, Vector};

use super::cartesian_point::{make_cartesian_point, make_cartesian_point2d};
use super::vector::{make_vector_with_magnitude, make_vector_with_magnitude2d};

/// Typed STEP line inputs (`StepGeom_Line`: Pnt + Dir vector).
#[derive(Debug, Clone)]
pub struct Line {
    pub pnt: CartesianPoint,
    pub dir: Vector,
}

/// `StepToGeom::MakeLine` (`cxx:1649-1667`).
pub fn make_line(sc: &Line, factors: &StepDataFactors) -> Option<GpLin> {
    let p = make_cartesian_point(&sc.pnt, factors)?;
    let d = make_vector_with_magnitude(&sc.dir, factors)?;
    if d.square_magnitude() < CONFUSION * CONFUSION {
        return None;
    }
    let v = GpDir::from_xyz(d.xyz()).ok()?;
    Some(GpLin::new(GpAx1::new(p, v)))
}

/// `StepToGeom::MakeLine2d` (`cxx:1674-1688`).
pub fn make_line2d(sc: &Line, factors: &StepDataFactors) -> Option<GpLin2d> {
    let p = make_cartesian_point2d(&sc.pnt, factors)?;
    let d = make_vector_with_magnitude2d(&sc.dir)?;
    let d1 = GpDir2d::new(d.x(), d.y()).ok()?;
    Some(GpLin2d::new(GpAx2d::new(p, d1)))
}
