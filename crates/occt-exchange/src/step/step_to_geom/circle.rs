//! `StepToGeom::MakeCircle` (`StepToGeom.cxx:1211-1226`).

use occt_core::gp::GpCirc;
use occt_geom::GeomCircle;

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::Circle;

use super::axis2_from_step;

/// `StepToGeom::MakeCircle` (`cxx:1211-1226`).
pub fn make_circle(sc: &Circle, factors: &StepDataFactors) -> Option<GeomCircle> {
    // `AxisSelect.CaseNum == 2` → Axis2Placement3d (`cxx:1215-1223`).
    let ax2 = axis2_from_step(&sc.position, factors)?;
    let r = sc.radius * factors.length_factor;
    Some(GeomCircle::new(GpCirc::new(ax2, r)))
}
