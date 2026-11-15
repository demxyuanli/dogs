//! `GeomToStep_MakeAxis1Placement` (`GeomToStep_MakeAxis1Placement.cxx`).

use std::sync::Arc;

use occt_core::gp::GpAx1;

use super::super::control::actor_write::helpers::StepGeomItem;
use super::super::control::write_params::StepDataFactors;
use super::cartesian_point::MakeCartesianPoint;
use super::direction::MakeDirection;
use super::{length_scale, GeomToStepRoot};

/// `GeomToStep_MakeAxis1Placement`.
#[derive(Debug, Clone)]
pub struct MakeAxis1Placement {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeAxis1Placement {
    /// From `gp_Ax1`.
    pub fn from_ax1(a: &GpAx1, factors: &StepDataFactors) -> Self {
        let p = MakeCartesianPoint::from_point(a.location(), length_scale(factors));
        let d = MakeDirection::from_dir(a.direction());
        let mut axe = StepGeomItem::new("AXIS1_PLACEMENT");
        if let Some(loc) = p.value() {
            axe.push_ref(loc);
        }
        if let Some(axis) = d.value() {
            axe.push_ref(axis);
        }
        Self {
            root: GeomToStepRoot { done: true },
            value: Some(Arc::new(axe)),
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.value.clone()
    }
}
