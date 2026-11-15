//! `GeomToStep_*` makers used by TopoDSToStep / ActorWrite TransferSubShape.
//!
//! Sources under `TKDESTEP/GeomToStep`.

mod axis1_placement;
mod axis2_placement3d;
mod cartesian_point;
mod cartesian_transformation;
mod direction;
mod vector;

pub use axis1_placement::MakeAxis1Placement;
pub use axis2_placement3d::MakeAxis2Placement3d;
pub use cartesian_point::MakeCartesianPoint;
pub use cartesian_transformation::MakeCartesianTransformationOperator;
pub use direction::MakeDirection;
pub use vector::MakeVector;

use std::sync::Arc;

use super::control::actor_write::helpers::StepGeomItem;
use super::control::write_params::StepDataFactors;

/// Shared done/result root for GeomToStep makers (`GeomToStep_Root`).
#[derive(Debug, Clone, Default)]
pub struct GeomToStepRoot {
    pub done: bool,
}

impl GeomToStepRoot {
    pub fn is_done(&self) -> bool {
        self.done
    }
}

pub(crate) fn item(type_name: &str) -> Arc<StepGeomItem> {
    Arc::new(StepGeomItem::new(type_name))
}

pub(crate) fn length_scale(factors: &StepDataFactors) -> f64 {
    let f = factors.length_factor;
    if f == 0.0 {
        1.0
    } else {
        f
    }
}
