//! `GeomToStep_MakeVector` (`GeomToStep_MakeVector.cxx`).

use std::sync::Arc;

use occt_core::gp::GpVec;

use super::super::control::actor_write::helpers::StepGeomItem;
use super::super::control::write_params::StepDataFactors;
use super::direction::MakeDirection;
use super::{length_scale, GeomToStepRoot};

/// `GeomToStep_MakeVector`.
#[derive(Debug, Clone)]
pub struct MakeVector {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeVector {
    /// `GeomToStep_MakeVector(V, aFactor)`.
    pub fn from_vec(v: &GpVec, factors: &StepDataFactors) -> Self {
        let mag = v.magnitude();
        let dir = if mag > 0.0 {
            MakeDirection::from_xyz(*v.xyz())
        } else {
            MakeDirection::from_xyz(occt_core::gp::GpXyz::new(0.0, 0.0, 1.0))
        };
        let mut item = StepGeomItem::new("VECTOR");
        if let Some(d) = dir.value() {
            item.push_ref(d);
        }
        item.reals.push(mag / length_scale(factors));
        Self {
            root: GeomToStepRoot { done: true },
            value: Some(Arc::new(item)),
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.value.clone()
    }
}
