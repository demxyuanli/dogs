//! `GeomToStep_MakeDirection` (`GeomToStep_MakeDirection.cxx`).

use std::sync::Arc;

use occt_core::gp::{GpDir, GpXyz};

use super::super::control::actor_write::helpers::StepGeomItem;
use super::GeomToStepRoot;

/// `GeomToStep_MakeDirection`.
#[derive(Debug, Clone)]
pub struct MakeDirection {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeDirection {
    /// `GeomToStep_MakeDirection(D)` from `gp_Dir`.
    pub fn from_dir(d: &GpDir) -> Self {
        Self::from_xyz(*d.xyz())
    }

    /// From `gp_XYZ` row (cartesian transformation axes).
    pub fn from_xyz(xyz: GpXyz) -> Self {
        let mut item = StepGeomItem::new("DIRECTION");
        item.reals = vec![xyz.x(), xyz.y(), xyz.z()];
        Self {
            root: GeomToStepRoot { done: true },
            value: Some(Arc::new(item)),
        }
    }

    /// 2d `DIRECTION` from XY components.
    pub fn from_xy(x: f64, y: f64) -> Self {
        let mut item = StepGeomItem::new("DIRECTION");
        item.reals = vec![x, y];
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
