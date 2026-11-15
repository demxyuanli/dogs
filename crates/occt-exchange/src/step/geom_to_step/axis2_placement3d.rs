//! `GeomToStep_MakeAxis2Placement3d` (`GeomToStep_MakeAxis2Placement3d.cxx`).

use std::sync::Arc;

use occt_core::gp::{GpAx2, GpAx3, GpDir, GpPnt, GpTrsf};

use super::super::control::actor_write::helpers::StepGeomItem;
use super::super::control::write_params::StepDataFactors;
use super::cartesian_point::MakeCartesianPoint;
use super::direction::MakeDirection;
use super::{length_scale, GeomToStepRoot};

/// `GeomToStep_MakeAxis2Placement3d`.
#[derive(Debug, Clone)]
pub struct MakeAxis2Placement3d {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeAxis2Placement3d {
    /// Default origin placement (`cxx:61-74`).
    pub fn default_origin(factors: &StepDataFactors) -> Self {
        Self::from_ax2(&GpAx2::standard(), factors)
    }

    /// From `gp_Ax2` (`cxx:80-91`).
    pub fn from_ax2(a: &GpAx2, factors: &StepDataFactors) -> Self {
        Self::make(a.location(), a.direction(), *a.x_direction(), factors)
    }

    /// From `gp_Ax3` (`cxx:97-108`).
    pub fn from_ax3(a: &GpAx3, factors: &StepDataFactors) -> Self {
        Self::make(a.location(), a.direction(), *a.x_direction(), factors)
    }

    /// From `gp_Trsf` (`cxx:114-129`).
    pub fn from_trsf(t: &GpTrsf, factors: &StepDataFactors) -> Self {
        let mut a = GpAx2::standard();
        a.transform(t);
        Self::from_ax2(&a, factors)
    }

    /// `MakeAxis2Placement3d` static helper (`cxx:30-55`).
    fn make(o: GpPnt, d: GpDir, x: GpDir, factors: &StepDataFactors) -> Self {
        let p = MakeCartesianPoint::from_point(&o, length_scale(factors));
        let d1 = MakeDirection::from_dir(&d);
        let d2 = MakeDirection::from_dir(&x);
        let mut axe = StepGeomItem::new("AXIS2_PLACEMENT_3D");
        if let Some(loc) = p.value() {
            axe.push_ref(loc);
        }
        if let Some(axis) = d1.value() {
            axe.push_ref(axis);
        }
        if let Some(refd) = d2.value() {
            axe.push_ref(refd);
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
