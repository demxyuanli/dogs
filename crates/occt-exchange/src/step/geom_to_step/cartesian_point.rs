//! `GeomToStep_MakeCartesianPoint` (`GeomToStep_MakeCartesianPoint.cxx`).

use std::sync::Arc;

use occt_core::gp::{GpPnt, GpPnt2d};

use super::super::control::actor_write::helpers::StepGeomItem;
use super::super::control::write_params::StepDataFactors;
use super::{length_scale, GeomToStepRoot};

/// `GeomToStep_MakeCartesianPoint`.
#[derive(Debug, Clone)]
pub struct MakeCartesianPoint {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeCartesianPoint {
    /// `GeomToStep_MakeCartesianPoint(P, aFactor)` (`cxx`).
    pub fn from_point(p: &GpPnt, length_factor: f64) -> Self {
        let f = if length_factor == 0.0 {
            1.0
        } else {
            length_factor
        };
        let mut item = StepGeomItem::new("CARTESIAN_POINT");
        item.reals = vec![p.x() / f, p.y() / f, p.z() / f];
        Self {
            root: GeomToStepRoot { done: true },
            value: Some(Arc::new(item)),
        }
    }

    /// Overload with [`StepDataFactors`].
    pub fn from_point_factors(p: &GpPnt, factors: &StepDataFactors) -> Self {
        Self::from_point(p, length_scale(factors))
    }

    /// 2d `CARTESIAN_POINT` (`GeomToStep_MakeCartesianPoint` 2d overload).
    pub fn from_pnt2d(p: &GpPnt2d, length_factor: f64) -> Self {
        let f = if length_factor == 0.0 {
            1.0
        } else {
            length_factor
        };
        let mut item = StepGeomItem::new("CARTESIAN_POINT");
        item.reals = vec![p.x() / f, p.y() / f];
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
