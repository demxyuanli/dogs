//! `ShapeUpgrade_SplitCurve` (`ShapeUpgrade_SplitCurve.cxx:35-128`).

use occt_core::precision::PCONFUSION;

use crate::shape_extend::{decode_status, SHAPEEXTEND_OK};

/// `ShapeUpgrade_SplitCurve` — split-value bookkeeping shared by 2d/3d tools.
#[derive(Clone, Debug)]
pub struct SplitCurve {
    /// `mySplitValues`.
    pub(crate) split_values: Vec<f64>,
    /// `myNbCurves`.
    pub(crate) nb_curves: i32,
    /// `myStatus`.
    pub(crate) status: i32,
}

impl Default for SplitCurve {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve {
    /// `ShapeUpgrade_SplitCurve()` (`cxx:35-39`).
    pub fn new() -> Self {
        Self {
            split_values: Vec::new(),
            nb_curves: 0,
            status: 0,
        }
    }

    /// `Init(First, Last)` (`cxx:43-53`).
    pub fn init(&mut self, first: f64, last: f64) {
        self.status = SHAPEEXTEND_OK;
        self.nb_curves = 1;
        self.split_values = vec![first, last];
    }

    /// `SetSplitValues` (`cxx:57-90`).
    pub fn set_split_values(&mut self, split_values: &[f64]) {
        if split_values.is_empty() {
            return;
        }
        let precision = PCONFUSION;
        let mut first = self.split_values[0];
        let mut i = 0usize;
        let len = split_values.len();
        let mut k = 1usize;
        while k < self.split_values.len() {
            let last = self.split_values[k];
            while i < len {
                if (first + precision) >= split_values[i] {
                    i += 1;
                    continue;
                }
                if (last - precision) <= split_values[i] {
                    break;
                }
                self.split_values.insert(k, split_values[i]);
                k += 1;
                i += 1;
            }
            first = last;
            k += 1;
        }
    }

    /// `Build(Segment)` (`cxx:94-97`): base does nothing beyond resetting OK.
    pub fn build(&mut self, _segment: bool) {
        self.status = SHAPEEXTEND_OK;
    }

    /// `SplitValues` (`cxx:101-104`).
    pub fn split_values(&self) -> &[f64] {
        &self.split_values
    }

    /// Mutable split values (OCCT HSequence ChangeValue / SetValue).
    pub fn split_values_mut(&mut self) -> &mut Vec<f64> {
        &mut self.split_values
    }

    /// `Perform(Segment)` (`cxx:108-114`).
    pub fn perform(&mut self, segment: bool) {
        self.compute();
        self.build(segment);
    }

    /// `Compute` (`cxx:118-121`).
    pub fn compute(&mut self) {
        self.status = SHAPEEXTEND_OK;
    }

    /// `Status` (`cxx:125-128`).
    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    pub(crate) fn or_status(&mut self, bit: i32) {
        self.status |= bit;
    }

    pub(crate) fn set_status(&mut self, status: i32) {
        self.status = status;
    }

    pub(crate) fn raw_status(&self) -> i32 {
        self.status
    }
}
