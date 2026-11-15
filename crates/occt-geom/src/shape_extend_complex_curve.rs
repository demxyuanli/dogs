//! Minimal `ShapeExtend_ComplexCurve` (`ShapeExtend_ComplexCurve.hxx/.cxx`).
//!
//! Only the `NbCurves` / `Curve(i)` surface required by
//! `ShapeAnalysis_Curve::IsPlanar` (`cxx:1235-1251`) is ported. Eval /
//! `LocateParameter` / connectivity stay with concrete subclasses.

use std::sync::Arc;

use occt_core::gp::{GpPnt, GpTrsf, GpVec};

use crate::curve::{Curve, ShapeExtendComplexCurve};

/// Minimal `ShapeExtend_ComplexCurve` holder (`hxx:29-99`).
///
/// Stores the segment list `NbCurves` / `Curve(i)` answer. Parameter-space
/// eval (`EvalD0` and friends) needs `LocateParameter`, which remains pure
/// virtual in OCCT — those methods panic until a subclass supplies them.
#[derive(Clone)]
pub struct GeomShapeExtendComplexCurve {
    /// Segment curves, index `Curve(i)` is `segments[i - 1]`.
    segments: Vec<Arc<dyn Curve>>,
    /// `myClosed` (`hxx:98`).
    closed: bool,
}

impl GeomShapeExtendComplexCurve {
    /// Empty complex curve (`cxx:29-32`): `myClosed = false`.
    pub fn new() -> Self {
        Self {
            segments: Vec::new(),
            closed: false,
        }
    }

    /// Build from an ordered segment list.
    pub fn from_segments(segments: Vec<Arc<dyn Curve>>) -> Self {
        Self {
            segments,
            closed: false,
        }
    }

    /// `myClosed` accessor (`lxx:40-43`).
    pub fn set_closed(&mut self, closed: bool) {
        self.closed = closed;
    }
}

impl Default for GeomShapeExtendComplexCurve {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeExtendComplexCurve for GeomShapeExtendComplexCurve {
    fn nb_curves(&self) -> i32 {
        self.segments.len() as i32
    }

    fn curve(&self, index: i32) -> Arc<dyn Curve> {
        self.segments[(index as usize) - 1].clone()
    }
}

impl Curve for GeomShapeExtendComplexCurve {
    fn as_shape_extend_complex_curve(&self) -> Option<&dyn ShapeExtendComplexCurve> {
        Some(self)
    }

    /// `EvalD0` (`cxx:46-51`) needs `LocateParameter` — unported here.
    fn d0(&self, _u: f64) -> GpPnt {
        panic!("ShapeExtend_ComplexCurve::EvalD0 requires LocateParameter");
    }

    fn d1(&self, _u: f64) -> (GpPnt, GpVec) {
        panic!("ShapeExtend_ComplexCurve::EvalD1 requires LocateParameter");
    }

    fn d2(&self, _u: f64) -> (GpPnt, GpVec, GpVec) {
        panic!("ShapeExtend_ComplexCurve::EvalD2 requires LocateParameter");
    }

    /// `FirstParameter` (`lxx:26-29`): always 0.
    fn first_parameter(&self) -> f64 {
        0.0
    }

    /// `LastParameter` (`lxx:33-36`): always 1.
    fn last_parameter(&self) -> f64 {
        1.0
    }

    /// `IsClosed` (`lxx:40-43`).
    fn is_closed(&self) -> bool {
        self.closed
    }

    /// `IsPeriodic` (`lxx:47-50`): false.
    fn is_periodic(&self) -> bool {
        false
    }

    /// `Continuity` (`lxx:54-57`): `GeomAbs_C0`.
    fn continuity(&self) -> u8 {
        0
    }

    /// `ReversedParameter` (`lxx:19-22`): `1 - U`.
    fn reversed_parameter(&self, u: f64) -> f64 {
        1.0 - u
    }

    /// `Transform` (`cxx:36-42`): each segment.
    fn transform(&mut self, t: &GpTrsf) {
        for seg in &mut self.segments {
            *seg = Arc::from(seg.transformed(t));
        }
    }

    /// `Geom_Curve::Reverse` is pure virtual; subclasses supply it.
    fn reverse(&mut self) {
        panic!("ShapeExtend_ComplexCurve::Reverse is subclass-defined");
    }

    fn clone_dyn(&self) -> Box<dyn Curve> {
        Box::new(self.clone())
    }
}
