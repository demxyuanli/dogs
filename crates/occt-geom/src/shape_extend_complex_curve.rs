//! `ShapeExtend_ComplexCurve` (`ShapeExtend_ComplexCurve.hxx/.cxx/.lxx`).
//!
//! Ports the concrete base methods: `Transform`, `EvalD0`..`EvalDN`,
//! `CheckConnectivity`, `TransformDN`, plus the `lxx` parameter / continuity
//! answers. `LocateParameter` / `LocalToGlobal` / `GetScaleFactor` stay pure
//! virtual on the trait — OCCT has no in-tree subclass of this class.

use std::sync::Arc;

use occt_core::gp::{GpPnt, GpTrsf, GpVec};

use crate::curve::{Curve, ShapeExtendComplexCurve};

/// `ShapeExtend_ComplexCurve` holder (`hxx:29-99`).
///
/// Stores the segment list `NbCurves` / `Curve(i)` and `myClosed`. Parameter
/// location / scale factor are pure virtual in OCCT; this holder panics on
/// those hooks until a concrete subclass supplies them.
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

    /// `CheckConnectivity(Preci)` (`cxx:105-124`).
    ///
    /// Walks adjacent segment endpoints; on the first adjacency also sets
    /// `myClosed` from `Value(First)` vs `Value(Last)`. Debug-only warning
    /// (`cxx:119-122`) is omitted.
    pub fn check_connectivity(&mut self, preci: f64) -> bool {
        let nb_c = self.nb_curves();
        let mut ok = true;
        // `for (int i = 1; i < NbC; i++)` (`cxx:109`).
        let mut i = 1;
        while i < nb_c {
            if i == 1 {
                // `myClosed = Value(FirstParameter()).IsEqual(Value(LastParameter()), Preci)`.
                let p_first = self.value(self.first_parameter());
                let p_last = self.value(self.last_parameter());
                self.closed = p_first.is_equal_with_tolerance(&p_last, preci);
            }
            let c_i = self.curve(i);
            let c_next = self.curve(i + 1);
            // `ok &= Curve(i)->Value(Last).IsEqual(Curve(i+1)->Value(First), Preci)`.
            ok = ok
                && c_i
                    .value(c_i.last_parameter())
                    .is_equal_with_tolerance(&c_next.value(c_next.first_parameter()), preci);
            i += 1;
        }
        ok
    }

    /// `TransformDN(V, ind, N)` (`cxx:128-135`).
    fn transform_dn(v: &mut GpVec, fact: f64, n: i32) {
        let mut i = 1;
        while i <= n {
            *v = v.multiplied_scalar(fact);
            i += 1;
        }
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

    /// Pure virtual in OCCT (`hxx:41`); no in-tree subclass supplies a body.
    fn locate_parameter(&self, _u: f64) -> (i32, f64) {
        // UNPORTED: `ShapeExtend_ComplexCurve::LocateParameter` is pure virtual
        // (`ShapeExtend_ComplexCurve.hxx:41`); OCCT has no concrete subclass.
        panic!("ShapeExtend_ComplexCurve::LocateParameter is pure virtual");
    }

    /// Pure virtual in OCCT (`hxx:45`).
    fn local_to_global(&self, _index: i32, _u_local: f64) -> f64 {
        // UNPORTED: `ShapeExtend_ComplexCurve::LocalToGlobal` is pure virtual
        // (`ShapeExtend_ComplexCurve.hxx:45`); OCCT has no concrete subclass.
        panic!("ShapeExtend_ComplexCurve::LocalToGlobal is pure virtual");
    }

    /// Pure virtual in OCCT (`hxx:84`).
    fn get_scale_factor(&self, _ind: i32) -> f64 {
        // UNPORTED: `ShapeExtend_ComplexCurve::GetScaleFactor` is pure virtual
        // (`ShapeExtend_ComplexCurve.hxx:84`); OCCT has no concrete subclass.
        panic!("ShapeExtend_ComplexCurve::GetScaleFactor is pure virtual");
    }
}

impl Curve for GeomShapeExtendComplexCurve {
    fn as_shape_extend_complex_curve(&self) -> Option<&dyn ShapeExtendComplexCurve> {
        Some(self)
    }

    /// `EvalD0` (`cxx:46-51`).
    fn d0(&self, u: f64) -> GpPnt {
        let (an_ind, u_out) = self.locate_parameter(u);
        self.curve(an_ind).d0(u_out)
    }

    /// `EvalD1` (`cxx:55-62`).
    fn d1(&self, u: f64) -> (GpPnt, GpVec) {
        let (an_ind, u_out) = self.locate_parameter(u);
        let (p, mut d1) = self.curve(an_ind).d1(u_out);
        Self::transform_dn(&mut d1, self.get_scale_factor(an_ind), 1);
        (p, d1)
    }

    /// `EvalD2` (`cxx:66-74`).
    fn d2(&self, u: f64) -> (GpPnt, GpVec, GpVec) {
        let (an_ind, u_out) = self.locate_parameter(u);
        let (p, mut d1, mut d2) = self.curve(an_ind).d2(u_out);
        let fact = self.get_scale_factor(an_ind);
        Self::transform_dn(&mut d1, fact, 1);
        Self::transform_dn(&mut d2, fact, 2);
        (p, d1, d2)
    }

    /// `EvalD3` (`cxx:78-87`).
    fn d3(&self, u: f64) -> (GpPnt, GpVec, GpVec, GpVec) {
        let (an_ind, u_out) = self.locate_parameter(u);
        let (p, mut d1, mut d2, mut d3) = self.curve(an_ind).d3(u_out);
        let fact = self.get_scale_factor(an_ind);
        Self::transform_dn(&mut d1, fact, 1);
        Self::transform_dn(&mut d2, fact, 2);
        Self::transform_dn(&mut d3, fact, 3);
        (p, d1, d2, d3)
    }

    /// `EvalDN` (`cxx:91-101`).
    fn eval_dn(&self, u: f64, n: i32) -> GpVec {
        let (an_ind, u_out) = self.locate_parameter(u);
        let mut result = self.curve(an_ind).eval_dn(u_out, n);
        // `if (N) { TransformDN(aResult, anInd, N); }` (`cxx:96-99`).
        if n != 0 {
            Self::transform_dn(&mut result, self.get_scale_factor(an_ind), n);
        }
        result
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

    /// `IsCN` (`lxx:61-64`): `N <= 0`.
    fn is_cn(&self, n: i32) -> Result<bool, String> {
        Ok(n <= 0)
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
        // UNPORTED: `Geom_Curve::Reverse` is pure virtual on
        // `ShapeExtend_ComplexCurve` (no body in `.cxx` / `.lxx`).
        panic!("ShapeExtend_ComplexCurve::Reverse is subclass-defined");
    }

    fn clone_dyn(&self) -> Box<dyn Curve> {
        Box::new(self.clone())
    }
}
