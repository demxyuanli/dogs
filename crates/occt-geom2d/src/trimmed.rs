//! Trimmed 2D curve. Source: `Geom2d_TrimmedCurve.cxx`.
use std::sync::Arc;
use occt_core::gp::{GpPnt2d, GpVec2d, GpTrsf2d};
use occt_core::precision::{PCONFUSION, Precision};
use crate::curve::Curve2d;
use crate::Geom2dBSplineCurve;

/// `ElCLib::AdjustPeriodic` (`ElCLib.cxx:115`).
fn adjust_periodic(u_first: f64, u_last: f64, preci: f64, u1: &mut f64, u2: &mut f64) {
    if Precision::is_infinite(u_first) || Precision::is_infinite(u_last) {
        *u1 = u_first;
        *u2 = u_last;
        return;
    }
    let period = u_last - u_first;
    if period < f64::EPSILON {
        *u1 = u_first;
        *u2 = u_last;
        return;
    }
    *u1 -= ((*u1 - u_first) / period).floor() * period;
    if u_last - *u1 < preci {
        *u1 -= period;
    }
    *u2 -= ((*u2 - *u1) / period).floor() * period;
    if *u2 - *u1 < preci {
        *u2 += period;
    }
}

#[derive(Clone)]
pub struct Geom2dTrimmedCurve {
    basis: Arc<dyn Curve2d>,
    u_trim1: f64,
    u_trim2: f64,
}

impl Geom2dTrimmedCurve {
    pub fn new(curve: Arc<dyn Curve2d>, u1: f64, u2: f64) -> Self {
        Self::new_sense(curve, u1, u2, true, true)
    }

    /// `Geom2d_TrimmedCurve(C, U1, U2, Sense, theAdjustPeriodic)`.
    pub fn new_sense(
        curve: Arc<dyn Curve2d>,
        u1: f64,
        u2: f64,
        sense: bool,
        adjust_periodic: bool,
    ) -> Self {
        let basis = if let Some(b) = curve.trimmed_basis() {
            Arc::from(b.clone_dyn())
        } else {
            curve
        };
        let mut s = Self {
            basis,
            u_trim1: u1,
            u_trim2: u2,
        };
        s.set_trim(u1, u2, sense, adjust_periodic);
        s
    }

    pub fn basis_curve(&self) -> &Arc<dyn Curve2d> {
        &self.basis
    }

    /// `Geom2d_TrimmedCurve::SetTrim(U1, U2)` (`Geom2d_TrimmedCurve.hxx:...`,
    /// the two-argument overload of `SetTrim(U1, U2, Sense, theAdjustPeriodic)`
    /// with `Sense = theAdjustPeriodic = true`).
    pub fn set_trim_range(&mut self, u1: f64, u2: f64) {
        self.set_trim(u1, u2, true, true);
    }

    /// Replaces the basis curve. OCCT keeps the basis behind a shared handle,
    /// so `Bisector_BisecAna::SetTrim(uf, ul)` retrims a curve that every other
    /// holder of the same handle sees (`MAT2d_Tool2d.cxx:1247`); the port hands
    /// the rebuilt basis back through this setter instead.
    pub fn set_basis_curve(&mut self, curve: Arc<dyn Curve2d>) {
        self.basis = curve;
    }

    /// `Geom2d_TrimmedCurve::SetTrim` (`cxx:98-154`).
    fn set_trim(&mut self, u1: f64, u2: f64, sense: bool, adjust_periodic_flag: bool) {
        thread_local! {
            static DEPTH: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
        }
        struct Guard;
        impl Drop for Guard {
            fn drop(&mut self) {
                DEPTH.with(|d| d.set(d.get() - 1));
            }
        }
        DEPTH.with(|d| d.set(d.get() + 1));
        let _guard = Guard;
        if DEPTH.with(|d| d.get()) > 12 {
            panic!("set_trim recursion u1={u1} u2={u2} sense={sense} adj={adjust_periodic_flag}");
        }
        if u1 == u2 {
            return;
        }
        let udeb = self.basis.first_parameter();
        let ufin = self.basis.last_parameter();
        let same_sense;
        if self.basis.is_periodic() {
            same_sense = sense;
            self.u_trim1 = u1;
            self.u_trim2 = u2;
            if adjust_periodic_flag {
                let preci = ((self.u_trim2 - self.u_trim1).abs() / 2.0).min(PCONFUSION);
                adjust_periodic(udeb, ufin, preci, &mut self.u_trim1, &mut self.u_trim2);
            }
        } else if u1 < u2 {
            same_sense = sense;
            self.u_trim1 = u1;
            self.u_trim2 = u2;
        } else {
            same_sense = !sense;
            self.u_trim1 = u2;
            self.u_trim2 = u1;
        }
        if !same_sense {
            self.reverse();
        }
    }
}

impl Curve2d for Geom2dTrimmedCurve {
    fn d0(&self, u: f64) -> GpPnt2d {
        self.basis.d0(u)
    }
    fn d1(&self, u: f64) -> (GpPnt2d, GpVec2d) {
        self.basis.d1(u)
    }
    fn d2(&self, u: f64) -> (GpPnt2d, GpVec2d, GpVec2d) {
        self.basis.d2(u)
    }
    /// `Geom2d_TrimmedCurve::EvalD3` (`Geom2d_TrimmedCurve.cxx:273-276`): direct
    /// delegation to the basis, like `d0`/`d1`/`d2` above.
    fn d3(&self, u: f64) -> (GpPnt2d, GpVec2d, GpVec2d, GpVec2d) {
        self.basis.d3(u)
    }
    /// `Geom2d_TrimmedCurve::EvalDN` (`Geom2d_TrimmedCurve.cxx:280-283`).
    fn eval_dn(&self, u: f64, n: i32) -> GpVec2d {
        self.basis.eval_dn(u, n)
    }
    fn first_parameter(&self) -> f64 {
        self.u_trim1
    }
    fn last_parameter(&self) -> f64 {
        self.u_trim2
    }
    /// `Geom2d_TrimmedCurve::ReversedParameter` (`Geom2d_TrimmedCurve.cxx:92-95`):
    /// the basis answers, so a trim with an infinite limit does not turn the
    /// result into `NaN` the way `FirstParameter() + LastParameter() - U` would.
    fn reversed_parameter(&self, u: f64) -> f64 {
        self.basis.reversed_parameter(u)
    }
    fn is_periodic(&self) -> bool {
        if self.basis.is_periodic() {
            let period = self.basis.period();
            let length = self.u_trim2 - self.u_trim1;
            if length > PCONFUSION && period > 0.0 {
                let rem = length - period * (length / period).round();
                if rem.abs() <= PCONFUSION {
                    return true;
                }
            }
        }
        false
    }
    fn period(&self) -> f64 {
        self.basis.period()
    }
    /// `Geom2d_TrimmedCurve::IsClosed` (`Geom2d_TrimmedCurve.cxx:194-207`): a
    /// periodic basis closes when the trim spans a whole period, otherwise the
    /// first and last values must coincide within `Precision::Computational()`.
    fn is_closed(&self) -> bool {
        if self.basis.is_periodic() {
            let period = self.basis.period();
            let length = self.last_parameter() - self.first_parameter();
            if length > PCONFUSION
                && period > 0.0
                && (length - period * (length / period).round()).abs() <= PCONFUSION
            {
                return true;
            }
        }
        let d = self.value(self.first_parameter()).square_distance(&self.value(self.last_parameter()));
        d <= occt_core::precision::COMPUTATIONAL
    }
    fn continuity(&self) -> u8 {
        self.basis.continuity()
    }
    fn transform(&mut self, t: &GpTrsf2d) {
        let mut b = self.basis.clone_dyn();
        b.transform(t);
        self.basis = Arc::from(b);
    }
    /// `Geom2d_TrimmedCurve::Reverse` (`Geom2d_TrimmedCurve.cxx:81-87`): the trim
    /// limits are mapped through the basis `ReversedParameter` before the basis is
    /// reversed, then `SetTrim(U1, U2, true, false)` is re-run.
    fn reverse(&mut self) {
        let u1 = self.basis.reversed_parameter(self.u_trim2);
        let u2 = self.basis.reversed_parameter(self.u_trim1);
        let mut b = self.basis.clone_dyn();
        b.reverse();
        self.basis = Arc::from(b);
        self.set_trim(u1, u2, true, false);
    }
    fn clone_dyn(&self) -> Box<dyn Curve2d> {
        Box::new(self.clone())
    }
    /// `Geom2d_TrimmedCurve::TransformedParameter` (`Geom2d_TrimmedCurve.cxx:297-300`).
    fn transformed_parameter(&self, u: f64, t: &GpTrsf2d) -> f64 {
        self.basis.transformed_parameter(u, t)
    }
    fn is_line(&self) -> bool {
        self.basis.is_line()
    }
    fn gp_lin2d(&self) -> Option<occt_core::gp::GpLin2d> {
        self.basis.gp_lin2d()
    }
    fn gp_circ2d(&self) -> Option<occt_core::gp::GpCirc2d> {
        self.basis.gp_circ2d()
    }
    /// `Geom2dAdaptor_Curve::load` (`cxx:96-120`) unwraps a
    /// `Geom2d_TrimmedCurve` and keeps the **basis**, so the adaptor's
    /// `GetType()` / `Ellipse()` / `Parabola()` / `Hyperbola()` queries resolve
    /// to the basis.
    fn gp_elips2d(&self) -> Option<occt_core::gp::GpElips2d> {
        self.basis.gp_elips2d()
    }
    fn gp_parab2d(&self) -> Option<occt_core::gp::GpParab2d> {
        self.basis.gp_parab2d()
    }
    fn gp_hypr2d(&self) -> Option<occt_core::gp::GpHypr2d> {
        self.basis.gp_hypr2d()
    }
    /// `Geom2dAdaptor_Curve::load` unwraps a `Geom2d_TrimmedCurve` to its basis
    /// before the `DynamicType` chain (`cxx:283-287`), so the pole classes
    /// resolve to the basis as well: `GeomAbs_BezierCurve` (`cxx:315-320`) and
    /// `GeomAbs_BSplineCurve` (`cxx:322-330`).
    fn is_bezier2d(&self) -> bool {
        self.basis.is_bezier2d()
    }
    fn is_bspline2d(&self) -> bool {
        self.basis.is_bspline2d()
    }
    fn poles2d(&self) -> Option<Vec<GpPnt2d>> {
        self.basis.poles2d()
    }
    fn bezier_nb_poles(&self) -> Option<usize> {
        self.basis.bezier_nb_poles()
    }
    fn bezier_weights2d(&self) -> Option<&[f64]> {
        self.basis.bezier_weights2d()
    }
    fn bspline_degree(&self) -> Option<usize> {
        self.basis.bspline_degree()
    }
    fn bspline_distinct_knots_mults(&self) -> Option<(Vec<f64>, Vec<i32>)> {
        self.basis.bspline_distinct_knots_mults()
    }
    fn bspline_weights2d(&self) -> Option<&[f64]> {
        self.basis.bspline_weights2d()
    }
    fn bspline_poles2d(&self) -> Option<(&[f64], &[f64])> {
        self.basis.bspline_poles2d()
    }
    fn bspline_knots2d(&self) -> Option<&[f64]> {
        self.basis.bspline_knots2d()
    }
    fn bspline_nb_knots(&self) -> Option<usize> {
        self.basis.bspline_nb_knots()
    }
    fn is_rational(&self) -> bool {
        self.basis.is_rational()
    }
    fn trimmed_basis(&self) -> Option<&dyn Curve2d> {
        Some(self.basis.as_ref())
    }

    /// `occ::down_cast<Geom2d_TrimmedCurve>(C)`: this curve is one.
    fn trimmed_copy2d(&self) -> Option<Geom2dTrimmedCurve> {
        Some(self.clone())
    }

    /// `Geom2dAdaptor_Curve::Resolution`: a `Geom2d_TrimmedCurve` is unwrapped to
    /// its basis by `Load` (`Geom2dAdaptor_Curve.cxx:284-288`) and `Resolution`
    /// only switches on the type, never on the range - and this port's
    /// `Geom2dTrimmedCurve` keeps the basis parameter space (`first_parameter` is
    /// `UTrim1`), so the basis answer is the trimmed answer verbatim.
    fn resolution(&self, ruv: f64) -> f64 {
        self.basis.resolution(ruv)
    }

    /// `GeomBndLib_Curve2d` (`GeomBndLib_Curve2d.cxx:150-157`) unwraps a
    /// `Geom2d_TrimmedCurve` to `BasisCurve()` before down-casting, so a
    /// trimmed B-spline exposes the **basis** to
    /// `GeomBndLib_BSplineCurve2d::Box` (and thus to its `Segment` arm).
    fn bspline_copy2d(&self) -> Option<Geom2dBSplineCurve> {
        self.basis.bspline_copy2d()
    }
}
