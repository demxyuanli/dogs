use occt_core::bspl::knots;
use occt_core::gp::{GpPnt, GpPnt2d};

use crate::curve::Curve2d;

/// 2D B-spline curve (non-rational), stored as separate x/y pole arrays.
#[derive(Clone)]
pub struct Geom2dBSplineCurve {
    pub xs: Vec<f64>,
    pub ys: Vec<f64>,
    pub weights: Option<Vec<f64>>,
    /// The flat (multiplicity-expanded) knot sequence: `Geom2d_BSplineCurve`'s
    /// `myFlatKnots`. Never written directly outside this module - every writer
    /// also rebuilds [`Self::uknots`] / [`Self::umults`] through
    /// [`Self::update_flat_knots`] or [`Self::refresh_knot_cache`], because the
    /// evaluations (`BSplCLib::D0/D1/D2`) consume the *distinct* arrays, which
    /// OCCT keeps in `myKnots` / `myMults` instead of recompressing per call.
    pub(super) knots: Vec<f64>,
    /// `Geom2d_BSplineCurve::myKnots`: the distinct knots of the current
    /// segment (`Geom2d_BSplineCurve.cxx:1280-1324` `updateKnots`).
    uknots: Vec<f64>,
    /// `Geom2d_BSplineCurve::myMults`.
    umults: Vec<i32>,
    pub degree: usize,
    /// `Geom2d_BSplineCurve::IsPeriodic()`: with `true` the flat knot vector is
    /// the periodic `BSplCLib::KnotSequence` (extended by one period each side).
    pub periodic: bool,
}

impl Geom2dBSplineCurve {
    /// Build a 2D B-spline. xs/ys lengths must match and knot count must be
    /// poles + degree + 1.
    pub fn new(xs: Vec<f64>, ys: Vec<f64>, knots: Vec<f64>, degree: usize) -> Result<Self, &'static str> {
        if xs.len() != ys.len() {
            return Err("Geom2dBSplineCurve: xs/ys length mismatch");
        }
        knots::check_degree(xs.len(), degree, knots.len())?;
        Ok(Self::assemble(xs, ys, None, knots, degree, false))
    }

    /// Build a rational 2D B-spline (`Geom2d_BSplineCurve(Poles, Weights, Knots,
    /// Mults, Degree)`); `weights` length must equal the pole count.
    pub fn rational(
        xs: Vec<f64>,
        ys: Vec<f64>,
        weights: Vec<f64>,
        knots: Vec<f64>,
        degree: usize,
    ) -> Result<Self, &'static str> {
        if xs.len() != ys.len() {
            return Err("Geom2dBSplineCurve: xs/ys length mismatch");
        }
        if weights.len() != xs.len() {
            return Err("Geom2dBSplineCurve: weights/poles length mismatch");
        }
        knots::check_degree(xs.len(), degree, knots.len())?;
        Ok(Self::assemble(xs, ys, Some(weights), knots, degree, false))
    }

    /// Internal constructor mirroring OCCT's
    /// `Geom2d_BSplineCurve(Poles, Weights, Knots, Mults, Degree, IsPeriodic)`
    /// constructor after `updateKnots()`: the caller passes the already-expanded
    /// flat knot sequence (the period extension included when `periodic`), so
    /// the `n_poles + degree + 1` count check only applies to the non-periodic
    /// representation.
    pub fn from_flat(
        xs: Vec<f64>,
        ys: Vec<f64>,
        weights: Option<Vec<f64>>,
        knots: Vec<f64>,
        degree: usize,
        periodic: bool,
    ) -> Result<Self, &'static str> {
        if xs.len() != ys.len() {
            return Err("Geom2dBSplineCurve: xs/ys length mismatch");
        }
        if let Some(w) = &weights {
            if w.len() != xs.len() {
                return Err("Geom2dBSplineCurve: weights/poles length mismatch");
            }
        }
        if !periodic {
            knots::check_degree(xs.len(), degree, knots.len())?;
        }
        Ok(Self::assemble(xs, ys, weights, knots, degree, periodic))
    }

    /// Common constructor tail: store the fields and build the
    /// `myKnots` / `myMults` cache that OCCT's `updateKnots()` maintains.
    fn assemble(
        xs: Vec<f64>,
        ys: Vec<f64>,
        weights: Option<Vec<f64>>,
        knots: Vec<f64>,
        degree: usize,
        periodic: bool,
    ) -> Self {
        let mut c = Self {
            xs,
            ys,
            weights,
            knots,
            uknots: Vec::new(),
            umults: Vec::new(),
            degree,
            periodic,
        };
        c.refresh_knot_cache();
        c
    }

    /// Recompute `myKnots` / `myMults` from the flat knot sequence
    /// (`Geom2d_BSplineCurve.cxx:1280-1324` `updateKnots`). The periodic
    /// representation stores one period extension at each end, which
    /// `myKnots` excludes (`Geom2d_BSplineCurve::Knots()` never reports them).
    pub(super) fn refresh_knot_cache(&mut self) {
        let (uknots, umults) = knots::unique_knots_mults(&self.knots);
        if !self.periodic || uknots.is_empty() || self.knots.len() <= 2 * self.degree {
            self.uknots = uknots;
            self.umults = umults;
            return;
        }
        let (first, last) = (self.first_parameter(), self.last_parameter());
        let mut out_knots = Vec::with_capacity(uknots.len());
        let mut out_mults = Vec::with_capacity(umults.len());
        for (k, m) in uknots.iter().zip(umults.iter()) {
            if *k < first || *k > last {
                continue;
            }
            out_knots.push(*k);
            out_mults.push(*m);
        }
        if out_knots.is_empty() {
            self.uknots = uknots;
            self.umults = umults;
        } else {
            self.uknots = out_knots;
            self.umults = out_mults;
        }
    }

    /// The distinct knots (`myKnots`) - the evaluation path's knot array.
    pub(super) fn distinct_knots(&self) -> &[f64] {
        &self.uknots
    }

    /// The multiplicities (`myMults`).
    pub(super) fn distinct_mults(&self) -> &[i32] {
        &self.umults
    }

    /// `Geom2d_BSplineCurve::IsRational()`.
    pub fn is_rational(&self) -> bool {
        self.weights.is_some()
    }

    /// `Geom2d_BSplineCurve::Knots()` / `Multiplicities()`: stored distinct knots
    /// and multiplicities (see `GeomBSplineCurve::distinct_knots_and_mults` in
    /// `occt-geom` for why the periodic period-extension knots are excluded).
    /// They are kept in `myKnots` / `myMults` and only rebuilt when the knot
    /// sequence changes, exactly like `updateKnots()`.
    pub fn distinct_knots_and_mults(&self) -> (Vec<f64>, Vec<i32>) {
        (self.uknots.clone(), self.umults.clone())
    }

    /// `Geom2d_BSplineCurve::SetKnots(K)` (`Geom2d_BSplineCurve.cxx:...`):
    /// `CheckCurveData(myPoles, K, myMults, myDeg, myPeriodic)` followed by
    /// `updateKnots()`. `distinct_knots` holds the distinct knots, exactly like
    /// the 3D `GeomBSplineCurve::set_knots`.
    pub fn set_knots(&mut self, distinct_knots: &[f64]) -> Result<(), &'static str> {
        let (_, umults) = self.distinct_knots_and_mults();
        if umults.len() != distinct_knots.len() {
            return Err("Geom2dBSplineCurve::set_knots: knot count mismatch");
        }
        if knots::nb_poles(self.degree as i32, self.periodic, &umults) as usize != self.xs.len() {
            return Err("Geom2dBSplineCurve::set_knots: pole/degree mismatch");
        }
        self.knots = if self.periodic {
            knots::knot_sequence_periodic(distinct_knots, &umults, self.degree as i32)
        } else {
            occt_core::bspl::banded_interp::knot_sequence(
                distinct_knots,
                &umults,
                self.degree as i32,
            )
        };
        self.refresh_knot_cache();
        Ok(())
    }

    /// `Geom2d_BSplineCurve::FirstUKnotIndex()` / `LastUKnotIndex()`
    /// (`Geom2d_BSplineCurve_1.cxx:335-347`, `:405-417`): `1` / `NbKnots()` on
    /// a periodic curve, otherwise the `BSplCLib` indices of the multiplicities.
    pub(super) fn u_knot_index_range(&self, umults: &[i32]) -> (i32, i32) {
        if self.periodic {
            (1, umults.len() as i32)
        } else {
            (
                occt_core::bspl::locate::first_u_knot_index(self.degree as i32, umults).max(1),
                occt_core::bspl::locate::last_u_knot_index(self.degree as i32, umults).max(1),
            )
        }
    }

    /// `Geom2d_BSplineCurve::updateKnots()` (`Geom2d_BSplineCurve.cxx:1280-1324`):
    /// rebuild the flat knot vector from the distinct knots and their
    /// multiplicities (`BSplCLib::KnotSequence`; the periodic representation
    /// uses the period-extended sequence).
    ///
    /// OCCT's `KnotSet == GeomAbs_Uniform && !Periodic` shortcut assigns the
    /// distinct array directly; that array is what the non-periodic expansion
    /// reproduces for an all-multiplicity-one curve, so the port expands in
    /// both cases (same equivalence as `GeomBSplineCurve::update_flat_knots`).
    pub(super) fn update_flat_knots(&mut self, uknots: &[f64], umults: &[i32]) {
        self.knots = if self.periodic {
            knots::knot_sequence_periodic(uknots, umults, self.degree as i32)
        } else {
            occt_core::bspl::banded_interp::knot_sequence(uknots, umults, self.degree as i32)
        };
        self.refresh_knot_cache();
    }

    /// The flat (multiplicity-expanded) knot sequence, `Geom2d_BSplineCurve`'s
    /// `myFlatKnots` / `KnotSequence()` output. Read-only: writes go through
    /// [`Self::update_flat_knots`] so the distinct-knot cache cannot go stale.
    pub fn flat_knots(&self) -> &[f64] {
        &self.knots
    }

    pub fn nb_poles(&self) -> usize { self.xs.len() }
    pub fn degree(&self) -> usize { self.degree }
    pub fn first_parameter(&self) -> f64 { self.knots[self.degree] }
    pub fn last_parameter(&self) -> f64 { self.knots[self.knots.len() - 1 - self.degree] }

    /// `Geom2d_BSplineCurve::IsClosed()` (`Geom2d_BSplineCurve_1.cxx:147-150`):
    /// `StartPoint().SquareDistance(EndPoint()) <= Precision::Computational()`.
    pub fn is_closed(&self) -> bool {
        let a = self.d0(self.first_parameter());
        let b = self.d0(self.last_parameter());
        a.square_distance(&b) <= occt_core::precision::COMPUTATIONAL
    }

    /// `Geom2d_BSplineCurve::KnotDistribution()` (`Geom2d_BSplineCurve_1.cxx:364-367`),
    /// via `BSplCLib::KnotAnalysis` on distinct knots / mults
    /// (`Geom2d_BSplineCurve.cxx` updateKnots path).
    pub fn knot_distribution(&self) -> occt_core::kernel::geomabs::BSplKnotDistribution {
        let (distinct, mults) = self.distinct_knots_and_mults();
        occt_core::bspl::knot_analysis::knot_analysis(
            self.degree as i32,
            self.periodic,
            &distinct,
            &mults,
        )
        .0
    }

    /// `Geom2d_BSplineCurve::Pole(Index)` 1-based
    /// (`Geom2d_BSplineCurve_1.cxx:406-418`).
    pub fn pole(&self, index: usize) -> Option<GpPnt2d> {
        if index == 0 || index > self.xs.len() {
            return None;
        }
        Some(GpPnt2d::new(self.xs[index - 1], self.ys[index - 1]))
    }

    /// `Geom2d_BSplineCurve::SetPole(Index, P)` (`Geom2d_BSplineCurve.cxx:1134-1142`):
    /// an out-of-range index raises `Standard_OutOfRange` in OCCT, which the
    /// port reports as a `panic!`.
    pub fn set_pole(&mut self, index: usize, p: &GpPnt2d) {
        if index == 0 || index > self.xs.len() {
            panic!("Geom2d_BSplineCurve::SetPole: Standard_OutOfRange");
        }
        self.xs[index - 1] = p.x();
        self.ys[index - 1] = p.y();
    }

    /// `Geom2d_BSplineCurve::Knot(Index)` (`Geom2d_BSplineCurve_1.cxx:356-360`),
    /// 1-based index into the *distinct* knot array (`myKnots`, as opposed to
    /// the flat `myFlatKnots` of `KnotSequence`).
    pub fn knot(&self, index: usize) -> f64 {
        let (uknots, _) = self.distinct_knots_and_mults();
        uknots[index - 1]
    }

    /// `Geom2d_BSplineCurve::FirstUKnotIndex()` (`Geom2d_BSplineCurve_1.cxx:335-347`).
    pub fn first_u_knot_index(&self) -> i32 {
        let (_, umults) = self.distinct_knots_and_mults();
        self.u_knot_index_range(&umults).0
    }

    /// `Geom2d_BSplineCurve::LastUKnotIndex()` (`Geom2d_BSplineCurve_1.cxx:405-417`).
    pub fn last_u_knot_index(&self) -> i32 {
        let (_, umults) = self.distinct_knots_and_mults();
        self.u_knot_index_range(&umults).1
    }

    /// `Geom2d_BSplineCurve::NbKnots()` (`Geom2d_BSplineCurve_1.cxx:598-601`).
    pub fn nb_knots(&self) -> usize {
        self.distinct_knots_and_mults().0.len()
    }

    /// `Geom2d_BSplineCurve::Weight(Index)` 1-based (`Geom2d_BSplineCurve.cxx:194-206`).
    pub fn weight(&self, index: usize) -> f64 {
        self.weights
            .as_ref()
            .map(|w| w[index - 1])
            .unwrap_or(1.0)
    }

    /// `Geom2d_BSplineCurve::SetWeight(Index, Weight)` 1-based
    /// (`Geom2d_BSplineCurve.cxx:534-...`).
    pub fn set_weight(&mut self, index: usize, weight: f64) {
        if index == 0 || index > self.xs.len() {
            return;
        }
        if self.weights.is_none() {
            self.weights = Some(vec![1.0; self.xs.len()]);
        }
        if let Some(w) = self.weights.as_mut() {
            w[index - 1] = weight;
        }
    }

    /// `Geom2d_BSplineCurve::Resolution(ToleranceUV, UTolerance)`
    /// (`Geom2d_BSplineCurve_1.cxx:764-806`): parametric tolerance for a
    /// given UV tolerance. Poles are lifted to `z = 0` so the shared
    /// `BSplCLib::Resolution` (dim-3) matches the 2D L1 bound.
    pub fn resolution(&self, tolerance_uv: f64) -> f64 {
        let poles = self.poles_3d();
        if self.periodic {
            // `PrepareUnperiodize` pole wrap (`cxx:768-791`).
            let (_, umults) = self.distinct_knots_and_mults();
            let (_nk, np) = occt_core::bspl::unperiodize::prepare_unperiodize(
                self.degree as i32,
                &umults,
            );
            let n_old = poles.len();
            if n_old == 0 || np == 0 {
                return tolerance_uv / occt_core::precision::REAL_SMALL;
            }
            let new_poles: Vec<GpPnt> = (0..np).map(|i| poles[i % n_old]).collect();
            let new_weights = self
                .weights
                .as_ref()
                .map(|w| (0..np).map(|i| w[i % n_old]).collect::<Vec<_>>());
            occt_core::bspl::bspline_curve_resolution(
                &new_poles,
                new_weights.as_deref(),
                &self.knots,
                self.degree as i32,
                tolerance_uv,
            )
        } else {
            occt_core::bspl::bspline_curve_resolution(
                &poles,
                self.weights.as_deref(),
                &self.knots,
                self.degree as i32,
                tolerance_uv,
            )
        }
    }

    /// `Geom2d_BSplineCurve::LocateU` without knot repetition
    /// (`Geom2d_BSplineCurve_1.cxx:710-760`, `WithKnotRepetition = false`).
    /// Returns `(I1, I2)` in 1-based distinct-knot indices.
    pub fn locate_u(&self, u: f64, parametric_tolerance: f64) -> (i32, i32) {
        let (uknots, _) = self.distinct_knots_and_mults();
        if uknots.is_empty() {
            return (0, 0);
        }
        let mut new_u = u;
        if self.periodic {
            let first = self.first_parameter();
            let last = self.last_parameter();
            new_u = occt_core::bspl::locate::in_period(new_u, first, last);
        }
        let u_first = uknots[0];
        let u_last = uknots[uknots.len() - 1];
        let tol = parametric_tolerance.abs();
        if (new_u - u_first).abs() <= tol {
            return (1, 1);
        }
        if (new_u - u_last).abs() <= tol {
            let n = uknots.len() as i32;
            return (n, n);
        }
        if new_u < u_first {
            return (0, 1);
        }
        if new_u > u_last {
            let n = uknots.len() as i32;
            return (n, n + 1);
        }
        let mut i1 = occt_core::bspl::locate::hunt_occt(&uknots, new_u);
        i1 = i1.max(1).min(uknots.len() as i32);
        while (i1 as usize) < uknots.len()
            && (uknots[i1 as usize] - new_u).abs() <= tol
        {
            i1 += 1;
        }
        if (uknots[(i1 - 1) as usize] - new_u).abs() <= tol {
            (i1, i1)
        } else {
            (i1, i1 + 1)
        }
    }

    /// `Geom2d_BSplineCurve::LocalD0` (`Geom2d_BSplineCurve_1.cxx:435-456`).
    pub fn local_d0(&self, u: f64, from_k1: i32, to_k2: i32) -> GpPnt2d {
        if from_k1 == to_k2 {
            return Curve2d::d0(self, u);
        }
        let (_, mults) = self.distinct_knots_and_mults();
        let (index, u) = occt_core::bspl::locate::locate_parameter_flat(
            self.degree as i32,
            &self.knots,
            u,
            self.periodic,
            from_k1,
            to_k2,
        );
        let index =
            occt_core::bspl::locate::flat_index(self.degree as i32, index, &mults, self.periodic);
        let poles: Vec<GpPnt2d> = self
            .xs
            .iter()
            .zip(self.ys.iter())
            .map(|(&x, &y)| GpPnt2d::new(x, y))
            .collect();
        occt_core::bspl::curve_eval::curve_d0_2d(
            u,
            index,
            self.degree as i32,
            self.periodic,
            &poles,
            self.weights.as_deref(),
            &self.knots,
            None,
        )
    }

    /// Lift `(x, y)` poles to `z = 0` for `BSplCLib` evaluators.
    pub(super) fn poles_3d(&self) -> Vec<GpPnt> {
        self.xs
            .iter()
            .zip(self.ys.iter())
            .map(|(&x, &y)| GpPnt::new(x, y, 0.0))
            .collect()
    }

    /// `Geom2d_BSplineCurve::EvalD0` span resolution, mirroring
    /// `GeomBSplineCurve::eval_span` in `occt-geom`
    /// (`Geom_BSplineCurve_1.cxx:174-194` -> `BSplCLib::D0`). Returns the
    /// parameter mapped into the period, the span index, and `myKnots` /
    /// `myMults` borrowed from the curve - `BSplCLib::D0` reads them, it does
    /// not rebuild them.
    pub(super) fn eval_span(&self, u: f64) -> (f64, i32, &[f64], &[i32]) {
        let (uknots, umults) = (self.distinct_knots(), self.distinct_mults());
        let (mut span, new_u) = occt_core::bspl::locate::locate_parameter(
            self.degree as i32,
            uknots,
            Some(umults),
            u,
            self.periodic,
            0,
        );
        if span >= 1 {
            if let Some(&k) = uknots.get(span as usize - 1) {
                if new_u < k {
                    span -= 1;
                }
            }
        }
        (new_u, span, uknots, umults)
    }
}
