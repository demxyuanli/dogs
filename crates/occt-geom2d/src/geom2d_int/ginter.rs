//! Port of `Geom2dInt_GInter` (`Geom2dInt_GInter_0.cxx:29-89`) =
//! `IntCurve_IntCurveCurveGen` instantiated on `Geom2dInt_Geom2dCurveTool`
//! (`IntCurve_IntCurveCurveGen.gxx` / `.lxx`).
//!
//! `typ1 == Line` row of `InternalPerform` (`gxx:249-339`) is fully ported
//! (Line/Line, Line/Circle and Line/Ellipse through the dedicated
//! `IntCurve_IntConicConic` overloads of `IntCurve_IntConicConic_1.cxx`, the
//! other conic pairs through the `IntCurve_IntConicConic.cxx` overloads, and
//! everything else through `IntConicCurveGen`), and so are the `Circle`
//! (`gxx:342-433`), `Ellipse` (`gxx:438-529`), `Parabola` (`gxx:532-624`) and
//! `Hyperbola` (`gxx:627-723`) rows, plus the conic-first arms of the `default:`
//! row (`gxx:724-...`).
//!
//! The two `default: typ2` arms of the `default: typ1` row (`gxx:799-812`)
//! call `intcurvcurv.Perform(C1, D1, C2, D2, TolConf, Tol)` - the
//! `IntCurve_IntPolyPolyGen` polygon-approximation intersector
//! (`Geom2dInt_TheIntPCurvePCurveOfGInter` + `Intf_InterferencePolygon2d`),
//! ported as `Geom2dIntIntPolyPolyGen` and wired into `perform_curve` below.
//! See specs/_a3n00_gap_analysis.md 9.305 / 9.628 / 9.629.

use std::f64::consts::PI;

use occt_core::intres2d::{
    IntRes2dDomain, IntRes2dIntersection, IntRes2dIntersectionPoint,
    IntRes2dIntersectionSegment,
};
use occt_core::precision::INFINITE;

use crate::curve::Curve2d;
use super::curve_tool::{self, GeomAbsCurveType2d};
use super::int_conic_conic::IntCurveIntConicConic;
use super::int_conic_curve::IntConicCurveGen;
use super::int_poly_poly_gen::Geom2dIntIntPolyPolyGen;

/// Diagnostic only (`DOGS_GINT_TIME`): the `ShapeFix_Wire` self-intersection
/// checks spend 23.57 s inside `Geom2dInt_GInter` on Ai-14R, so each call is
/// attributed to the `InternalPerform` row it takes (`gxx:249-812`) and to the
/// arm inside that row. OCCT runs the same rows for the same pcurves; a row that
/// dominates here is a row whose port is slower, not extra control flow.
pub mod gi_time {
    use super::GeomAbsCurveType2d;
    use std::sync::atomic::{AtomicU64, Ordering};

    /// `GeomAbsCurveType` order, 9 values.
    pub const TYPES: usize = 9;

    /// `internal_perform` arms (`gxx:249-812`).
    pub const ARM_CONIC_CONIC: usize = 0;
    pub const ARM_CONIC_CURVE: usize = 1;
    pub const ARM_POLY_POLY: usize = 2;
    pub const ARM_SELF_CONIC_SKIP: usize = 3;
    pub const ARM_SELF_POLY_POLY: usize = 4;
    pub const ARMS: usize = 5;

    pub static N_ARM: [AtomicU64; ARMS] = [
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
    ];
    pub static T_ARM: [AtomicU64; ARMS] = [
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
    ];

    pub static N_SELF: [AtomicU64; TYPES] = [
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
        AtomicU64::new(0),
    ];
    /// Totals across `Perform(C1, D1, C2, D2, ...)` and `Perform(C, D, ...)`.
    pub static N_PAIR_ALL: AtomicU64 = AtomicU64::new(0);
    pub static T_PAIR_ALL: AtomicU64 = AtomicU64::new(0);
    pub static N_SELF_ALL: AtomicU64 = AtomicU64::new(0);
    pub static T_SELF_ALL: AtomicU64 = AtomicU64::new(0);
    pub static N_PAIR: [AtomicU64; TYPES * TYPES] = [const { AtomicU64::new(0) }; TYPES * TYPES];

    pub fn on() -> bool {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| std::env::var_os("DOGS_GINT_TIME").is_some())
    }

    pub fn idx(t: GeomAbsCurveType2d) -> usize {
        match t {
            GeomAbsCurveType2d::Line => 0,
            GeomAbsCurveType2d::Circle => 1,
            GeomAbsCurveType2d::Ellipse => 2,
            GeomAbsCurveType2d::Hyperbola => 3,
            GeomAbsCurveType2d::Parabola => 4,
            GeomAbsCurveType2d::BezierCurve => 5,
            GeomAbsCurveType2d::BSplineCurve => 6,
            GeomAbsCurveType2d::OffsetCurve => 7,
            GeomAbsCurveType2d::OtherCurve => 8,
        }
    }

    const NAMES: [&str; TYPES] = [
        "line", "circle", "ellipse", "hyperbola", "parabola", "bezier", "bspline", "offset",
        "other",
    ];

    pub fn arm(arm: usize, t: std::time::Instant) {
        N_ARM[arm].fetch_add(1, Ordering::Relaxed);
        T_ARM[arm].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
    }

    pub fn dump() {
        if !on() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        let n = |c: &AtomicU64| c.load(Ordering::Relaxed);
        eprintln!(
            "DOGS_GINT pairs={} {:.2}s self={} {:.2}s",
            n(&N_PAIR_ALL),
            s(&T_PAIR_ALL),
            n(&N_SELF_ALL),
            s(&T_SELF_ALL)
        );
        eprintln!(
            "DOGS_GINT cc={} {:.2}s conc={} {:.2}s poly={} {:.2}s selfskip={} {:.2}s selfpoly={} {:.2}s",
            n(&N_ARM[ARM_CONIC_CONIC]),
            s(&T_ARM[ARM_CONIC_CONIC]),
            n(&N_ARM[ARM_CONIC_CURVE]),
            s(&T_ARM[ARM_CONIC_CURVE]),
            n(&N_ARM[ARM_POLY_POLY]),
            s(&T_ARM[ARM_POLY_POLY]),
            n(&N_ARM[ARM_SELF_CONIC_SKIP]),
            s(&T_ARM[ARM_SELF_CONIC_SKIP]),
            n(&N_ARM[ARM_SELF_POLY_POLY]),
            s(&T_ARM[ARM_SELF_POLY_POLY])
        );
        for i in 0..TYPES {
            if n(&N_SELF[i]) != 0 {
                eprintln!("DOGS_GINT self type={} n={}", NAMES[i], n(&N_SELF[i]));
            }
        }
        let mut pairs: Vec<(usize, usize, u64)> = Vec::new();
        for t1 in 0..TYPES {
            for t2 in 0..TYPES {
                let c = n(&N_PAIR[t1 * TYPES + t2]);
                if c != 0 {
                    pairs.push((t1, t2, c));
                }
            }
        }
        pairs.sort_by_key(|p| std::cmp::Reverse(p.2));
        for (t1, t2, c) in pairs {
            eprintln!("DOGS_GINT pair {} x {} n={c}", NAMES[t1], NAMES[t2]);
        }
    }
}

/// Print the `Geom2dInt_GInter` row / arm attribution.
pub fn dump_ginter_time() {
    gi_time::dump();
}

/// `Geom2dInt_GInter` (`Geom2dInt_GInter.hxx:43-...`), holding the
/// `IntRes2d_Intersection` result.
#[derive(Clone, Debug)]
pub struct Geom2dIntGInter {
    base: IntRes2dIntersection,
    /// `intcurvcurv.GetMinNbSamples()` of `IntCurve_IntCurveCurveGen.gxx:1023-1031`:
    /// `SetMinNbSamples` forwards to the poly-poly intersector, which the port
    /// creates per `Perform`, so the value is held here and applied to each
    /// instance. `IntCurve_IntPolyPolyGen()` starts at 20 (`gxx:87`).
    min_nb_samples: usize,
}

impl Default for Geom2dIntGInter {
    fn default() -> Self {
        Self::new()
    }
}

impl Geom2dIntGInter {
    pub fn new() -> Self {
        Self {
            base: IntRes2dIntersection::new(),
            min_nb_samples: 20,
        }
    }

    /// `GetMinNbSamples()` (`IntCurve_IntCurveCurveGen.gxx:1030-1033`).
    pub fn min_nb_samples(&self) -> usize {
        self.min_nb_samples
    }

    /// `SetMinNbSamples(theMinNbSamples)` (`IntCurve_IntCurveCurveGen.gxx:1023-1026`).
    pub fn set_min_nb_samples(&mut self, min_nb_samples: usize) {
        self.min_nb_samples = min_nb_samples;
    }

    /// `IntRes2d_Intersection::SetReversedParameters` (inherited).
    pub fn set_reversed_parameters(&mut self, flag: bool) {
        self.base.set_reversed_parameters(flag);
    }

    pub fn reversed_parameters(&self) -> bool {
        self.base.reversed_parameters()
    }

    pub fn is_done(&self) -> bool {
        self.base.is_done()
    }

    pub fn result(&self) -> &IntRes2dIntersection {
        &self.base
    }

    pub fn nb_points(&self) -> usize {
        self.base.nb_points()
    }

    pub fn point(&self, n: usize) -> IntRes2dIntersectionPoint {
        *self.base.point(n)
    }

    pub fn nb_segments(&self) -> usize {
        self.base.nb_segments()
    }

    pub fn segment(&self, n: usize) -> IntRes2dIntersectionSegment {
        *self.base.segment(n)
    }

    /// `Perform(C1, D1, C2, D2, TolConf, Tol)` (`gxx:182-225` ->
    /// `InternalPerform`).
    pub fn perform(
        &mut self,
        c1: &dyn Curve2d,
        d1: &IntRes2dDomain,
        c2: &dyn Curve2d,
        d2: &IntRes2dDomain,
        tol_conf: f64,
        tol: f64,
    ) {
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
        if DEPTH.with(|d| d.get()) > 40 {
            panic!("Geom2dIntGInter::perform recursion depth");
        }
        let on = gi_time::on();
        let t0 = std::time::Instant::now();
        self.internal_perform(c1, d1, c2, d2, tol_conf, tol);
        if on {
            use std::sync::atomic::Ordering;
            let t1 = gi_time::idx(curve_tool::geom2d_curve_type(c1));
            let t2 = gi_time::idx(curve_tool::geom2d_curve_type(c2));
            gi_time::N_PAIR[t1 * gi_time::TYPES + t2].fetch_add(1, Ordering::Relaxed);
            gi_time::N_PAIR_ALL.fetch_add(1, Ordering::Relaxed);
            gi_time::T_PAIR_ALL
                .fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
    }

    /// `Perform(C1, C2, D2, TolConf, Tol)` (`lxx:139-151`), the overload
    /// `SplitByLine` uses: `D1 = ComputeDomain(C1, max(TolConf, Tol))`.
    pub fn perform_with_d2(
        &mut self,
        c1: &dyn Curve2d,
        c2: &dyn Curve2d,
        d2: &IntRes2dDomain,
        tol_conf: f64,
        tol: f64,
    ) {
        let tol_domain = tol.max(tol_conf);
        let d1 = self.compute_domain(c1, tol_domain);
        self.perform(c1, &d1, c2, d2, tol_conf, tol);
    }

    /// `Perform(C, D, TolConf, Tol)` (`gxx:91-117`), the single-curve overload
    /// `ShapeAnalysis_Wire::CheckSelfIntersectingEdge`
    /// (`ShapeAnalysis_Wire.cxx:1300-1301`) uses.
    ///
    /// `gxx:99-106`: when the adaptor type is `Ellipse` / `Circle` /
    /// `Parabola` / `Hyperbola` / `Line` OCCT **resets the fields and marks the
    /// result done without intersecting anything** - a conic is never tested
    /// against itself. The `default:` arm goes to
    /// `intcurvcurv.Perform(C, D, TolConf, Tol)` (`gxx:108-113`), the
    /// polygon-approximation intersector `IntCurve_IntPolyPolyGen`
    /// (`IntCurve_IntPolyPolyGen.gxx`) instantiated as
    /// `Geom2dInt_TheIntPCurvePCurveOfGInter` (`Geom2dInt_TheIntPCurvePCurveOfGInter_0.cxx`
    /// + `Intf_InterferencePolygon2d.cxx`), ported as `Geom2dIntIntPolyPolyGen`.
    pub fn perform_curve(
        &mut self,
        c: &dyn Curve2d,
        d: &IntRes2dDomain,
        tol_conf: f64,
        tol: f64,
    ) {
        let on = gi_time::on();
        let t0 = std::time::Instant::now();
        let typ = curve_tool::geom2d_curve_type(c);
        let mut arm = gi_time::ARM_SELF_CONIC_SKIP;
        match typ {
            GeomAbsCurveType2d::Ellipse
            | GeomAbsCurveType2d::Circle
            | GeomAbsCurveType2d::Parabola
            | GeomAbsCurveType2d::Hyperbola
            | GeomAbsCurveType2d::Line => {
                // `gxx:97-106`.
                self.base.reset_fields();
                self.base.done = true;
            }
            _ => {
                arm = gi_time::ARM_SELF_POLY_POLY;
                // `gxx:108-113`.
                let mut intcurvcurv = Geom2dIntIntPolyPolyGen::new();
                intcurvcurv.set_min_nb_samples(self.min_nb_samples);
                intcurvcurv.base.set_reversed_parameters(false);
                intcurvcurv.perform_self(c, d, tol_conf, tol);
                self.base.set_values(intcurvcurv.result());
                self.base.done = true;
            }
        }
        if on {
            use std::sync::atomic::Ordering;
            gi_time::N_SELF[gi_time::idx(typ)].fetch_add(1, Ordering::Relaxed);
            gi_time::N_SELF_ALL.fetch_add(1, Ordering::Relaxed);
            gi_time::T_SELF_ALL
                .fetch_add(t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
            gi_time::arm(arm, t0);
        }
    }

    /// `Perform(C1, C2, TolConf, Tol)` (`lxx:110-121`).
    pub fn perform_curves(
        &mut self,
        c1: &dyn Curve2d,
        c2: &dyn Curve2d,
        tol_conf: f64,
        tol: f64,
    ) {
        let tol_domain = tol.max(tol_conf);
        let d1 = self.compute_domain(c1, tol_domain);
        let d2 = self.compute_domain(c2, tol_domain);
        self.perform(c1, &d1, c2, &d2, tol_conf, tol);
    }

    /// `ComputeDomain(C1, TolDomain)` (`gxx:120-177`).
    pub fn compute_domain(&self, c: &dyn Curve2d, tol_domain: f64) -> IntRes2dDomain {
        Self::domain_over_range(
            c,
            curve_tool::geom2d_first_parameter(c),
            curve_tool::geom2d_last_parameter(c),
            tol_domain,
        )
    }

    /// The same `ComputeDomain(C1, TolDomain)` (`gxx:120-177`) over an explicit
    /// range: OCCT reads `theC1.FirstParameter()` / `LastParameter()` of the
    /// `Geom2dAdaptor_Curve` it was handed, and a `BRepAdaptor_Curve2d` narrows
    /// that range to its edge's p-curve (`BRepAdaptor_Curve2d.cxx:51-62`).
    pub fn domain_over_range(
        c: &dyn Curve2d,
        first: f64,
        last: f64,
        tol_domain: f64,
    ) -> IntRes2dDomain {
        match curve_tool::geom2d_curve_type(c) {
            GeomAbsCurveType2d::Ellipse | GeomAbsCurveType2d::Circle => {
                let p1 = curve_tool::geom2d_value(c, first);
                let p2 = curve_tool::geom2d_value(c, last);
                let mut d = IntRes2dDomain::bounded(&p1, first, tol_domain, &p2, last, tol_domain);
                d.set_equivalent_parameters(first, first + PI + PI);
                d
            }
            _ => {
                let param_inf = first;
                let param_sup = last;
                let mut d = IntRes2dDomain::new();
                if param_inf > -INFINITE {
                    if param_sup < INFINITE {
                        d.set_bounded(
                            &curve_tool::geom2d_value(c, param_inf),
                            param_inf,
                            tol_domain,
                            &curve_tool::geom2d_value(c, param_sup),
                            param_sup,
                            tol_domain,
                        );
                    } else {
                        d.set_semi_infinite(&curve_tool::geom2d_value(c, param_inf), param_inf, tol_domain, true);
                    }
                } else if param_sup < INFINITE {
                    d.set_semi_infinite(&curve_tool::geom2d_value(c, param_sup), param_sup, tol_domain, false);
                }
                d
            }
        }
    }

    /// `IntCurve_IntCurveCurveGen::InternalPerform` (`gxx:235-...`).
    fn internal_perform(
        &mut self,
        c1: &dyn Curve2d,
        d1: &IntRes2dDomain,
        c2: &dyn Curve2d,
        d2: &IntRes2dDomain,
        tol_conf: f64,
        tol: f64,
    ) {
        let typ1 = curve_tool::geom2d_curve_type(c1);
        let typ2 = curve_tool::geom2d_curve_type(c2);

        use GeomAbsCurveType2d::*;

        match typ1 {
            // `gxx:249-339`: the `typ1 == Line` row.
            Line => match typ2 {
                Line => {
                    // `gxx:249-264`.
                    let l1 = curve_tool::line(c1).expect("line");
                    let l2 = curve_tool::line(c2).expect("line");
                    self.run_conic_conic(false, |icc| {
                        icc.perform_line_line(&l1, d1, &l2, d2, tol_conf, tol)
                    });
                }
                Circle => {
                    // `gxx:266-277`.
                    let l1 = curve_tool::line(c1).expect("line");
                    let c2c = curve_tool::circle(c2).expect("circle");
                    self.run_conic_conic(false, |icc| {
                        icc.perform_line_circle(&l1, d1, &c2c, d2, tol_conf, tol)
                    });
                }
                Ellipse => {
                    // `gxx:279-293`.
                    let l1 = curve_tool::line(c1).expect("line");
                    let e2 = curve_tool::ellipse(c2).expect("ellipse");
                    self.run_conic_conic(false, |icc| {
                        icc.perform_line_ellipse(&l1, d1, &e2, d2, tol_conf, tol)
                    });
                }
                Parabola => {
                    // `gxx:295-309`: `Perform(Lin2d, ..., Parab2d, ...)`
                    // (`IntCurve_IntConicConic.cxx:109-225`).
                    let l1 = curve_tool::line(c1).expect("line");
                    let p2 = curve_tool::parabola(c2).expect("parabola");
                    self.run_conic_conic(false, |icc| {
                        icc.perform_line_parabola(&l1, d1, &p2, d2, tol_conf, tol)
                    });
                }
                Hyperbola => {
                    // `gxx:311-325`: `Perform(Lin2d, ..., Hypr2d, ...)`
                    // (`IntCurve_IntConicConic.cxx:229-333`).
                    let l1 = curve_tool::line(c1).expect("line");
                    let h2 = curve_tool::hyperbola(c2).expect("hyperbola");
                    self.run_conic_conic(false, |icc| {
                        icc.perform_line_hyperbola(&l1, d1, &h2, d2, tol_conf, tol)
                    });
                }
                _ => {
                    // `gxx:327-339`: Line/default -> IntConicCurve.
                    let l1 = curve_tool::line(c1).expect("line");
                    self.run_conic_curve(false, |cc| cc.perform_line(&l1, d1, c2, d2, tol_conf, tol));
                }
            },

            // `gxx:342-433`: the `typ1 == Circle` row.
            Circle => {
                let c1c = curve_tool::circle(c1).expect("circle");
                match typ2 {
                    Line => {
                        // `gxx:346-358`: reversed into
                        // `Perform(Line(C2), D2, Circ(C1), D1, ...)`.
                        let l2 = curve_tool::line(c2).expect("line");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_line_circle(&l2, d2, &c1c, d1, tol_conf, tol)
                        });
                    }
                    Circle => {
                        // `gxx:360-374`.
                        let c2c = curve_tool::circle(c2).expect("circle");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_circle_circle(&c1c, d1, &c2c, d2, tol_conf, tol)
                        });
                    }
                    Ellipse => {
                        // `gxx:377-388`: `Perform(Circ2d, ..., Elips2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:438-483`).
                        let e2 = curve_tool::ellipse(c2).expect("ellipse");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_circle_ellipse(&c1c, d1, &e2, d2, tol_conf, tol)
                        });
                    }
                    Parabola => {
                        // `gxx:390-404`: `Perform(Circ2d, ..., Parab2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:337-435`).
                        let p2 = curve_tool::parabola(c2).expect("parabola");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_circle_parabola(&c1c, d1, &p2, d2, tol_conf, tol)
                        });
                    }
                    Hyperbola => {
                        // `gxx:406-419`: `Perform(Circ2d, ..., Hypr2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:486-581`).
                        let h2 = curve_tool::hyperbola(c2).expect("hyperbola");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_circle_hyperbola(&c1c, d1, &h2, d2, tol_conf, tol)
                        });
                    }
                    _ => {
                        // `gxx:421-433`: Circle/default -> IntConicCurve.
                        self.run_conic_curve(false, |cc| {
                            cc.perform_circle(&c1c, d1, c2, d2, tol_conf, tol)
                        });
                    }
                }
            }

            // `gxx:438-529`: the `typ1 == Ellipse` row.
            Ellipse => {
                let e1 = curve_tool::ellipse(c1).expect("ellipse");
                match typ2 {
                    Line => {
                        // `gxx:441-455`: reversed into
                        // `Perform(Line(C2), D2, Elips(C1), D1, ...)`.
                        let l2 = curve_tool::line(c2).expect("line");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_line_ellipse(&l2, d2, &e1, d1, tol_conf, tol)
                        });
                    }
                    Circle => {
                        // `gxx:458-471`: reversed into
                        // `Perform(Circ(C2), D2, Elips(C1), D1, ...)`.
                        let c2c = curve_tool::circle(c2).expect("circle");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_circle_ellipse(&c2c, d2, &e1, d1, tol_conf, tol)
                        });
                    }
                    Ellipse => {
                        // `gxx:473-486`: `Perform(Elips2d, ..., Elips2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:913-957`).
                        let e2 = curve_tool::ellipse(c2).expect("ellipse");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_ellipse_ellipse(&e1, d1, &e2, d2, tol_conf, tol)
                        });
                    }
                    Parabola => {
                        // `gxx:488-502`: `Perform(Elips2d, ..., Parab2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:690-807`).
                        let p2 = curve_tool::parabola(c2).expect("parabola");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_ellipse_parabola(&e1, d1, &p2, d2, tol_conf, tol)
                        });
                    }
                    Hyperbola => {
                        // `gxx:504-518`: `Perform(Elips2d, ..., Hypr2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:959-1062`).
                        let h2 = curve_tool::hyperbola(c2).expect("hyperbola");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_ellipse_hyperbola(&e1, d1, &h2, d2, tol_conf, tol)
                        });
                    }
                    _ => {
                        // `gxx:517-529`: Ellipse/default -> IntConicCurve.
                        self.run_conic_curve(false, |cc| {
                            cc.perform_ellipse(&e1, d1, c2, d2, tol_conf, tol)
                        });
                    }
                }
            }

            // `gxx:532-624`: the `typ1 == Parabola` row.
            Parabola => {
                let p1 = curve_tool::parabola(c1).expect("parabola");
                match typ2 {
                    Line => {
                        // `gxx:537-549`: reversed into
                        // `Perform(Line(C2), D2, Parab(C1), D1, ...)`.
                        let l2 = curve_tool::line(c2).expect("line");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_line_parabola(&l2, d2, &p1, d1, tol_conf, tol)
                        });
                    }
                    Circle => {
                        // `gxx:552-564`: reversed into
                        // `Perform(Circ(C2), D2, Parab(C1), D1, ...)`.
                        let c2c = curve_tool::circle(c2).expect("circle");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_circle_parabola(&c2c, d2, &p1, d1, tol_conf, tol)
                        });
                    }
                    Ellipse => {
                        // `gxx:567-579`: reversed into
                        // `Perform(Elips(C2), D2, Parab(C1), D1, ...)`.
                        let e2 = curve_tool::ellipse(c2).expect("ellipse");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_ellipse_parabola(&e2, d2, &p1, d1, tol_conf, tol)
                        });
                    }
                    Parabola => {
                        // `gxx:582-594`: `Perform(Parab2d, ..., Parab2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:584-688`).
                        let p2 = curve_tool::parabola(c2).expect("parabola");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_parabola_parabola(&p1, d1, &p2, d2, tol_conf, tol)
                        });
                    }
                    Hyperbola => {
                        // `gxx:597-609`: `Perform(Parab2d, ..., Hypr2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:809-911`).
                        let h2 = curve_tool::hyperbola(c2).expect("hyperbola");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_parabola_hyperbola(&p1, d1, &h2, d2, tol_conf, tol)
                        });
                    }
                    _ => {
                        // `gxx:612-624`: Parabola/default -> IntConicCurve.
                        self.run_conic_curve(false, |cc| {
                            cc.perform_parabola(&p1, d1, c2, d2, tol_conf, tol)
                        });
                    }
                }
            }

            // `gxx:627-723`: the `typ1 == Hyperbola` row.
            Hyperbola => {
                let h1 = curve_tool::hyperbola(c1).expect("hyperbola");
                match typ2 {
                    Line => {
                        // `gxx:631-643`: reversed into
                        // `Perform(Line(C2), D2, Hypr(C1), D1, ...)`.
                        let l2 = curve_tool::line(c2).expect("line");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_line_hyperbola(&l2, d2, &h1, d1, tol_conf, tol)
                        });
                    }
                    Circle => {
                        // `gxx:646-658`: reversed into
                        // `Perform(Circ(C2), D2, Hypr(C1), D1, ...)`.
                        let c2c = curve_tool::circle(c2).expect("circle");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_circle_hyperbola(&c2c, d2, &h1, d1, tol_conf, tol)
                        });
                    }
                    Ellipse => {
                        // `gxx:661-673`: reversed into
                        // `Perform(Elips(C2), D2, Hypr(C1), D1, ...)`.
                        let e2 = curve_tool::ellipse(c2).expect("ellipse");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_ellipse_hyperbola(&e2, d2, &h1, d1, tol_conf, tol)
                        });
                    }
                    Parabola => {
                        // `gxx:676-688`: reversed into
                        // `Perform(Parab(C2), D2, Hypr(C1), D1, ...)`.
                        let p2 = curve_tool::parabola(c2).expect("parabola");
                        self.run_conic_conic(true, |icc| {
                            icc.perform_parabola_hyperbola(&p2, d2, &h1, d1, tol_conf, tol)
                        });
                    }
                    Hyperbola => {
                        // `gxx:691-707`: `Perform(Hypr2d, ..., Hypr2d, ...)`
                        // (`IntCurve_IntConicConic.cxx:1064-1166`).
                        let h2 = curve_tool::hyperbola(c2).expect("hyperbola");
                        self.run_conic_conic(false, |icc| {
                            icc.perform_hyperbola_hyperbola(&h1, d1, &h2, d2, tol_conf, tol)
                        });
                    }
                    _ => {
                        // `gxx:710-722`: Hyperbola/default -> IntConicCurve.
                        self.run_conic_curve(false, |cc| {
                            cc.perform_hyperbola(&h1, d1, c2, d2, tol_conf, tol)
                        });
                    }
                }
            }

            // `gxx:726-813`: the `default:` row (`typ1` is a Bezier, BSpline,
            // offset or other curve).
            _ => match typ2 {
                Line => {
                    // `gxx:729-741`.
                    let l2 = curve_tool::line(c2).expect("line");
                    self.run_conic_curve(true, |cc| {
                        cc.perform_line(&l2, d2, c1, d1, tol_conf, tol)
                    });
                }
                Circle => {
                    // `gxx:744-756`.
                    let c2c = curve_tool::circle(c2).expect("circle");
                    self.run_conic_curve(true, |cc| {
                        cc.perform_circle(&c2c, d2, c1, d1, tol_conf, tol)
                    });
                }
                Ellipse => {
                    // `gxx:759-771`.
                    let e2 = curve_tool::ellipse(c2).expect("ellipse");
                    self.run_conic_curve(true, |cc| {
                        cc.perform_ellipse(&e2, d2, c1, d1, tol_conf, tol)
                    });
                }
                Parabola => {
                    // `gxx:774-786`.
                    let p2 = curve_tool::parabola(c2).expect("parabola");
                    self.run_conic_curve(true, |cc| {
                        cc.perform_parabola(&p2, d2, c1, d1, tol_conf, tol)
                    });
                }
                Hyperbola => {
                    // `gxx:788-798`.
                    let h2 = curve_tool::hyperbola(c2).expect("hyperbola");
                    self.run_conic_curve(true, |cc| {
                        cc.perform_hyperbola(&h2, d2, c1, d1, tol_conf, tol)
                    });
                }
                _ => {
                    // `gxx:799-812`: `intcurvcurv.SetReversedParameters(false);
                    // intcurvcurv.Perform(C1, D1, C2, D2, TolConf, Tol)`, then
                    // `SetValues` (this instantiation has `Composite == false`),
                    // `done = true`. This is the `IntCurve_IntPolyPolyGen`
                    // polygon-approximation intersector ported as
                    // `Geom2dIntIntPolyPolyGen`.
                    let on = gi_time::on();
                    let t0 = std::time::Instant::now();
                    let mut intcurvcurv = Geom2dIntIntPolyPolyGen::new();
                    intcurvcurv.set_min_nb_samples(self.min_nb_samples);
                    intcurvcurv.base.set_reversed_parameters(false);
                    intcurvcurv.perform(c1, d1, c2, d2, tol_conf, tol);
                    self.base.set_values(intcurvcurv.result());
                    self.base.done = true;
                    if on {
                        gi_time::arm(gi_time::ARM_POLY_POLY, t0);
                    }
                }
            },
        }
    }

    /// One `intconiconi` arm of `IntCurve_IntCurveCurveGen::InternalPerform`
    /// (`gxx:253-260` and its twins): build the dedicated
    /// `IntCurve_IntConicConic`, run the arm's overload on it, and copy the
    /// result into the `IntRes2d_Intersection` base (`Composite` is always false
    /// for this instantiation, so `SetValues` is the only tail).
    fn run_conic_conic<F>(&mut self, reversed: bool, f: F)
    where
        F: FnOnce(&mut IntCurveIntConicConic),
    {
        let on = gi_time::on();
        let t0 = std::time::Instant::now();
        let mut icc = IntCurveIntConicConic::new();
        icc.set_reversed_parameters(reversed);
        f(&mut icc);
        self.base.set_values(icc.result());
        if on {
            gi_time::arm(gi_time::ARM_CONIC_CONIC, t0);
        }
    }

    /// One `intconicurv` arm of `IntCurve_IntCurveCurveGen::InternalPerform`
    /// (`gxx:328-336` and its twins).
    fn run_conic_curve<F>(&mut self, reversed: bool, f: F)
    where
        F: FnOnce(&mut IntConicCurveGen),
    {
        let on = gi_time::on();
        let t0 = std::time::Instant::now();
        let mut cc = IntConicCurveGen::new();
        cc.set_reversed_parameters(reversed);
        f(&mut cc);
        self.base.set_values(cc.result());
        if on {
            gi_time::arm(gi_time::ARM_CONIC_CURVE, t0);
        }
    }
}