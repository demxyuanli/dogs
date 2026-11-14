use super::prelude::*;
use super::*;

/// All local extrema of |C1−C2| via grid → bracket sign changes → Newton.

/// Deduplicate by parameter proximity and sort ascending by distance.
pub(super) fn dedupe_sort(v: Vec<ExtremaPair>) -> Vec<ExtremaPair> {
    let mut out: Vec<ExtremaPair> = Vec::new();
    for e in v {
        if let Some(o) = out.iter_mut().find(|o| (o.u1 - e.u1).abs() < 1e-5 && (o.u2 - e.u2).abs() < 1e-5) {
            if e.distance < o.distance {
                *o = e;
            }
        } else {
            out.push(e);
        }
    }
    out.sort_by(|a, b| a.distance.partial_cmp(&b.distance).unwrap_or(Ordering::Equal));
    out
}

pub(super) fn param_in(u: f64, lo: f64, hi: f64) -> bool {
    let lo_ok = !lo.is_finite() || u >= lo - CONFUSION;
    let hi_ok = !hi.is_finite() || u <= hi + CONFUSION;
    lo_ok && hi_ok
}

/// Map `u` into `[lo, lo+period)` for a periodic curve (OCCT `ElCLib::InPeriod`).
pub(super) fn in_period(u: f64, lo: f64, period: f64) -> f64 {
    if period <= 0.0 || !lo.is_finite() {
        u
    } else {
        lo + (u - lo).rem_euclid(period)
    }
}

// ---------------------------------------------------------------------------
// Public dispatch.
// ---------------------------------------------------------------------------

/// `Extrema_ExtCC` over the curves' own parameter ranges.
pub fn curve_curve_extrema_all(c1: &dyn Curve, c2: &dyn Curve) -> Vec<ExtremaPair> {
    let (a1, b1) = (c1.first_parameter(), c1.last_parameter());
    let (a2, b2) = (c2.first_parameter(), c2.last_parameter());
    curve_curve_extrema_all_range(c1, c2, a1, b1, a2, b2)
}

/// `Extrema_ExtCC(C1, C2, U1, U2, V1, V2)` — the extrema over explicit parameter
/// ranges (`Extrema_ExtCC.cxx:150-190` installs them with `Initialize`/`SetParams`
/// and hands them to `Extrema_ECC`, i.e. `Extrema_GGenExtCC`, as
/// `myLowBorder`/`myUppBorder`, `cxx:180`).
///
/// This is what a caller that owns a *bounded* piece of an unbounded curve (an
/// edge whose curve is an infinite line) must use: feeding the adaptor's own
/// `±Precision::Infinite()` bounds to the optimizer cannot resolve extrema near
/// small parameters.
///
/// Lines/circles plus elementary partners are solved analytically
/// (`Extrema_ExtElC`, `Extrema_ExtCC.cxx:251-305`); everything else goes through
/// [`GGenExtCC`]. Deduplicated and sorted by distance.
pub fn curve_curve_extrema_all_range(
    c1: &dyn Curve,
    c2: &dyn Curve,
    a1: f64,
    b1: f64,
    a2: f64,
    b2: f64,
) -> Vec<ExtremaPair> {
    curve_curve_extrema_all_range_ex(c1, c2, a1, b1, a2, b2).0
}

/// Same as [`curve_curve_extrema_all_range`], plus `Extrema_ExtCC::IsParallel`
/// (`Extrema_ExtCC.cxx:328-335` / `PrepareResults` `:846` / `:918`).
pub fn curve_curve_extrema_all_range_ex(
    c1: &dyn Curve,
    c2: &dyn Curve,
    a1: f64,
    b1: f64,
    a2: f64,
    b2: f64,
) -> (Vec<ExtremaPair>, bool) {
    // `Extrema_ExtCC::Perform` dispatches on `Adaptor3d_Curve::GetType()`
    // (`Extrema_ExtCC.cxx:251-305`): a line plus an elementary curve, or two
    // circles, go to the analytic `Extrema_ExtElC`; everything else to
    // `Extrema_ECC` (= `Extrema_GGenExtCC`). The port reads the type from the
    // curve's own queries (`gp_line`/`gp_circ`), not from a sampling
    // classifier — the previous `is_line`/`classify_circle` reconstruction is
    // gone with the invented seed set.
    let l1 = c1.gp_line();
    let l2 = c2.gp_line();
    let g1 = c1.gp_circ();
    let g2 = c2.gp_circ();

    let (analytic, analytic_par): (Vec<ExtremaPair>, bool) = match (l1, l2, g1, g2) {
        (Some(l1), Some(l2), _, _) => {
            let d1 = l1.direction();
            let d2 = l2.direction();
            let cosa = d1.dot(&d2);
            let sqsina = 1.0 - cosa * cosa;
            // `Extrema_ExtElC(Lin,Lin)` (`Extrema_ExtElC.cxx:328-339`).
            let is_par = sqsina < RESOLUTION || d1.is_parallel(&d2);
            (line_line_extrema(&l1, &l2), is_par)
        }
        (Some(l), None, _, Some(c)) => {
            let pairs = line_circle_extrema(&l, &c);
            // Infinite-roots arm of `Extrema_ExtElC(Lin,Circ)` sets `myIsPar`
            // (`Extrema_ExtElC.cxx:588-601`); detected here via ExtElC.
            let is_par = crate::extrema_el_c::ExtremaExtElC::line_circle(&l, &c)
                .is_parallel()
                .unwrap_or(false);
            (pairs, is_par)
        }
        (None, Some(l), Some(c), _) => {
            let mut out = line_circle_extrema(&l, &c);
            for e in out.iter_mut() {
                std::mem::swap(&mut e.p1, &mut e.p2);
                std::mem::swap(&mut e.u1, &mut e.u2);
                std::mem::swap(&mut e.v1, &mut e.v2);
            }
            let is_par = crate::extrema_el_c::ExtremaExtElC::line_circle(&l, &c)
                .is_parallel()
                .unwrap_or(false);
            (out, is_par)
        }
        (None, None, Some(g1), Some(g2)) => {
            // Coaxial same-plane circles: `Extrema_ExtElC(Circ,Circ)`
            // (`Extrema_ExtElC.cxx:995-1007`).
            let is_par = g1.location().square_distance(&g2.location()) < CONFUSION * CONFUSION
                && g1.axis().direction().is_parallel(g2.axis().direction());
            (circle_circle_extrema(&g1, &g2), is_par)
        }
        _ => (Vec::new(), false),
    };

    if !analytic.is_empty() {
        // Map periodic parameters into the curve range before the range check.
        let p1 = if c1.is_periodic() {
            c1.period()
        } else {
            0.0
        };
        let p2 = if c2.is_periodic() {
            c2.period()
        } else {
            0.0
        };
        let analytic: Vec<ExtremaPair> = analytic
            .into_iter()
            .map(|mut e| {
                e.u1 = in_period(e.u1, a1, p1);
                e.u2 = in_period(e.u2, a2, p2);
                e
            })
            .collect();
        let filtered: Vec<ExtremaPair> = analytic
            .into_iter()
            .filter(|e| param_in(e.u1, a1, b1) && param_in(e.u2, a2, b2))
            .collect();
        if !filtered.is_empty() {
            return (dedupe_sort(filtered), analytic_par);
        }
        // Parallel elementary case with no in-range point pair still reports
        // `IsParallel` (`PrepareParallelResult`, `Extrema_ExtCC.cxx:397+`).
        if analytic_par {
            return (Vec::new(), true);
        }
    }

    // `Extrema_ExtCC` falls back to `Extrema_ECC`, which *is*
    // `Extrema_GGenExtCC` (`Extrema_ECC.hxx:23-28`), for every pair that is not
    // an elementary `Extrema_ExtElC` case (`Extrema_ExtCC.cxx:248-305`).
    let mut g = GGenExtCC::new(c1, c2, (a1, a2), (b1, b2));
    if g.perform().is_err() || !g.is_done() {
        return (Vec::new(), false);
    }
    let is_par = g.is_parallel();
    let mut out: Vec<ExtremaPair> = Vec::new();
    for n in 1..=g.nb_ext() {
        let (u, p1, v, p2) = g.points(n);
        out.push(pair_cc(p1, u, p2, v));
    }
    (dedupe_sort(out), is_par)
}

/// Minimum distance between two curves (with the closest points and
/// parameters). The first entry of `curve_curve_extrema_all` (sorted ascending).
///
/// `None` means OCCT's `myDone = false` — `Extrema_GGenExtCC::Perform`
/// (`Extrema_GGenExtCC.hxx:691-695`) returns without solutions when the search
/// finds none, and no fabricated pair is produced. The previous body fell back to
/// a 16×16 parameter grid and finally to a zero-distance pair at the origin
/// (audit A15).
pub fn curve_curve_extrema(c1: &dyn Curve, c2: &dyn Curve) -> Option<ExtremaPair> {
    curve_curve_extrema_all(c1, c2).into_iter().next()
}

/// Local extremum of the distance between two curves from seed parameters.
/// Port of `Extrema_LocateExtCC` (`Extrema_LocateExtCC.cxx:26-74`), which runs
/// `Extrema_LocECC` = `Extrema_GenLocateExtCC` -> `Extrema_CCLocFOfLocECC`
/// (`Extrema_GFuncExtCC` 3D) under `math_FunctionSetRoot`. The previous body was
/// a self-invented Newton loop (`refine_curve_curve` / `f_and_jac`), both deleted.
pub fn locate_extcc(c1: &dyn Curve, c2: &dyn Curve, u0: f64, v0: f64) -> Option<ExtremaPair> {
    let loc = ExtremaLocateExtCC::new(c1, c2, u0, v0);
    if !loc.is_done() {
        return None;
    }
    let (p1, p2) = loc.point();
    Some(pair_cc(p1.value(), p1.parameter(), p2.value(), p2.parameter()))
}
