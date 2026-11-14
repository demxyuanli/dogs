//! Shared `Geom2d_BSplineCurve` builders for the polar approximator.

use occt_core::bspl::banded_interp;
use occt_core::gp::GpPnt2d;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;

/// `new Geom2d_BSplineCurve(Poles[, Weights], Knots, Mults, Degree, Periodic)`.
pub(super) fn from_poles_knots_mults(
    poles: &[GpPnt2d],
    weights: Option<Vec<f64>>,
    knots: &[f64],
    mults: &[i32],
    degree: usize,
    periodic: bool,
) -> Option<Geom2dBSplineCurve> {
    let flat = banded_interp::knot_sequence(knots, mults, degree as i32);
    let xs: Vec<f64> = poles.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = poles.iter().map(|p| p.y()).collect();
    Geom2dBSplineCurve::from_flat(xs, ys, weights, flat, degree, periodic).ok()
}

/// Degree-elevate a Bezier pole chain to `max_deg` (single-span `BSplCLib::IncreaseDegree`).
pub(super) fn elevate_bezier_poles(poles: &[GpPnt2d], max_deg: usize) -> Vec<GpPnt2d> {
    let mut cur = poles.to_vec();
    while cur.len().saturating_sub(1) < max_deg {
        let n = cur.len() - 1;
        let mut next = vec![GpPnt2d::new(0.0, 0.0); n + 2];
        next[0] = cur[0];
        next[n + 1] = cur[n];
        for i in 1..=n {
            let a = i as f64 / (n + 1) as f64;
            next[i] = GpPnt2d::new(
                (1.0 - a) * cur[i - 1].x() + a * cur[i].x(),
                (1.0 - a) * cur[i - 1].y() + a * cur[i].y(),
            );
        }
        cur = next;
    }
    cur
}
