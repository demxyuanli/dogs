//! Phase 4 module: geom2d_api — high-level 2D geometry algorithms.
//! Ports of `Geom2dAPI_ProjectPointOnCurve` and `Geom2dAPI_InterCurveCurve`.

use occt_core::gp::{GpCirc2d, GpLin2d, GpPnt2d, GpVec2d};
use occt_core::intana2d::ana_intersection::IntAna2dAnaIntersection;
use crate::curve::Curve2d;
use crate::curve_ops::{curve2d_closest_point, lin2d_intersection};
use crate::geom2d_int::Geom2dIntGInter;

/// Result of projecting a point onto a curve.
#[derive(Debug, Clone)]
pub struct Project2d {
    pub parameter: f64,
    pub point: GpPnt2d,
    pub distance: f64,
}

/// Project `p` onto `c`. Wraps [`curve2d_closest_point`] with a bounded Newton
/// refinement on the tangency condition `(c(u) - p)·c'(u) = 0`.
pub fn project_point_on_curve_2d(c: &dyn Curve2d, p: &GpPnt2d, tol: f64) -> Option<Project2d> {
    let (mut u, mut q) = curve2d_closest_point(c, p, tol)?;
    let a = c.first_parameter();
    let b = c.last_parameter();
    if a.is_finite() && b.is_finite() {
        for _ in 0..8 {
            let (p0, d1) = c.d1(u);
            let (_, _, d2) = c.d2(u);
            let dx = p0.x() - p.x();
            let dy = p0.y() - p.y();
            let f = dx * d1.x() + dy * d1.y();
            let df = d1.x() * d1.x() + d1.y() * d1.y() + dx * d2.x() + dy * d2.y();
            if df.abs() < 1e-15 {
                break;
            }
            let nu = u - f / df;
            if !nu.is_finite() || nu < a || nu > b {
                break;
            }
            if (nu - u).abs() < 1e-14 {
                u = nu;
                break;
            }
            u = nu;
        }
        q = c.d0(u);
    }
    Some(Project2d {
        parameter: u,
        point: q,
        distance: q.distance(p),
    })
}

/// Unit tangent vector at parameter `u`.
pub fn tangent2d(c: &dyn Curve2d, u: f64) -> GpVec2d {
    let (_, v) = c.d1(u);
    v.normalized().unwrap_or_else(|_| GpVec2d::new(1.0, 0.0))
}

/// Unit normal vector at parameter `u` (tangent rotated +90°).
pub fn normal2d(c: &dyn Curve2d, u: f64) -> GpVec2d {
    let t = tangent2d(c, u);
    GpVec2d::new(-t.y(), t.x())
}

/// A point shared by two curves, with the parameter on each.
#[derive(Debug, Clone)]
pub struct CurveIntersection2d {
    pub u1: f64,
    pub u2: f64,
    pub point: GpPnt2d,
}

/// Intersections of two curves — the point view of
/// `Geom2dAPI_InterCurveCurve(C1, C2, Tol)`: `NbPoints()` + `Point(i)`
/// (`Geom2dAPI_InterCurveCurve.cxx:87-105`).
///
/// `Init` (`cxx:54-69`) does nothing but build
/// `Geom2dInt_GInter(Geom2dAdaptor_Curve(C1), Geom2dAdaptor_Curve(C2), Tol, Tol)`;
/// the `Geom2dAdaptor_Curve` of a curve spans its own `FirstParameter()`
/// `..LastParameter()`, which is `IntCurve_IntCurveCurveGen::Perform(C1, C2,
/// TolConf, Tol)`'s `ComputeDomain` over that same range (`lxx:110-121`,
/// `gxx:120-177`). No line/line special case and no extrema fallback: the
/// intersector is `Geom2dInt_GInter` end to end, so coincident curves produce a
/// segment (and therefore zero points) exactly as OCCT does.
pub fn intersect_curves(a: &dyn Curve2d, b: &dyn Curve2d, tol: f64) -> Vec<CurveIntersection2d> {
    let mut ginter = Geom2dIntGInter::new();
    ginter.perform_curves(a, b, tol, tol);
    // `cxx:87-95`: `NbPoints()` yields 0 when `IsDone()` is false.
    if !ginter.is_done() {
        return Vec::new();
    }
    (1..=ginter.nb_points())
        .map(|i| {
            let p = ginter.point(i);
            CurveIntersection2d {
                u1: p.param_on_first(),
                u2: p.param_on_second(),
                point: *p.value(),
            }
        })
        .collect()
}

/// Exact intersection of two infinite lines. `None` when parallel or coincident.
pub fn intersect_line_line(l1: &GpLin2d, l2: &GpLin2d) -> Option<GpPnt2d> {
    lin2d_intersection(l1, l2)
}

/// Circle/line intersections, the point view of
/// `IntAna2d_AnaIntersection::Perform(L, C)` (`IntAna2d_AnaIntersection_3.cxx:27-107`)
/// followed by `NbPoints()` / `Point(i).Value()`.
///
/// The tangency test, the two-point ordering and the "no solution" threshold are
/// whatever that overload decides (`d.abs() - Radius` against
/// `RealEpsilon()*Radius`); nothing here re-derives them.
pub fn intersect_circle_line(c: &GpCirc2d, l: &GpLin2d) -> Vec<GpPnt2d> {
    let mut ana = IntAna2dAnaIntersection::new();
    ana.perform_lin_circ(l, c);
    if !ana.is_done() {
        return Vec::new();
    }
    (1..=ana.nb_points())
        .map(|i| *ana.point(i).value())
        .collect()
}

/// Circle/circle intersections, the point view of
/// `IntAna2d_AnaIntersection::Perform(C1, C2)` (`IntAna2d_AnaIntersection_2.cxx:23-211`).
///
/// Concentric non-coincident circles report `ParallelElements()` with zero
/// points, coincident circles report `IdenticalElements()` with zero points —
/// both give an empty point list here, as they do through `NbPoints()` in OCCT.
pub fn intersect_circle_circle(c1: &GpCirc2d, c2: &GpCirc2d) -> Vec<GpPnt2d> {
    let mut ana = IntAna2dAnaIntersection::new();
    ana.perform_circ_circ(c1, c2);
    if !ana.is_done() {
        return Vec::new();
    }
    (1..=ana.nb_points())
        .map(|i| *ana.point(i).value())
        .collect()
}

/// Signed area swept by the curve over `[a, b]`: `∫(x·dy − y·dx)/2` by the
/// trapezoid rule on the integrand `(x·y' − y·x')/2`.
pub fn curve2d_signed_area(c: &dyn Curve2d, a: f64, b: f64, samples: usize) -> f64 {
    let n = samples.max(2);
    let h = (b - a) / n as f64;
    let integrand = |u: f64| {
        let p = c.d0(u);
        let (_, d) = c.d1(u);
        0.5 * (p.x() * d.y() - p.y() * d.x())
    };
    let mut sum = 0.5 * (integrand(a) + integrand(b));
    for i in 1..n {
        sum += integrand(a + i as f64 * h);
    }
    sum * h
}

/// Axis-aligned bounding box of a bounded curve by sampling: `(min, max)`.
/// Unbounded curves return an empty/infinite box.
pub fn curve2d_bbox(c: &dyn Curve2d, samples: usize) -> (GpPnt2d, GpPnt2d) {
    let a = c.first_parameter();
    let b = c.last_parameter();
    if !a.is_finite() || !b.is_finite() {
        return (
            GpPnt2d::new(f64::INFINITY, f64::INFINITY),
            GpPnt2d::new(f64::NEG_INFINITY, f64::NEG_INFINITY),
        );
    }
    let n = samples.max(2);
    let mut minx = f64::INFINITY;
    let mut maxx = f64::NEG_INFINITY;
    let mut miny = f64::INFINITY;
    let mut maxy = f64::NEG_INFINITY;
    for i in 0..=n {
        let q = c.d0(a + (b - a) * i as f64 / n as f64);
        minx = minx.min(q.x());
        maxx = maxx.max(q.x());
        miny = miny.min(q.y());
        maxy = maxy.max(q.y());
    }
    (GpPnt2d::new(minx, miny), GpPnt2d::new(maxx, maxy))
}

// --- internals -------------------------------------------------------------


#[cfg(test)]
mod tests {
    use super::*;
    use crate::circle::Geom2dCircle;
    use crate::line::Geom2dLine;
    use occt_core::gp::{GpAx22d, GpDir2d};

    fn circle(center: (f64, f64), r: f64) -> Geom2dCircle {
        let ax = GpAx22d::from_xdir(GpPnt2d::new(center.0, center.1), GpDir2d::default());
        Geom2dCircle::new(GpCirc2d::new(ax, r))
    }
    fn line(p: (f64, f64), d: (f64, f64)) -> Geom2dLine {
        Geom2dLine::from_pnt_dir(GpPnt2d::new(p.0, p.1), GpDir2d::new(d.0, d.1).unwrap())
    }

    #[test]
    fn circle_line_radius2_exact() {
        let c = GpCirc2d::new(GpAx22d::standard(), 2.0);
        let l = GpLin2d::from_pnt_dir(GpPnt2d::zero(), GpDir2d::new(1.0, 0.0).unwrap()); // y = 0
        let hits = intersect_circle_line(&c, &l);
        assert_eq!(hits.len(), 2, "hits={hits:?}");
        let mut xs: Vec<f64> = hits.iter().map(|p| p.x()).collect();
        xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!((xs[0] + 2.0).abs() < 1e-9, "x0={}", xs[0]);
        assert!((xs[1] - 2.0).abs() < 1e-9, "x1={}", xs[1]);
        for p in &hits {
            assert!(p.y().abs() < 1e-9);
        }
    }

    #[test]
    fn circle_line_radius2_through_intersect_curves() {
        let c = circle((0.0, 0.0), 2.0);
        let l = line((0.0, 0.0), (1.0, 0.0));
        let hits = intersect_curves(&c as &dyn Curve2d, &l as &dyn Curve2d, 1e-9);
        assert_eq!(hits.len(), 2, "hits={hits:?}");
        let mut xs: Vec<f64> = hits.iter().map(|h| h.point.x()).collect();
        xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert!((xs[0] + 2.0).abs() < 1e-9, "x0={}", xs[0]);
        assert!((xs[1] - 2.0).abs() < 1e-9, "x1={}", xs[1]);
    }

    #[test]
    fn circle_circle_two_points() {
        let c1 = GpCirc2d::new(GpAx22d::standard(), 2.0);
        let c2 = GpCirc2d::new(
            GpAx22d::from_xdir(GpPnt2d::new(3.0, 0.0), GpDir2d::default()),
            2.0,
        );
        let hits = intersect_circle_circle(&c1, &c2);
        assert_eq!(hits.len(), 2, "hits={hits:?}");
        for p in &hits {
            assert!((p.x() - 1.5).abs() < 1e-9, "x={}", p.x());
        }
        let ys: Vec<f64> = hits.iter().map(|p| p.y()).collect();
        assert!((ys[0].abs() - 1.3228756555).abs() < 1e-6, "ys={ys:?}");
    }

    #[test]
    fn circle_circle_concentric_and_separated() {
        let c1 = GpCirc2d::new(GpAx22d::standard(), 2.0);
        let c2 = GpCirc2d::new(GpAx22d::standard(), 1.0);
        assert!(intersect_circle_circle(&c1, &c2).is_empty(), "concentric");
        let c3 = GpCirc2d::new(
            GpAx22d::from_xdir(GpPnt2d::new(5.0, 0.0), GpDir2d::default()),
            1.0,
        );
        assert!(intersect_circle_circle(&c1, &c3).is_empty(), "separated");
    }

    #[test]
    fn circle_line_no_hit() {
        let c = GpCirc2d::new(GpAx22d::standard(), 1.0);
        let l = GpLin2d::from_pnt_dir(GpPnt2d::new(2.0, 0.0), GpDir2d::new(0.0, 1.0).unwrap()); // x = 2
        assert!(intersect_circle_line(&c, &l).is_empty());

        let gc = circle((0.0, 0.0), 1.0);
        let gl = line((2.0, 0.0), (0.0, 1.0));
        assert!(intersect_curves(&gc as &dyn Curve2d, &gl as &dyn Curve2d, 1e-9).is_empty());
    }

    #[test]
    fn line_line_exact_and_parallel() {
        let l1 = GpLin2d::from_pnt_dir(GpPnt2d::new(0.0, 1.0), GpDir2d::new(1.0, 0.0).unwrap()); // y = 1
        let l2 = GpLin2d::from_pnt_dir(GpPnt2d::new(1.0, 0.0), GpDir2d::new(0.0, 1.0).unwrap()); // x = 1
        let p = intersect_line_line(&l1, &l2).expect("lines cross");
        assert!((p.x() - 1.0).abs() < 1e-12 && (p.y() - 1.0).abs() < 1e-12);

        let par = GpLin2d::from_pnt_dir(GpPnt2d::new(0.0, 5.0), GpDir2d::new(1.0, 0.0).unwrap());
        assert!(intersect_line_line(&l1, &par).is_none(), "parallel");

        let g1 = line((0.0, 1.0), (1.0, 0.0));
        let g2 = line((1.0, 0.0), (0.0, 1.0));
        let hits = intersect_curves(&g1 as &dyn Curve2d, &g2 as &dyn Curve2d, 1e-9);
        assert_eq!(hits.len(), 1, "hits={hits:?}");
        assert!((hits[0].point.x() - 1.0).abs() < 1e-12 && (hits[0].point.y() - 1.0).abs() < 1e-12);
        assert!((hits[0].u1 - 1.0).abs() < 1e-9, "u1={}", hits[0].u1);
        assert!((hits[0].u2 - 1.0).abs() < 1e-9, "u2={}", hits[0].u2);

        let gpar = line((0.0, 5.0), (1.0, 0.0));
        assert!(intersect_curves(&g1 as &dyn Curve2d, &gpar as &dyn Curve2d, 1e-9).is_empty());
    }

    #[test]
    fn project_point_on_circle() {
        let c = circle((0.0, 0.0), 1.0);
        let r = project_point_on_curve_2d(&c as &dyn Curve2d, &GpPnt2d::new(0.0, 2.0), 1e-9).unwrap();
        assert!((r.distance - 1.0).abs() < 1e-9, "distance={}", r.distance);
        assert!((r.point.x() - 0.0).abs() < 1e-9 && (r.point.y() - 1.0).abs() < 1e-9, "point={:?}", r.point);
    }

    #[test]
    fn signed_area_unit_circle() {
        let c = circle((0.0, 0.0), 1.0);
        let area = curve2d_signed_area(&c as &dyn Curve2d, 0.0, 2.0 * std::f64::consts::PI, 1000);
        assert!((area - std::f64::consts::PI).abs() < 1e-9, "area={area}");
    }

    #[test]
    fn tangent_normal_and_bbox() {
        let c = circle((0.0, 0.0), 1.0);
        let t = tangent2d(&c as &dyn Curve2d, 0.0);
        assert!((t.x() - 0.0).abs() < 1e-12 && (t.y() - 1.0).abs() < 1e-12, "t={t:?}");
        let n = normal2d(&c as &dyn Curve2d, 0.0);
        assert!((n.x() + 1.0).abs() < 1e-12 && (n.y() - 0.0).abs() < 1e-12, "n={n:?}");

        let (lo, hi) = curve2d_bbox(&c as &dyn Curve2d, 256);
        assert!((lo.x() + 1.0).abs() < 1e-6 && (lo.y() + 1.0).abs() < 1e-6, "lo={lo:?}");
        assert!((hi.x() - 1.0).abs() < 1e-6 && (hi.y() - 1.0).abs() < 1e-6, "hi={hi:?}");
    }
}
