//! Projection fallback for `FixGap2d`.

use std::sync::Arc;

use occt_core::gp::GpPnt2d;
use occt_core::precision::PCONFUSION;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_api_project_point_on_curve::ProjectPointOnCurve2d;

use super::super::gaps::adjust_on_periodic2d;
pub(super) fn project_gap2d(
    pc1: &dyn Curve2d,
    pc2: &dyn Curve2d,
    cpnt1: &GpPnt2d,
    cpnt2: &GpPnt2d,
    domfirst1: f64,
    domlast1: f64,
    domfirst2: f64,
    domlast2: f64,
    reversed1: bool,
    reversed2: bool,
    first1: f64,
    last1: f64,
    first2: f64,
    last2: f64,
    cfirst1: f64,
    clast1: f64,
    cfirst2: f64,
    clast2: f64,
    ipar1: f64,
    ipar2: f64,
    gap: f64,
) -> Option<(f64, f64)> {
    let c1: Arc<dyn Curve2d> = Arc::from(pc1.clone_dyn());
    let c2: Arc<dyn Curve2d> = Arc::from(pc2.clone_dyn());
    let mut u1 = ipar1;
    let mut u2 = ipar2;
    let mut ipnt1 = *cpnt1;
    let mut ipnt2 = *cpnt2;

    let proj1 = ProjectPointOnCurve2d::with_curve_range(cpnt2, &c1, domfirst1, domlast1);
    if proj1.nb_points() > 0 {
        let mut index = 1usize;
        let mut mindist = -1.0_f64;
        for i in 1..=proj1.nb_points() {
            let dist = cpnt2.distance(&proj1.point(i).unwrap_or(*cpnt2));
            if mindist < 0.0 || mindist > dist {
                index = i;
                mindist = dist;
            }
            if let Some(p) = proj1.point(index) {
                ipnt1 = p;
            }
            if let Some(u) = proj1.parameter(index) {
                u1 = u;
            }
        }
    }
    let proj2 = ProjectPointOnCurve2d::with_curve_range(cpnt1, &c2, domfirst2, domlast2);
    if proj2.nb_points() > 0 {
        let mut index = 1usize;
        let mut mindist = -1.0_f64;
        for i in 1..=proj2.nb_points() {
            let dist = cpnt1.distance(&proj2.point(i).unwrap_or(*cpnt1));
            if mindist < 0.0 || mindist > dist {
                index = i;
                mindist = dist;
            }
            if let Some(p) = proj2.point(index) {
                ipnt2 = p;
            }
            if let Some(u) = proj2.parameter(index) {
                u2 = u;
            }
        }
    }
    u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, u1);
    u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, u2);

    // cxx:1501-1504
    let special = (((reversed1 && u1 > clast1) || (!reversed1 && u1 < clast1))
        && ((reversed2 && u2 < cfirst2) || (!reversed2 && u2 > cfirst2)))
        || (((reversed1 && u1 < clast1) || (!reversed1 && u1 > clast1))
            && ((reversed2 && u2 > cfirst2) || (!reversed2 && u2 < cfirst2)));

    let (mut u1, mut u2) = if special {
        let mpnt = GpPnt2d::new(
            (cpnt1.x() + cpnt2.x()) * 0.5,
            (cpnt1.y() + cpnt2.y()) * 0.5,
        );
        let mut u1m = ipar1;
        let mut u2m = ipar2;
        let proj1 = ProjectPointOnCurve2d::with_curve_range(&mpnt, &c1, domfirst1, domlast1);
        if proj1.nb_points() > 0 {
            let mut index = 1usize;
            let mut mindist = -1.0_f64;
            for i in 1..=proj1.nb_points() {
                let dist = mpnt.distance(&proj1.point(i).unwrap_or(mpnt));
                if mindist < 0.0 || mindist > dist {
                    index = i;
                    mindist = dist;
                }
                if let Some(u) = proj1.parameter(index) {
                    u1m = u;
                }
            }
        }
        let proj2 = ProjectPointOnCurve2d::with_curve_range(&mpnt, &c2, domfirst2, domlast2);
        if proj2.nb_points() > 0 {
            let mut index = 1usize;
            let mut mindist = -1.0_f64;
            for i in 1..=proj2.nb_points() {
                let dist = mpnt.distance(&proj2.point(i).unwrap_or(mpnt));
                if mindist < 0.0 || mindist > dist {
                    index = i;
                    mindist = dist;
                }
                if let Some(u) = proj2.parameter(index) {
                    u2m = u;
                }
            }
        }
        (u1m, u2m)
    } else if cpnt1.distance(&ipnt2) < cpnt2.distance(&ipnt1) {
        (ipar1, u2)
    } else {
        (u1, ipar2)
    };

    u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, u1);
    u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, u2);
    let p1 = pc1.d0(u1);
    let p2 = pc2.d0(u2);
    if p1.distance(&p2) <= gap
        && (cfirst1 - u1).abs() > PCONFUSION
        && (clast2 - u2).abs() > PCONFUSION
        && (((u1 > first1) && (u1 < last1))
            || ((u2 > first2) && (u2 < last2))
            || (cpnt1.distance(&p1) <= gap)
            || (cpnt2.distance(&p2) <= gap))
    {
        Some((u1, u2))
    } else {
        None
    }
}
