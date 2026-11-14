//! 2D intersection picking for `FixGap2d`.

use occt_core::gp::GpPnt2d;
use occt_core::precision::PCONFUSION;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_int::Geom2dIntGInter;
use super::super::gaps::adjust_on_periodic2d;
pub(super) fn pick_intersection(
    inter: &Geom2dIntGInter,
    pc1: &dyn Curve2d,
    pc2: &dyn Curve2d,
    reversed1: bool,
    reversed2: bool,
    first1: f64,
    last1: f64,
    first2: f64,
    last2: f64,
    cfirst1: f64,
    clast2: f64,
    cpnt1: &GpPnt2d,
    cpnt2: &GpPnt2d,
    gap: f64,
) -> Option<(f64, f64)> {
    let mut index1 = 0i32;
    let mut index2 = 0i32;
    let mut flag1 = 0i32;
    let mut flag2 = 0i32;
    let mut pardist1 = -1.0_f64;
    let mut pardist2 = -1.0_f64;

    for i in 1..=inter.nb_points() {
        let ip = inter.point(i);
        let u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, ip.param_on_first());
        let u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, ip.param_on_second());
        let pardist = (cfirst1 - u1).abs();
        if pardist1 < 0.0 || pardist1 > pardist {
            index1 = i as i32;
            pardist1 = pardist;
            flag1 = 0;
        }
        let pardist = (clast2 - u2).abs();
        if pardist2 < 0.0 || pardist2 > pardist {
            index2 = i as i32;
            pardist2 = pardist;
            flag2 = 0;
        }
    }
    for i in 1..=inter.nb_segments() {
        let is = inter.segment(i);
        for j in 1..=2 {
            let has = if j == 1 {
                is.has_first_point()
            } else {
                is.has_last_point()
            };
            if !has {
                continue;
            }
            let ip = if j == 1 {
                *is.first_point()
            } else {
                *is.last_point()
            };
            let u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, ip.param_on_first());
            let u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, ip.param_on_second());
            let pardist = (cfirst1 - u1).abs();
            if pardist1 < 0.0 || pardist1 > pardist {
                flag1 = j;
                index1 = i as i32;
                pardist1 = pardist;
            }
            let pardist = (clast2 - u2).abs();
            if pardist2 < 0.0 || pardist2 > pardist {
                flag2 = j;
                index2 = i as i32;
                pardist2 = pardist;
            }
        }
    }
    if index1 == 0 && index2 == 0 {
        return None;
    }
    if index1 == 0 {
        index1 = index2;
        flag1 = flag2;
    }
    if index2 == 0 {
        index2 = index1;
        flag2 = flag1;
    }
    if index1 != index2 || flag1 != flag2 {
        let pt1 = point_from_inter(inter, index1, flag1);
        let pt2 = point_from_inter(inter, index2, flag2);
        let mpnt = GpPnt2d::new(
            (cpnt1.x() + cpnt2.x()) * 0.5,
            (cpnt1.y() + cpnt2.y()) * 0.5,
        );
        if pt2.distance(&mpnt) < pt1.distance(&mpnt) {
            index1 = index2;
            flag1 = flag2;
        }
    }
    let ip = point_ip_from_inter(inter, index1, flag1);
    let u1 = adjust_on_periodic2d(pc1, reversed1, first1, last1, ip.param_on_first());
    let u2 = adjust_on_periodic2d(pc2, !reversed2, first2, last2, ip.param_on_second());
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

fn point_from_inter(inter: &Geom2dIntGInter, index: i32, flag: i32) -> GpPnt2d {
    *point_ip_from_inter(inter, index, flag).value()
}

fn point_ip_from_inter(
    inter: &Geom2dIntGInter,
    index: i32,
    flag: i32,
) -> occt_core::intres2d::IntRes2dIntersectionPoint {
    if flag == 0 {
        inter.point(index as usize)
    } else {
        let is = inter.segment(index as usize);
        if flag == 1 {
            *is.first_point()
        } else {
            *is.last_point()
        }
    }
}

