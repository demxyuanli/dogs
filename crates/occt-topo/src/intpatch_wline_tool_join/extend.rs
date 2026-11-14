//! `ExtendTwoWLines` and the four endpoint-extend helpers.
//! Source: `IntPatch_WLineTool.cxx` ~1126-1454, 1874-2153.

use occt_core::bnd::BndBox2d;
use occt_core::gp::{GpPnt, GpVec};
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::Surface;

use crate::geom_int::GeomIntLine;
use crate::int_tools_wline::{PntOn2S, WLine};
use crate::intpatch::special_points::adjust_point_and_vertex;

use super::helpers::{
    check_arguments_to_extend, empty_pon2s, extend_first, extend_last, is_need_skip_wl,
    WlsConnection, WT_DIS_FIRST_FIRST, WT_DIS_FIRST_LAST, WT_DIS_LAST_FIRST, WT_DIS_LAST_LAST,
    WT_EN_ALL,
};
pub(super) fn extend_two_wl_first_first(
    s1: &dyn Surface,
    s2: &dyn Surface,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
    check_result: &mut u32,
    has_been_joined: &mut bool,
) {
    let mut a_pon2s = empty_pon2s();
    let check_res = check_arguments_to_extend(
        s1, s2, pt_wl1, pt_wl2, &mut a_pon2s, vec1, vec2, vec3, box_s1, box_s2, toler3d, periods,
    );
    if check_res != WlsConnection::NotConnected {
        *check_result |= WT_DIS_FIRST_LAST | WT_DIS_LAST_FIRST;
    } else {
        return;
    }
    adjust_point_and_vertex(pt_wl1, periods, &mut a_pon2s, None);
    extend_first(wl1, &a_pon2s);
    adjust_point_and_vertex(pt_wl2, periods, &mut a_pon2s, None);
    extend_first(wl2, &a_pon2s);
    if *has_been_joined || check_res == WlsConnection::Singular {
        return;
    }
    if wl1.nb_vertex() > 0 {
        let prm = wl1.vertex(1).parameter_on_line();
        while wl1.nb_vertex() > 0 && wl1.vertex(1).parameter_on_line() == prm {
            wl1.remove_vertex(1);
        }
    }
    if wl2.nb_vertex() > 0 {
        let prm = wl2.vertex(1).parameter_on_line();
        while wl2.nb_vertex() > 0 && wl2.vertex(1).parameter_on_line() == prm {
            wl2.remove_vertex(1);
        }
    }
    let nb_pts = wl2.nb_pnts();
    for npt in 2..=nb_pts {
        let pt = *wl2.point(npt);
        wl1.insert_before(1, pt);
    }
    for nv in 1..=wl1.nb_vertex() {
        let cur = wl1.vertex(nv).parameter_on_line();
        wl1.vertex_mut(nv).set_parameter(nb_pts as f64 + cur - 1.0);
    }
    for nv in 1..=wl2.nb_vertex() {
        let mut vert = wl2.vertex(nv).clone();
        let cur = vert.parameter_on_line();
        vert.set_parameter(nb_pts as f64 - cur + 1.0);
        wl1.add_vertex(vert, true);
    }
    *has_been_joined = true;
}

pub(super) fn extend_two_wl_first_last(
    s1: &dyn Surface,
    s2: &dyn Surface,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
    check_result: &mut u32,
    has_been_joined: &mut bool,
) {
    let mut a_pon2s = empty_pon2s();
    let check_res = check_arguments_to_extend(
        s1, s2, pt_wl1, pt_wl2, &mut a_pon2s, vec1, vec2, vec3, box_s1, box_s2, toler3d, periods,
    );
    if check_res != WlsConnection::NotConnected {
        *check_result |= WT_DIS_LAST_LAST;
    } else {
        return;
    }
    adjust_point_and_vertex(pt_wl1, periods, &mut a_pon2s, None);
    extend_first(wl1, &a_pon2s);
    adjust_point_and_vertex(pt_wl2, periods, &mut a_pon2s, None);
    extend_last(wl2, &a_pon2s);
    if *has_been_joined || check_res == WlsConnection::Singular {
        return;
    }
    if wl1.nb_vertex() > 0 {
        let prm = wl1.vertex(1).parameter_on_line();
        while wl1.nb_vertex() > 0 && wl1.vertex(1).parameter_on_line() == prm {
            wl1.remove_vertex(1);
        }
    }
    if wl2.nb_vertex() > 0 {
        let last = wl2.nb_vertex();
        let prm = wl2.vertex(last).parameter_on_line();
        while wl2.nb_vertex() > 0 && wl2.vertex(wl2.nb_vertex()).parameter_on_line() == prm {
            let n = wl2.nb_vertex();
            wl2.remove_vertex(n);
        }
    }
    let nb_pts = wl2.nb_pnts();
    for npt in (1..=nb_pts - 1).rev() {
        let pt = *wl2.point(npt);
        wl1.insert_before(1, pt);
    }
    for nv in 1..=wl1.nb_vertex() {
        let cur = wl1.vertex(nv).parameter_on_line();
        wl1.vertex_mut(nv).set_parameter(nb_pts as f64 + cur - 1.0);
    }
    for nv in (1..=wl2.nb_vertex()).rev() {
        let vert = wl2.vertex(nv).clone();
        wl1.add_vertex(vert, true);
    }
    *has_been_joined = true;
}

pub(super) fn extend_two_wl_last_first(
    s1: &dyn Surface,
    s2: &dyn Surface,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
    check_result: &mut u32,
    has_been_joined: &mut bool,
) {
    let mut a_pon2s = empty_pon2s();
    let check_res = check_arguments_to_extend(
        s1, s2, pt_wl1, pt_wl2, &mut a_pon2s, vec1, vec2, vec3, box_s1, box_s2, toler3d, periods,
    );
    if check_res != WlsConnection::NotConnected {
        *check_result |= WT_DIS_LAST_LAST;
    } else {
        return;
    }
    adjust_point_and_vertex(pt_wl1, periods, &mut a_pon2s, None);
    extend_last(wl1, &a_pon2s);
    adjust_point_and_vertex(pt_wl2, periods, &mut a_pon2s, None);
    extend_first(wl2, &a_pon2s);
    if *has_been_joined || check_res == WlsConnection::Singular {
        return;
    }
    if wl1.nb_vertex() > 0 {
        let prm = wl1.vertex(wl1.nb_vertex()).parameter_on_line();
        while wl1.nb_vertex() > 0 && wl1.vertex(wl1.nb_vertex()).parameter_on_line() == prm {
            let n = wl1.nb_vertex();
            wl1.remove_vertex(n);
        }
    }
    if wl2.nb_vertex() > 0 {
        let prm = wl2.vertex(1).parameter_on_line();
        while wl2.nb_vertex() > 0 && wl2.vertex(1).parameter_on_line() == prm {
            wl2.remove_vertex(1);
        }
    }
    let nb_pts = wl1.nb_pnts();
    for npt in 2..=wl2.nb_pnts() {
        let pt = *wl2.point(npt);
        wl1.add(pt);
    }
    for nv in 1..=wl2.nb_vertex() {
        let mut vert = wl2.vertex(nv).clone();
        let cur = vert.parameter_on_line();
        vert.set_parameter(nb_pts as f64 + cur - 1.0);
        wl1.add_vertex(vert, false);
    }
    *has_been_joined = true;
}

pub(super) fn extend_two_wl_last_last(
    s1: &dyn Surface,
    s2: &dyn Surface,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
    check_result: &mut u32,
    has_been_joined: &mut bool,
) {
    let mut a_pon2s = empty_pon2s();
    let check_res = check_arguments_to_extend(
        s1, s2, pt_wl1, pt_wl2, &mut a_pon2s, vec1, vec2, vec3, box_s1, box_s2, toler3d, periods,
    );
    if check_res != WlsConnection::NotConnected {
        *check_result |= WT_DIS_LAST_LAST;
    } else {
        return;
    }
    adjust_point_and_vertex(pt_wl1, periods, &mut a_pon2s, None);
    extend_last(wl1, &a_pon2s);
    adjust_point_and_vertex(pt_wl2, periods, &mut a_pon2s, None);
    extend_last(wl2, &a_pon2s);
    if *has_been_joined || check_res == WlsConnection::Singular {
        return;
    }
    if wl1.nb_vertex() > 0 {
        let prm = wl1.vertex(wl1.nb_vertex()).parameter_on_line();
        while wl1.nb_vertex() > 0 && wl1.vertex(wl1.nb_vertex()).parameter_on_line() == prm {
            let n = wl1.nb_vertex();
            wl1.remove_vertex(n);
        }
    }
    if wl2.nb_vertex() > 0 {
        let prm = wl2.vertex(wl2.nb_vertex()).parameter_on_line();
        while wl2.nb_vertex() > 0 && wl2.vertex(wl2.nb_vertex()).parameter_on_line() == prm {
            let n = wl2.nb_vertex();
            wl2.remove_vertex(n);
        }
    }
    let nb_pts = wl1.nb_pnts() + wl2.nb_pnts();
    for npt in (1..=wl2.nb_pnts() - 1).rev() {
        let pt = *wl2.point(npt);
        wl1.add(pt);
    }
    for nv in (1..=wl2.nb_vertex()).rev() {
        let mut vert = wl2.vertex(nv).clone();
        let cur = vert.parameter_on_line();
        vert.set_parameter(nb_pts as f64 - cur);
        wl1.add_vertex(vert, false);
    }
    *has_been_joined = true;
}

/// `IntPatch_WLineTool::ExtendTwoWLines` (`cxx:1874-2153`).
pub fn extend_two_wlines(
    slin: &mut Vec<GeomIntLine>,
    s1: &dyn Surface,
    s2: &dyn Surface,
    toler3d: f64,
    periods: &[f64; 4],
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    critical: &[GpPnt],
) {
    if slin.len() < 2 {
        return;
    }
    let mut n1 = 0usize;
    while n1 < slin.len() {
        let mut joined_counter = 0u32;
        // Snapshot / mutate through indices carefully.
        let need_continue = {
            let Some(wl1) = slin[n1].as_wline() else {
                n1 += 1;
                continue;
            };
            if wl1.nb_vertex() < 1 || wl1.nb_pnts() < 2 {
                true
            } else if wl1.vertex(1).parameter_on_line() != 1.0 {
                true
            } else if wl1.vertex(wl1.nb_vertex()).parameter_on_line() != wl1.nb_pnts() as f64 {
                true
            } else if is_need_skip_wl(wl1, box_s1, box_s2, periods) {
                true
            } else {
                false
            }
        };
        if need_continue {
            n1 += 1;
            continue;
        }

        let mut check_result = WT_EN_ALL;
        // First pass: disable flags from already-connected / critical points.
        {
            let wl1 = slin[n1].as_wline().unwrap();
            let nb1 = wl1.nb_pnts();
            let pnt_f1 = *wl1.point(1);
            let pnt_l1 = *wl1.point(nb1);
            for n2 in (n1 + 1)..slin.len() {
                let Some(wl2) = slin[n2].as_wline() else {
                    continue;
                };
                let pnt_f2 = *wl2.point(1);
                let pnt_l2 = *wl2.point(wl2.nb_pnts());
                if !pnt_f1.is_same(&pnt_f2, toler3d, PCONFUSION)
                    && !pnt_f1.is_same(&pnt_l2, toler3d, PCONFUSION)
                    && (pnt_f1.is_same(&pnt_f2, toler3d, -1.0)
                        || pnt_f1.is_same(&pnt_l2, toler3d, -1.0))
                {
                    check_result |= WT_DIS_FIRST_FIRST | WT_DIS_FIRST_LAST;
                }
                if !pnt_l1.is_same(&pnt_f2, toler3d, PCONFUSION)
                    && !pnt_l1.is_same(&pnt_l2, toler3d, PCONFUSION)
                    && (pnt_l1.is_same(&pnt_f2, toler3d, -1.0)
                        || pnt_l1.is_same(&pnt_l2, toler3d, -1.0))
                {
                    check_result |= WT_DIS_LAST_FIRST | WT_DIS_LAST_LAST;
                }
                for pt in critical {
                    if check_result & (WT_DIS_FIRST_FIRST | WT_DIS_FIRST_LAST) == 0
                        && pt.square_distance(&pnt_f1.p) < CONFUSION
                    {
                        check_result |= WT_DIS_FIRST_FIRST | WT_DIS_FIRST_LAST;
                    }
                    if check_result & (WT_DIS_LAST_FIRST | WT_DIS_LAST_LAST) == 0
                        && pt.square_distance(&pnt_l1.p) < CONFUSION
                    {
                        check_result |= WT_DIS_LAST_FIRST | WT_DIS_LAST_LAST;
                    }
                    if check_result & (WT_DIS_FIRST_FIRST | WT_DIS_LAST_FIRST) == 0
                        && pt.square_distance(&pnt_f2.p) < CONFUSION
                    {
                        check_result |= WT_DIS_FIRST_FIRST | WT_DIS_LAST_FIRST;
                    }
                    if check_result & (WT_DIS_FIRST_LAST | WT_DIS_LAST_LAST) == 0
                        && pt.square_distance(&pnt_l2.p) < CONFUSION
                    {
                        check_result |= WT_DIS_FIRST_LAST | WT_DIS_LAST_LAST;
                    }
                }
            }
        }

        if check_result
            == (WT_DIS_FIRST_FIRST | WT_DIS_FIRST_LAST | WT_DIS_LAST_FIRST | WT_DIS_LAST_LAST)
        {
            n1 += 1;
            continue;
        }

        let mut n2 = n1 + 1;
        while n2 < slin.len() {
            let skip = {
                let Some(wl2) = slin[n2].as_wline() else {
                    n2 += 1;
                    continue;
                };
                if wl2.nb_vertex() < 1 || wl2.nb_pnts() < 2 {
                    true
                } else if wl2.vertex(1).parameter_on_line() != 1.0 {
                    true
                } else if wl2.vertex(wl2.nb_vertex()).parameter_on_line() != wl2.nb_pnts() as f64
                {
                    true
                } else if is_need_skip_wl(wl2, box_s1, box_s2, periods) {
                    true
                } else {
                    false
                }
            };
            if skip {
                n2 += 1;
                continue;
            }

            // Split borrow: clone needed end points, then mutate both lines.
            let (pt_f1, pt_fp1, pt_l1, pt_lm1, pt_f2, pt_fp2, pt_l2, pt_lm2) = {
                let wl1 = slin[n1].as_wline().unwrap();
                let wl2 = slin[n2].as_wline().unwrap();
                let nb1 = wl1.nb_pnts();
                let nb2 = wl2.nb_pnts();
                (
                    *wl1.point(1),
                    *wl1.point(2),
                    *wl1.point(nb1),
                    *wl1.point(nb1 - 1),
                    *wl2.point(1),
                    *wl2.point(2),
                    *wl2.point(nb2),
                    *wl2.point(nb2 - 1),
                )
            };

            // Work on clones then write back to avoid double-mut borrow.
            let mut wl1 = slin[n1].as_wline().unwrap().clone();
            let mut wl2 = slin[n2].as_wline().unwrap().clone();
            let mut has_been_joined = false;

            if check_result & WT_DIS_FIRST_FIRST == 0 {
                // cxx:2055-2057
                let v1 = GpVec::from_pnts(&pt_f1.p, &pt_fp1.p);
                let v2 = GpVec::from_pnts(&pt_fp2.p, &pt_f2.p);
                let v3 = GpVec::from_pnts(&pt_f2.p, &pt_f1.p);
                extend_two_wl_first_first(
                    s1,
                    s2,
                    &mut wl1,
                    &mut wl2,
                    &pt_f1,
                    &pt_f2,
                    &v1,
                    &v2,
                    &v3,
                    box_s1,
                    box_s2,
                    toler3d,
                    periods,
                    &mut check_result,
                    &mut has_been_joined,
                );
            }
            if check_result & WT_DIS_FIRST_LAST == 0 {
                // cxx:2078-2080
                let v1 = GpVec::from_pnts(&pt_f1.p, &pt_fp1.p);
                let v2 = GpVec::from_pnts(&pt_lm2.p, &pt_l2.p);
                let v3 = GpVec::from_pnts(&pt_l2.p, &pt_f1.p);
                extend_two_wl_first_last(
                    s1,
                    s2,
                    &mut wl1,
                    &mut wl2,
                    &pt_f1,
                    &pt_l2,
                    &v1,
                    &v2,
                    &v3,
                    box_s1,
                    box_s2,
                    toler3d,
                    periods,
                    &mut check_result,
                    &mut has_been_joined,
                );
            }
            if check_result & WT_DIS_LAST_FIRST == 0 {
                // cxx:2101-2103
                let v1 = GpVec::from_pnts(&pt_lm1.p, &pt_l1.p);
                let v2 = GpVec::from_pnts(&pt_f2.p, &pt_fp2.p);
                let v3 = GpVec::from_pnts(&pt_l1.p, &pt_f2.p);
                extend_two_wl_last_first(
                    s1,
                    s2,
                    &mut wl1,
                    &mut wl2,
                    &pt_l1,
                    &pt_f2,
                    &v1,
                    &v2,
                    &v3,
                    box_s1,
                    box_s2,
                    toler3d,
                    periods,
                    &mut check_result,
                    &mut has_been_joined,
                );
            }
            if check_result & WT_DIS_LAST_LAST == 0 {
                // cxx:2124-2126
                let v1 = GpVec::from_pnts(&pt_lm1.p, &pt_l1.p);
                let v2 = GpVec::from_pnts(&pt_l2.p, &pt_lm2.p);
                let v3 = GpVec::from_pnts(&pt_l1.p, &pt_l2.p);
                extend_two_wl_last_last(
                    s1,
                    s2,
                    &mut wl1,
                    &mut wl2,
                    &pt_l1,
                    &pt_l2,
                    &v1,
                    &v2,
                    &v3,
                    box_s1,
                    box_s2,
                    toler3d,
                    periods,
                    &mut check_result,
                    &mut has_been_joined,
                );
            }

            *slin[n1].as_wline_mut().unwrap() = wl1;
            if has_been_joined {
                joined_counter += 1;
                slin.remove(n2);
            } else {
                *slin[n2].as_wline_mut().unwrap() = wl2;
                n2 += 1;
            }
        }

        if joined_counter > 0 {
            // OCCT: aNumOfLine1-- then for ++ keeps same line.
            continue;
        }
        n1 += 1;
    }
}
