//! `IntPatch_WLineTool::ComputePurgedWLine` / `JoinWLines` / `ExtendTwoWLines`.

use occt_core::gp::{GpPnt, GpPnt2d, GpVec, GpVec2d};
use occt_core::precision::{Precision, APPROXIMATION, CONFUSION};
use occt_geom::Surface;

use crate::brep_surface::is_plane_type;
use crate::fclass2d::FaceState;
use crate::geom_int::TopolTool;
use crate::int_tools_wline::{u_resolution, v_resolution, WLine};

const MIN_NB_BAD_DISTR: i32 = 15;
const NB_SINGLE_BEZIER: i32 = 30;

#[path = "intpatch_wline_tool_join/mod.rs"]
mod join;
pub use join::{extend_two_wlines, join_wlines};
/// `IntPatch_PointLine::CurvatureRadiusOfIntersLine`, needed by
/// `IntPatch_ALineToWLine::StepComputing` (`IntPatch_ALineToWLine.cxx:1029`).
pub(crate) use join::curvature_radius_of_inters_line;

/// `IntPatch_WLineTool::ComputePurgedWLine`.
pub fn compute_purged_wline(
    wl: &WLine,
    s1: &dyn Surface,
    s2: &dyn Surface,
    d1: &TopolTool,
    d2: &TopolTool,
) -> Option<WLine> {
    let nb = wl.nb_pnts();
    if nb == 2 {
        let p1 = wl.point(1).p;
        let p2 = wl.point(2).p;
        if p1.is_equal(&p2) {
            return None;
        }
    }
    let mut local = clone_wline(wl);
    delete_equal_points(&mut local);
    if local.nb_pnts() < 2 {
        return None;
    }
    local = delete_outer_points(&local, s1, s2, d1, d2);
    if local.nb_pnts() < 2 {
        return None;
    }
    Some(delete_by_tube(&local, s1, s2))
}

fn clone_wline(wl: &WLine) -> WLine {
    let mut out = WLine::new();
    out.set_creating_way(wl.creating_way());
    for i in 1..=wl.nb_pnts() {
        out.add(*wl.point(i));
    }
    out.vertices = wl.vertices.clone();
    out.has_first_point = wl.has_first_point;
    out.has_last_point = wl.has_last_point;
    out
}

fn delete_equal_points(wl: &mut WLine) {
    let mut i = 1i32;
    while i <= wl.nb_pnts() {
        let start = i + 1;
        let mut end = i + 5;
        let nb = wl.nb_pnts();
        if end > nb {
            end = nb;
        }
        if start > nb || end <= 1 {
            i += 1;
            continue;
        }
        let mut k = start;
        while k <= end {
            if i != k {
                let p1 = *wl.point(i);
                let p2 = *wl.point(k);
                let uv = [
                    p1.u1, p1.v1, p1.u2, p1.v2, p2.u1, p2.v1, p2.u2, p2.v2,
                ];
                let mut max_val = uv[0].abs();
                for x in &uv[1..] {
                    max_val = max_val.max(x.abs());
                }
                if p1.p.is_equal(&p2.p)
                    || (p1.u1 - p2.u1).abs() + (p1.v1 - p2.v1).abs() < 1.0e-16 * max_val
                    || (p1.u2 - p2.u2).abs() + (p1.v2 - p2.v2).abs() < 1.0e-16 * max_val
                {
                    // `cxx:1544-1560`: every vertex of the line that sits at or
                    // past the removed point moves back one index, then
                    // `aLineOn2S->RemovePoint(k); anEndIndex--;`. Shrinking the
                    // window is what keeps `k` inside the point list.
                    for v in wl.vertices.iter_mut() {
                        if v.param_on_line >= k as f64 {
                            v.param_on_line -= 1.0;
                        }
                    }
                    wl.remove_point(k);
                    end -= 1;
                    continue;
                }
            }
            k += 1;
        }
        i += 1;
    }
}

fn delete_outer_points(
    wl: &WLine,
    s1: &dyn Surface,
    s2: &dyn Surface,
    d1: &TopolTool,
    d2: &TopolTool,
) -> WLine {
    if s1.is_u_periodic() || s1.is_v_periodic() || s2.is_u_periodic() || s2.is_v_periodic() {
        return clone_wline(wl);
    }
    let n = wl.nb_pnts();
    let mut drop = vec![false; n as usize];
    let mut first = 1i32;
    for i in 1..=n {
        let (x1, y1, x2, y2) = wl.point(i).parameters();
        let st1 = d1.classify(GpPnt2d::new(x1, y1), CONFUSION);
        let st2 = d2.classify(GpPnt2d::new(x2, y2), CONFUSION);
        if st1 == FaceState::Out || st2 == FaceState::Out {
            drop[(i - 1) as usize] = true;
        } else {
            first = i;
            break;
        }
    }
    if drop.iter().all(|d| *d) {
        return clone_wline(wl);
    }
    let mut last = n;
    for i in (1..=n).rev() {
        let (x1, y1, x2, y2) = wl.point(i).parameters();
        let st1 = d1.classify(GpPnt2d::new(x1, y1), CONFUSION);
        let st2 = d2.classify(GpPnt2d::new(x2, y2), CONFUSION);
        if st1 == FaceState::Out || st2 == FaceState::Out {
            drop[(i - 1) as usize] = true;
        } else {
            last = i;
            break;
        }
    }
    let mut out = WLine::new();
    out.set_creating_way(wl.creating_way());
    for i in first.max(1)..=last.min(n) {
        if !drop[(i - 1) as usize] {
            out.add(*wl.point(i));
        }
    }
    if out.nb_pnts() < 2 {
        return clone_wline(wl);
    }
    out.ensure_end_vertices();
    out
}

/// \IntPatch_WLineTool::DeleteByTube\ (\IntPatch_WLineTool.cxx:434-617\).
fn delete_by_tube(wl: &WLine, s1: &dyn Surface, s2: &dyn Surface) -> WLine {
    if wl.nb_pnts() <= 2 {
        return clone_wline(wl);
    }
    let n = wl.nb_pnts();
    // \FillPointsHash\ (\cxx:71-89\): 0 = keep, 1 = delete, -1 = vertex.
    let mut hash = vec![0i32; n as usize];
    for v in &wl.vertices {
        let idx = v.param_on_line as i32;
        if (1..=n).contains(&idx) {
            hash[(idx - 1) as usize] = -1;
        }
    }

    let mut u1 = [0.0f64; 3];
    let mut v1 = [0.0f64; 3];
    let mut u2 = [0.0f64; 3];
    let mut v2 = [0.0f64; 3];
    let p1 = wl.point(1);
    let p2 = wl.point(2);
    u1[0] = p1.u1;
    v1[0] = p1.v1;
    u1[1] = p2.u1;
    v1[1] = p2.v1;
    u2[0] = p1.u2;
    v2[0] = p1.v2;
    u2[1] = p2.u2;
    v2[1] = p2.v2;

    let mut base_2d_1 = GpPnt2d::new(u1[0], v1[0]);
    let mut base_2d_2 = GpPnt2d::new(u2[0], v2[0]);
    let mut base_2d_v1 = GpVec2d::new(u1[1] - u1[0], v1[1] - v1[0]);
    let mut base_2d_v2 = GpVec2d::new(u2[1] - u2[0], v2[1] - v2[0]);
    let mut base_3d = p1.p;
    let mut base_3d_v = GpVec::from_pnts(&p1.p, &p2.p);
    let mut prev_step = base_3d_v.square_magnitude();

    let base_tol = APPROXIMATION;
    let res1 = u_resolution(s1, base_tol).min(v_resolution(s1, base_tol));
    let res2 = u_resolution(s2, base_tol).min(v_resolution(s2, base_tol));
    let tol1 = res1 * res1;
    let tol2 = res2 * res2;
    let tol3d = base_tol * base_tol;
    let limit = 0.99 * 0.99;
    let max_sqr_ratio = 15.0 * 15.0;
    let plane_plane = is_plane_like(s1) && is_plane_like(s2);
    let mut nb_pnt = 0i32;

    for i in 3..=n {
        let mut delete_state = false;
        let cur = wl.point(i);
        u1[2] = cur.u1;
        v1[2] = cur.v1;
        u2[2] = cur.u2;
        v2[2] = cur.v2;
        let pnt_2d_1 = GpPnt2d::new(u1[2], v1[2]);
        let pnt_2d_2 = GpPnt2d::new(u2[2], v2[2]);
        let pnt_3d = cur.p;

        if hash[(i - 2) as usize] != -1
            && is_inside_2d(&base_2d_1, &base_2d_v1, &pnt_2d_1, tol1)
            && is_inside_2d(&base_2d_2, &base_2d_v2, &pnt_2d_2, tol2)
            && is_inside_3d(&base_3d, &base_3d_v, &pnt_3d, tol3d)
        {
            let ds1_0 = (u1[1] - u1[0]).hypot(v1[1] - v1[0]);
            let ds1_1 = (u1[2] - u1[1]).hypot(v1[2] - v1[1]);
            let ds2_0 = (u2[1] - u2[0]).hypot(v2[1] - v2[0]);
            let ds2_1 = (u2[2] - u2[1]).hypot(v2[2] - v2[1]);
            let sq1 = ds1_1 * ds1_1;
            let sq2 = ds2_1 * ds2_1;
            if sq1 < Precision::SQUARE_COMPUTATIONAL || sq2 < Precision::SQUARE_COMPUTATIONAL {
                continue;
            }
            let step_on_s1 = (ds1_0 * ds1_0) / sq1;
            let step_on_s2 = (ds2_0 * ds2_0) / sq2;
            if step_on_s1.min(step_on_s2) >= limit * step_on_s1.max(step_on_s2) {
                let curr_step = base_3d.square_distance(&pnt_3d);
                let mut sqr_ratio = 0.0;
                if !plane_plane {
                    sqr_ratio = if curr_step > Precision::SQUARE_COMPUTATIONAL {
                        prev_step / curr_step
                    } else {
                        max_sqr_ratio
                    };
                    if sqr_ratio < 1.0 {
                        sqr_ratio = 1.0 / sqr_ratio;
                    }
                }
                if sqr_ratio < max_sqr_ratio {
                    delete_state = true;
                    hash[(i - 2) as usize] = 1;
                    u1[1] = u1[2];
                    u2[1] = u2[2];
                    v1[1] = v1[2];
                    v2[1] = v2[2];
                }
            }
        }

        if !delete_state {
            u1[0] = u1[1];
            v1[0] = v1[1];
            u2[0] = u2[1];
            v2[0] = v2[1];
            u1[1] = u1[2];
            v1[1] = v1[2];
            u2[1] = u2[2];
            v2[1] = v2[2];
            base_2d_1 = GpPnt2d::new(u1[0], v1[0]);
            base_2d_2 = GpPnt2d::new(u2[0], v2[0]);
            base_2d_v1 = GpVec2d::new(u1[1] - u1[0], v1[1] - v1[0]);
            base_2d_v2 = GpVec2d::new(u2[1] - u2[0], v2[1] - v2[0]);
            let prev = wl.point(i - 1);
            base_3d = prev.p;
            base_3d_v = GpVec::from_pnts(&prev.p, &pnt_3d);
            prev_step = base_3d_v.square_magnitude();
            nb_pnt += 1;
        }
    }

    if hash[0] == -1 && hash.get(1) == Some(&-1) && nb_pnt <= 3 {
        hash[0] = 1;
    }
    if n >= 2
        && hash[(n - 2) as usize] == -1
        && hash[(n - 1) as usize] == -1
        && nb_pnt <= 3
    {
        hash[(n - 1) as usize] = 1;
    }
    if nb_pnt <= 2 {
        for h in &mut hash {
            if *h != -1 {
                *h = 1;
            }
        }
    }
    if nb_pnt + 2 > MIN_NB_BAD_DISTR && nb_pnt + 2 < NB_SINGLE_BEZIER {
        for an_idx in 1..=8 {
            let hash_idx = (an_idx * n / 9) as usize;
            if hash_idx < hash.len() && hash[hash_idx] != -1 {
                hash[hash_idx] = 0;
            }
        }
    }

    let mut out = WLine::new();
    out.set_creating_way(wl.creating_way());
    for i in 1..=n {
        if hash[(i - 1) as usize] != 1 {
            out.add(*wl.point(i));
        }
    }
    if out.nb_pnts() < 2 {
        return clone_wline(wl);
    }
    out.ensure_end_vertices();
    out
}

/// \IsSurfPlaneLike\ (\cxx:410-426\).
fn is_plane_like(s: &dyn Surface) -> bool {
    if is_plane_type(s) {
        return true;
    }
    s.bspline_knots_degrees()
        .is_some_and(|(_, _, du, dv)| du == 1 && dv == 1)
}

/// \IsInsideIn2d\ (\cxx:360-377\): infinite tube, no \[0,1]\ clamp.
fn is_inside_2d(base: &GpPnt2d, base_vec: &GpVec2d, next: &GpPnt2d, sq_max: f64) -> bool {
    let vec = GpVec2d::new(next.x() - base.x(), next.y() - base.y());
    let sq_mag = base_vec.square_magnitude();
    if sq_mag < Precision::SQUARE_COMPUTATIONAL {
        return false;
    }
    let cross = vec.crossed(base_vec);
    (cross * cross) / sq_mag <= sq_max
}

/// \IsInsideIn3d\ (\cxx:384-400\): infinite tube, no \[0,1]\ clamp.
fn is_inside_3d(base: &GpPnt, base_vec: &GpVec, next: &GpPnt, sq_max: f64) -> bool {
    let vec = GpVec::from_pnts(base, next);
    let sq_mag = base_vec.square_magnitude();
    if sq_mag < Precision::SQUARE_COMPUTATIONAL {
        return false;
    }
    vec.cross_square_magnitude(base_vec) / sq_mag <= sq_max
}
