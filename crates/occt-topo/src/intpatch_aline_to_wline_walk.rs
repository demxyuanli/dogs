//! `IntPatch_ALineToWLine::MakeWLine` outer `while` + inner sampling
//! (`IntPatch_ALineToWLine.cxx:458-971`).

use occt_core::gp::GpPnt;
use occt_core::precision::{APPROXIMATION, CONFUSION, PCONFUSION, RESOLUTION};
use occt_geom::Surface;

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::geom_int::surface_parameters;
use crate::geom_int::ALine;
use crate::int_tools_wline::{u_resolution, v_resolution, PatchPoint, PntOn2S, WLine};

use crate::intpatch::special_points::{
    adjust_point_and_vertex, continue_after_special_point, is_pole_or_seam, SpecPntType,
};
use super::{section_radius, surface_periods, ALineToWLine};

fn add_point_into_line(
    points: &mut Vec<PntOn2S>,
    periods: &[f64; 4],
    p: &mut PntOn2S,
) {
    add_point_into_line_vertex(points, periods, p, None);
}

/// `AddPointIntoLine(theLine, theArrPeriods, thePoint, theVertex)`
/// (`IntPatch_ALineToWLine.cxx:30-48`) and its wrapper `AddVertexPoint`
/// (`cxx:55-61`): when a vertex is passed, `AdjustPointAndVertex` also rewrites
/// that vertex's parameters, which the caller then stores in the WLine.
fn add_point_into_line_vertex(
    points: &mut Vec<PntOn2S>,
    periods: &[f64; 4],
    p: &mut PntOn2S,
    vertex: Option<&mut PatchPoint>,
) {
    if let Some(last) = points.last() {
        let last = *last;
        if p.is_same(&last, CONFUSION, -1.0) {
            return;
        }
        adjust_point_and_vertex(&last, periods, p, vertex);
    }
    points.push(*p);
}

/// `IntPatch_ALineToWLine::CorrectEndPoint`
/// (`IntPatch_ALineToWLine.cxx:254-319`): when the end point of the line sits
/// on a cone apex / sphere pole, its U on that quadric is replaced by the U
/// linearly extrapolated from the two neighboring points.
///
/// `index` is 1-based, as in the C++ (`theLine->Value(theIndex)`).
fn correct_end_point(
    s1: &dyn Surface,
    s2: &dyn Surface,
    points: &mut [PntOn2S],
    index: usize,
) {
    const A_TOL: f64 = 1.0e-5;
    const A_SQ_TOL: f64 = 1.0e-10;

    // Perform linear extrapolation from two previous points
    // (`cxx:261-271`).
    let (ind_first, ind_second) = if index == 1 {
        (3, 2)
    } else {
        (index - 2, index - 1)
    };
    let pnt_on2s = points[index - 1];

    for ii in 1..=2usize {
        let is_on_first = ii == 1;
        let quad = if is_on_first { s1 } else { s2 };

        // `cxx:278-300`: the end point has to be the cone apex or the sphere
        // pole on this quadric.
        match classify_surface(quad) {
            SurfaceKind::Cone => {
                let an_apex = quad.d0(0.0, 0.0);
                if an_apex.square_distance(&pnt_on2s.p) > A_SQ_TOL {
                    continue;
                }
            }
            SurfaceKind::Sphere => {
                let (_, v) = if is_on_first {
                    (pnt_on2s.u1, pnt_on2s.v1)
                } else {
                    (pnt_on2s.u2, pnt_on2s.v2)
                };
                let a_pole = std::f64::consts::FRAC_PI_2;
                if (v - a_pole).abs() > A_TOL && (v + a_pole).abs() > A_TOL {
                    continue;
                }
            }
            _ => continue,
        }

        // `cxx:302-317`: `gp_Dir2d(gp_Vec2d(PrevPrevP2d, PrevP2d))`; a null
        // vector raises `Standard_ConstructionError` in `gp_Dir2d`, so it is
        // skipped instead.
        let (a_x0, a_y0) = uv_of(&points[ind_first - 1], is_on_first);
        let (a_x1, a_y1) = uv_of(&points[ind_second - 1], is_on_first);
        let (a_dx, a_dy) = (a_x1 - a_x0, a_y1 - a_y0);
        let a_mag = a_dx.hypot(a_dy);
        if a_mag < RESOLUTION {
            continue;
        }
        let (a_dir_x, a_dir_y) = (a_dx / a_mag, a_dy / a_mag);
        if a_dir_y.abs() < RESOLUTION {
            continue;
        }
        let (_, a_y_end) = uv_of(&pnt_on2s, is_on_first);
        let a_new_x_end = a_dir_x / a_dir_y * (a_y_end - a_y0) + a_x0;
        set_uv(&mut points[index - 1], is_on_first, a_new_x_end);
    }
}

fn uv_of(p: &PntOn2S, on_first: bool) -> (f64, f64) {
    if on_first {
        (p.u1, p.v1)
    } else {
        (p.u2, p.v2)
    }
}

fn set_uv(p: &mut PntOn2S, on_first: bool, u: f64) {
    if on_first {
        p.u1 = u;
    } else {
        p.u2 = u;
    }
}

fn sample_aline_point(
    aline: &ALine,
    s1: &dyn Surface,
    s2: &dyn Surface,
    t: f64,
) -> (bool, PntOn2S, f64) {
    let (p3d, tg) = aline.curve.d1(t);
    let valid = section_radius(s1, s2, &p3d) >= 5.0e-6;
    let tg_mag = tg.magnitude();
    let Some((u1, v1)) = surface_parameters(s1, &p3d) else {
        return (
            false,
            PntOn2S {
                p: p3d,
                u1: 0.0,
                v1: 0.0,
                u2: 0.0,
                v2: 0.0,
            },
            tg_mag,
        );
    };
    let Some((u2, v2)) = surface_parameters(s2, &p3d) else {
        return (
            false,
            PntOn2S {
                p: p3d,
                u1,
                v1,
                u2: 0.0,
                v2: 0.0,
            },
            tg_mag,
        );
    };
    (
        valid,
        PntOn2S {
            p: p3d,
            u1,
            v1,
            u2,
            v2,
        },
        tg_mag,
    )
}

fn tol2d_for_spec(sp: SpecPntType, s1: &dyn Surface, s2: &dyn Surface, tol3d: f64) -> f64 {
    let u_res = u_resolution(s1, tol3d).max(u_resolution(s2, tol3d));
    let v_res = v_resolution(s1, tol3d).max(v_resolution(s2, tol3d));
    match sp {
        SpecPntType::Pole => -1.0,
        SpecPntType::SeamV => v_res,
        SpecPntType::SeamUv => u_res.max(v_res),
        _ => u_res,
    }
}

fn mark_coincident_vertices(
    aline: &ALine,
    vertex_params: &[f64],
    has_checked: &mut [bool],
    seq_vertex: &mut Vec<PatchPoint>,
    cur_vert_param: f64,
    cur_vert: &PatchPoint,
    vert_p_on_line: f64,
    l: f64,
    tol3d: f64,
) {
    let sq_tol = (2.0 * tol3d + CONFUSION).powi(2);
    let p1 = aline.value(cur_vert_param);
    let mut found = false;
    for (i, &param) in vertex_params.iter().enumerate() {
        if has_checked[i] {
            continue;
        }
        let p2 = aline.value(param);
        if p1.square_distance(&p2) >= sq_tol {
            if found {
                break;
            }
            continue;
        }
        let mut lv = aline.vertex((i + 1) as i32).clone();
        lv.p = cur_vert.p;
        lv.u1 = cur_vert.u1;
        lv.v1 = cur_vert.v1;
        lv.u2 = cur_vert.u2;
        lv.v2 = cur_vert.v2;
        lv.tolerance = cur_vert.tolerance;
        if (param - l).abs() <= PCONFUSION {
            lv.param_on_line = -1.0;
        } else {
            lv.param_on_line = vert_p_on_line;
        }
        seq_vertex.push(lv);
        has_checked[i] = true;
        found = true;
    }
}

/// `Standard_Real.hxx:242-246`: `Epsilon(theValue)` is the distance from
/// `theValue` to the next representable double away from zero.
fn epsilon_of(v: f64) -> f64 {
    let bits = v.to_bits();
    let next = f64::from_bits(bits + 1);
    if v >= 0.0 {
        next - v
    } else {
        v - next
    }
}

pub(super) fn make_wline_range_walk(
    ctx: &ALineToWLine<'_>,
    aline: &ALine,
    f: f64,
    l: f64,
) -> Vec<WLine> {
    let nb_vert = aline.nb_vertex() as usize;
    if nb_vert == 0 {
        return Vec::new();
    }
    // `cxx:417`: `aTol = 2.0 * myTol3D + Precision::Confusion()`.
    let a_tol = 2.0 * ctx.tol3d + CONFUSION;
    let prm_tol = (1.0e-4 * (l - f)).max(PCONFUSION);
    // `cxx:396-413`: vertices that mark the same point share one tolerance.
    // OCCT writes it back into the ALine; the port keeps the unified values
    // locally and uses them wherever the C++ re-reads `Vertex(i)`.
    let mut vertex_tolerances: Vec<f64> = (1..=aline.nb_vertex())
        .map(|i| aline.vertex(i).tolerance)
        .collect();
    for i in 0..nb_vert.saturating_sub(1) {
        let a_cur_toler = vertex_tolerances[i];
        let cur_pt = aline.vertex((i + 1) as i32).pnt_on_2s();
        for j in i + 1..nb_vert {
            let new_pt = aline.vertex((j + 1) as i32).pnt_on_2s();
            let a_toler = vertex_tolerances[j];
            let a_sum_tol = a_cur_toler + a_toler;
            if cur_pt.is_same(&new_pt, a_sum_tol, -1.0) {
                vertex_tolerances[i] = a_sum_tol;
                vertex_tolerances[j] = a_sum_tol;
            }
        }
    }
    let mut vertex_params = Vec::with_capacity(nb_vert);
    for i in 1..=aline.nb_vertex() {
        vertex_params.push(aline.vertex(i).param_on_line);
    }
    let mut has_checked = vec![false; nb_vert];
    let periods = surface_periods(ctx.s1, ctx.s2);
    let mut out = Vec::new();
    let mut a_parameter = f;
    let nb_pts = ctx.nb_points.max(3);

    while a_parameter < l {
        let mut step = (l - a_parameter) / (nb_pts - 1) as f64;
        // `cxx:451-454`: `if (aStep < Epsilon(theLPar)) break;`.
        if step < epsilon_of(l) {
            break;
        }
        let mut is_step_reduced = false;
        let mut l_par_seg = l;
        for (i, &vp) in vertex_params.iter().enumerate() {
            if has_checked[i] {
                continue;
            }
            l_par_seg = vp;
            if (l_par_seg - a_parameter).abs() < prm_tol {
                continue;
            }
            break;
        }
        if (step - (l_par_seg - a_parameter)).abs() > prm_tol
            && (l_par_seg - a_parameter).abs() > prm_tol
        {
            step = ((l_par_seg - a_parameter) / 5.0).max(1.0e-5);
            is_step_reduced = true;
        }

        let mut points: Vec<PntOn2S> = Vec::new();
        let mut seq_vertex: Vec<PatchPoint> = Vec::new();
        let mut pre_point_exist = SpecPntType::None;
        // `cxx:483-484`.
        let mut is_first_degenerated = false;
        let mut is_last_degenerated = false;
        // `cxx:488`: `aStepMin = 0.1 * aStep, aStepMax = 10.0 * aStep`.
        let mut step_min = 0.1 * step;
        let mut step_max = 10.0 * step;
        let mut prev_l_point = PntOn2S {
            p: GpPnt::default(),
            u1: 0.0,
            v1: 0.0,
            u2: 0.0,
            v2: 0.0,
        };
        let mut prev_param = a_parameter;
        let mut singular_surface_id = 0i32;

        let mut is_last = false;
        loop {
            let mut t_sample = a_parameter;
            if l <= a_parameter {
                is_last = true;
                if pre_point_exist != SpecPntType::None {
                    break;
                }
                // `cxx:501`: `aParameter = theLPar;`.
                a_parameter = l;
                t_sample = a_parameter;
            }

            let (is_valid, mut p_on2s, tg_mag) =
                sample_aline_point(aline, ctx.s1, ctx.s2, t_sample);

            if !is_valid && is_last_degenerated {
                // `cxx:519-523`: the current last point is wrong.
                points.pop();
            }

            if pre_point_exist != SpecPntType::None {
                let tol2d = tol2d_for_spec(pre_point_exist, ctx.s1, ctx.s2, ctx.tol3d);
                let mut rpt = p_on2s;
                if pre_point_exist == SpecPntType::Pole {
                    let mut prt = 0.5 * (prev_param + l);
                    for &vpar in &vertex_params {
                        if vpar <= prev_param {
                            continue;
                        }
                        if (vpar - prev_param).abs() < prm_tol {
                            let p3 = aline.value(vpar);
                            if p_on2s.p.square_distance(&p3) < CONFUSION * CONFUSION {
                                continue;
                            }
                        }
                        prt = 0.5 * (vpar + prev_param);
                        break;
                    }
                    let (ok, mid, _) = sample_aline_point(aline, ctx.s1, ctx.s2, prt);
                    if ok {
                        rpt = mid;
                    }
                    if p_on2s.is_same(
                        &prev_l_point,
                        APPROXIMATION.max(a_tol),
                        -1.0,
                    ) {
                        if singular_surface_id == 1 {
                            p_on2s.u1 = rpt.u2;
                            p_on2s.v1 = rpt.v2;
                        } else if singular_surface_id == 2 {
                            p_on2s.u2 = rpt.u1;
                            p_on2s.v2 = rpt.v1;
                        }
                    }
                }
                // `cxx:598-606`: `ContinueAfterSpecialPoint(..., aPrevLPoint)`
                // adjusts the previous line point, not the reference point.
                let mut cont_pt = prev_l_point;
                if continue_after_special_point(
                    ctx.s1,
                    ctx.s2,
                    &rpt,
                    pre_point_exist,
                    tol2d,
                    &mut cont_pt,
                    false,
                ) {
                    add_point_into_line(&mut points, &periods, &mut cont_pt);
                    prev_l_point = cont_pt;
                } else if t_sample == l {
                    break;
                } else if a_parameter + step < l {
                    let (ok_n, p_next, _) =
                        sample_aline_point(aline, ctx.s1, ctx.s2, a_parameter + step);
                    if ok_n {
                        let du2 = (p_next.u2 - rpt.u2).powi(2) + (p_next.v2 - rpt.v2).powi(2);
                        let du1 = (p_next.u1 - rpt.u1).powi(2) + (p_next.v1 - rpt.v1).powi(2);
                        let pi_sq = std::f64::consts::PI * std::f64::consts::PI;
                        if du2 > pi_sq || du1 > pi_sq {
                            prev_l_point = rpt;
                            prev_param = a_parameter;
                            a_parameter += step;
                            if is_last {
                                break;
                            }
                            continue;
                        }
                        let _ = p_next;
                    }
                }
            }

            pre_point_exist = SpecPntType::None;
            let mut vertex_number = None;
            for (i, &vpar) in vertex_params.iter().enumerate() {
                if has_checked[i] {
                    continue;
                }
                let vp = aline.vertex((i + 1) as i32);
                if ((prev_param < vpar) && (vpar <= a_parameter))
                    || ((prev_param - a_parameter).abs() <= PCONFUSION
                        && (vpar - a_parameter).abs() <= PCONFUSION)
                    || (p_on2s.is_same(&vp.pnt_on_2s(), vertex_tolerances[i], -1.0)
                        && (vp.param_on_line - a_parameter).abs() < prm_tol)
                {
                    vertex_number = Some(i);
                    break;
                }
            }
            prev_param = a_parameter;

            if vertex_number.is_none() {
                if is_valid {
                    if !is_step_reduced {
                        // `cxx:665-681`.
                        let _ = ctx.step_computing(
                            aline,
                            &p_on2s,
                            l_par_seg,
                            a_parameter,
                            tg_mag,
                            step_min,
                            step_max,
                            ctx.tol3d,
                            &mut step,
                        );
                    }
                    add_point_into_line(&mut points, &periods, &mut p_on2s);
                    prev_l_point = p_on2s;
                } else {
                    // `cxx:686-705`: add the point with the "to be corrected
                    // later" status.
                    let mut to_add = false;
                    if points.is_empty() {
                        is_first_degenerated = true;
                        to_add = true;
                    } else if points.len() > 1 {
                        is_last_degenerated = true;
                        to_add = true;
                    }
                    if to_add {
                        add_point_into_line(&mut points, &periods, &mut p_on2s);
                        prev_l_point = p_on2s;
                    }
                }
                if is_last {
                    break;
                }
                a_parameter += step;
                continue;
            }

            let vi = vertex_number.unwrap();
            let mut vtx = aline.vertex((vi + 1) as i32).clone();
            vtx.tolerance = vertex_tolerances[vi];
            let nb_points_prev = points.len();
            let mut new_vertex_param = (nb_points_prev + 1) as f64;

            let pref_iso = if points.is_empty() {
                let mut iso = vp_to_pnt(&vtx);
                for j in vi + 1..nb_vert {
                    let vpar = vertex_params[j];
                    if (vpar - vertex_params[vi]) > PCONFUSION {
                        let prm = 0.5 * (vpar + vertex_params[vi]);
                        let (_, mid, _) = sample_aline_point(aline, ctx.s1, ctx.s2, prm);
                        iso = mid;
                        break;
                    }
                }
                iso
            } else {
                *points.last().unwrap()
            };

            let (sp, sing, seam_p) =
                is_pole_or_seam(ctx.s1, ctx.s2, &pref_iso, &vtx, a_tol);
            singular_surface_id = sing;
            pre_point_exist = sp;
            let cur_vert_param = vtx.param_on_line;

            if pre_point_exist == SpecPntType::Pole
                || pre_point_exist == SpecPntType::PoleSeamU
            {
                // `cxx:746-756`: the pole status also asks for the end point
                // correction.
                if points.len() == 1 {
                    is_first_degenerated = true;
                } else {
                    is_last_degenerated = true;
                }
            }

            if pre_point_exist != SpecPntType::None {
                if nb_points_prev == points.len() {
                    new_vertex_param = nb_points_prev as f64;
                }
                if let Some(mut p) = seam_p {
                    add_point_into_line(&mut points, &periods, &mut p);
                }
                prev_param = a_parameter;
                a_parameter = cur_vert_param;
            } else if is_valid {
                let mut p = p_on2s;
                if vtx.tolerance > a_tol {
                    add_point_into_line(&mut points, &periods, &mut p);
                } else {
                    let mut pv = vp_to_pnt(&vtx);
                    // `cxx:787-790`: `AddVertexPoint`;
                    // `AdjustPointAndVertex` also rewrites the vertex's
                    // parameters, and `cxx:793` reads them back from `aVtx`.
                    add_point_into_line_vertex(
                        &mut points,
                        &periods,
                        &mut pv,
                        Some(&mut vtx),
                    );
                }
            } else {
                if is_last {
                    break;
                }
                a_parameter += step;
                continue;
            }

            if let Some(last) = points.last() {
                // `cxx:786`: `aPrevLPoint = aPOn2S = aLinOn2S->Value(...)`; the
                // local `aPOn2S` is re-sampled at the top of the next
                // iteration, so only the previous point carries over.
                prev_l_point = *last;
            }

            mark_coincident_vertices(
                aline,
                &vertex_params,
                &mut has_checked,
                &mut seq_vertex,
                cur_vert_param,
                &vtx,
                new_vertex_param,
                l,
                ctx.tol3d,
            );
            has_checked[vi] = true;

            if pre_point_exist != SpecPntType::None && points.len() > 1 {
                break;
            }
            if is_step_reduced {
                // `cxx:838-871`.
                is_step_reduced = false;
                step = (l - a_parameter) / (nb_pts - 1) as f64;
                if step < epsilon_of(l) {
                    break;
                }
                let mut a_l_par = l;
                for (i, &vp) in vertex_params.iter().enumerate() {
                    if has_checked[i] {
                        continue;
                    }
                    a_l_par = vp;
                    if (a_l_par - a_parameter).abs() < prm_tol {
                        continue;
                    }
                    break;
                }
                if (step - (a_l_par - a_parameter) > prm_tol)
                    && ((a_l_par - a_parameter).abs() > prm_tol)
                {
                    step = ((a_l_par - a_parameter) / 5.0).max(1.0e-5);
                    is_step_reduced = true;
                }
                step_min = 0.1 * step;
                step_max = 10.0 * step;
            }
            if is_last {
                break;
            }
            a_parameter += step;
        }

        if points.len() < 2 {
            a_parameter += step;
            continue;
        }
        // `cxx:880-890`: correct the first and the last points if needed.
        if points.len() >= 3 {
            if is_first_degenerated {
                correct_end_point(ctx.s1, ctx.s2, &mut points, 1);
            }
            if is_last_degenerated {
                let a_nb_points = points.len();
                correct_end_point(ctx.s1, ctx.s2, &mut points, a_nb_points);
            }
        }
        for sv in &mut seq_vertex {
            if sv.param_on_line < 0.0 {
                sv.param_on_line = points.len() as f64;
            }
        }
        if let Some(wl) = ctx.build_wline_from_points(aline, points, &seq_vertex) {
            out.push(wl);
        }
        if a_parameter >= l - prm_tol {
            break;
        }
    }
    out
}

fn vp_to_pnt(v: &PatchPoint) -> PntOn2S {
    PntOn2S {
        p: GpPnt::new(v.p.x(), v.p.y(), v.p.z()),
        u1: v.u1,
        v1: v.v1,
        u2: v.u2,
        v2: v.v2,
    }
}