//! ImpPrm `DecomposeResult` and `IsSeamOrPole`.
//! Source: `IntPatch_ImpPrmIntersection.cxx:85-177`, `2955-3035`, `3146-3730`.

use occt_core::gp::GpPnt;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::Surface;

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::geom_int::{GeomIntLine, TopolTool};
use crate::int_tools_wline::{u_resolution, v_resolution, PatchPoint, PntOn2S, WLine, WLineWay};
use crate::intpatch::impimp::ImplicitQuad;
use crate::intpatch_line::IntPatchLine;
use crate::intpatch::special_points::{
    add_cross_uv_iso_point, add_point_on_u_or_v_iso, add_singular_pole,
    continue_after_special_point, SpecPntType,
};
use crate::intsurf_transition::IntSurfTypeTrans;

use super::helpers::{
    add_vertices, adjust_line, detect_of_boundary_achievement, get_vertices, has_internals,
    insert_seam_vertices, put_int_vertices, search_vertices, to_smooth, verify_vertices,
};

/// `IsSeamOrPole` (`cxx:85-177`).
pub(crate) fn is_seam_or_pole(
    q_surf: &dyn Surface,
    line: &[PntOn2S],
    is_reversed: bool,
    ref_index: usize,
    tol3d: f64,
    delta_max: f64,
) -> SpecPntType {
    if ref_index < 1 || ref_index >= line.len() {
        return SpecPntType::None;
    }
    let a_p3d = line[ref_index].value();
    let (aq_ref, avq_ref, _ap_ref, _avp_ref) = if is_reversed {
        let (up, vp, uq, vq) = line[ref_index - 1].parameters();
        let _ = (up, vp);
        (uq, vq, up, vp)
    } else {
        let (uq, vq, up, vp) = line[ref_index - 1].parameters();
        let _ = (up, vp);
        (uq, vq, up, vp)
    };
    let (aq_next, avq_next) = if is_reversed {
        let (_up, _vp, uq, vq) = line[ref_index].parameters();
        (uq, vq)
    } else {
        let (uq, vq, _up, _vp) = line[ref_index].parameters();
        (uq, vq)
    };

    let kind = classify_surface(q_surf);
    if kind == SurfaceKind::Cone {
        if let Some(cone) = q_surf.gp_cone() {
            if cone.apex().square_distance(&a_p3d) < tol3d * tol3d {
                return SpecPntType::PoleSeamU;
            }
        }
    } else if kind == SurfaceKind::Sphere {
        let sq = tol3d * tol3d;
        let half = std::f64::consts::FRAC_PI_2;
        let p_n = q_surf.d0(0.0, half);
        if p_n.square_distance(&a_p3d) < sq {
            return SpecPntType::PoleSeamU;
        }
        let p_s = q_surf.d0(0.0, -half);
        if p_s.square_distance(&a_p3d) < sq {
            return SpecPntType::PoleSeamU;
        }
    }

    let a_delta_u = (aq_ref - aq_next).abs();
    if kind != SurfaceKind::Torus && a_delta_u < delta_max {
        return SpecPntType::None;
    }

    match kind {
        SurfaceKind::Cylinder => SpecPntType::SeamU,
        SurfaceKind::Torus => {
            let a_delta_v = (avq_ref - avq_next).abs();
            if a_delta_u >= delta_max && a_delta_v >= delta_max {
                SpecPntType::SeamUv
            } else if a_delta_u >= delta_max {
                SpecPntType::SeamU
            } else if a_delta_v >= delta_max {
                SpecPntType::SeamV
            } else {
                SpecPntType::None
            }
        }
        SurfaceKind::Sphere | SurfaceKind::Cone => SpecPntType::PoleSeamU,
        _ => SpecPntType::None,
    }
}

/// `MakeSplitWLine` (`cxx:2955-2998`).
fn make_split_wline(
    wline: &WLine,
    tang: bool,
    trans1: IntSurfTypeTrans,
    trans2: IntSurfTypeTrans,
    arc_tol: f64,
    par_first: i32,
    par_last: i32,
) -> WLine {
    let mut sline = Vec::new();
    for ip in par_first..=par_last {
        sline.push(*wline.point(ip));
    }
    let mut out = WLine::new();
    out.base = IntPatchLine::with_transitions(tang, trans1, trans2);
    out.points = sline;
    out.set_creating_way(WLineWay::ImpPrm);

    let p0 = out.points[0];
    let (uu1, vv1, uu2, vv2) = p0.parameters();
    let mut t_f = PatchPoint::new(p0.value(), 1.0, uu1, vv1, uu2, vv2);
    t_f.set_value(p0.value(), arc_tol, false);
    t_f.set_parameters(uu1, vv1, uu2, vv2);
    t_f.set_parameter(1.0);
    out.add_vertex(t_f, false);
    out.set_first_point(1);

    let last = *out.points.last().unwrap();
    let (uu1, vv1, uu2, vv2) = last.parameters();
    let mut t_l = PatchPoint::new(last.value(), out.points.len() as f64, uu1, vv1, uu2, vv2);
    t_l.set_value(last.value(), arc_tol, false);
    t_l.set_parameters(uu1, vv1, uu2, vv2);
    t_l.set_parameter(out.points.len() as f64);
    out.add_vertex(t_l, false);
    out.set_last_point(out.nb_vertex());
    out
}

/// `SplitOnSegments` (`cxx:3000-3035`).
fn split_on_segments(
    wline: &WLine,
    tang: bool,
    trans1: IntSurfTypeTrans,
    trans2: IntSurfTypeTrans,
    arc_tol: f64,
    segments: &mut Vec<GeomIntLine>,
) -> bool {
    segments.clear();
    let nbv = wline.nb_vertex();
    let mut result = false;
    if nbv > 3 {
        for iv in 1..nbv {
            let first_par = wline.vertex(iv).parameter_on_line() as i32;
            let last_par = wline.vertex(iv + 1).parameter_on_line() as i32;
            if (last_par - first_par) <= 1 {
                continue;
            }
            let split = make_split_wline(wline, tang, trans1, trans2, arc_tol, first_par, last_par);
            segments.push(GeomIntLine::Walking(split));
            result = true;
        }
    }
    result
}

fn line_vertices(line: &GeomIntLine) -> &[PatchPoint] {
    match line {
        GeomIntLine::Walking(w) => &w.vertices,
        GeomIntLine::Restriction(r) => &r.vertices,
        _ => &[],
    }
}

fn line_points(line: &GeomIntLine) -> &[PntOn2S] {
    match line {
        GeomIntLine::Walking(w) => &w.points,
        GeomIntLine::Restriction(r) => &r.points,
        _ => &[],
    }
}

fn line_transitions(line: &GeomIntLine) -> (IntSurfTypeTrans, IntSurfTypeTrans) {
    match line {
        GeomIntLine::Walking(w) => (w.base.transition_on_s1(), w.base.transition_on_s2()),
        GeomIntLine::Restriction(r) => (r.base.transition_on_s1(), r.base.transition_on_s2()),
        _ => (IntSurfTypeTrans::Undecided, IntSurfTypeTrans::Undecided),
    }
}

/// `DecomposeResult` (`cxx:3146-3730`).
pub(crate) fn decompose_result(
    the_line: &GeomIntLine,
    is_reversed: bool,
    quad: &ImplicitQuad,
    p_domain: &TopolTool,
    q_surf: &dyn Surface,
    p_surf: &dyn Surface,
    arc_tol: f64,
    tol_tang: f64,
    the_lines: &mut Vec<GeomIntLine>,
) -> bool {
    if let GeomIntLine::Restriction(rl) = the_line {
        if rl.uv_arc.is_none() {
            return false;
        }
    }

    let a_delta_umax = std::f64::consts::FRAC_PI_2;
    const A_TOL3D: f64 = 1.0e-10;
    let a_tol2d = PCONFUSION;
    let a_tol2ds = PCONFUSION;

    let a_s_line = line_points(the_line);
    if a_s_line.len() <= 2 {
        return false;
    }

    let mut a_v_line = get_vertices(line_vertices(the_line), A_TOL3D, a_tol2d);
    let mut a_ss_line: Vec<PntOn2S> = a_s_line.to_vec();
    if a_ss_line.len() <= 1 {
        return false;
    }

    adjust_line(&mut a_ss_line, is_reversed, q_surf, a_tol2d);

    if matches!(the_line, GeomIntLine::Walking(_)) {
        let mut is_inserted = true;
        while is_inserted {
            let nb = a_ss_line.len();
            let mut p_types = vec![0i32; nb + 1];
            search_vertices(&a_ss_line, &a_v_line, &mut p_types);
            is_inserted =
                insert_seam_vertices(&mut a_ss_line, is_reversed, &mut a_v_line, &p_types, a_tol2d);
        }
    }

    let a_l_index = a_ss_line.len();
    let mut a_f_index = 1usize;
    let mut a_b_index = 0usize;
    let mut fl_next_line = true;
    let mut has_been_decomposed = false;
    let mut a_pre_point_exist = SpecPntType::None;
    let mut pre_point = PntOn2S {
        p: GpPnt::new(0.0, 0.0, 0.0),
        u1: 0.0,
        v1: 0.0,
        u2: 0.0,
        v2: 0.0,
    };

    while fl_next_line {
        fl_next_line = false;
        let mut is_decomposited = false;
        let mut sline: Vec<PntOn2S> = Vec::new();

        if a_l_index <= a_f_index && a_pre_point_exist == SpecPntType::None {
            break;
        }

        if a_pre_point_exist != SpecPntType::None {
            let a_ref_pt = a_ss_line[a_f_index - 1];
            let a_u_res = u_resolution(q_surf, arc_tol);
            let a_v_res = v_resolution(q_surf, arc_tol);
            let a_tol2d_sp = match a_pre_point_exist {
                SpecPntType::Pole => -1.0,
                SpecPntType::SeamV => a_v_res,
                SpecPntType::SeamUv => a_u_res.max(a_v_res),
                _ => a_u_res,
            };
            if continue_after_special_point(
                q_surf,
                p_surf,
                &a_ref_pt,
                a_pre_point_exist,
                a_tol2d_sp,
                &mut pre_point,
                is_reversed,
            ) {
                sline.push(pre_point);
                while a_f_index <= a_l_index {
                    if !pre_point.is_same(&a_ss_line[a_f_index - 1], tol_tang, -1.0) {
                        break;
                    }
                    a_f_index += 1;
                }
            } else {
                break;
            }
        }

        a_pre_point_exist = SpecPntType::None;

        for k in a_f_index..=a_l_index {
            if k == a_f_index {
                pre_point = a_ss_line[k - 1];
                sline.push(pre_point);
                continue;
            }

            let mut is_on_boundary = false;
            detect_of_boundary_achievement(
                q_surf,
                is_reversed,
                &a_ss_line,
                k,
                a_tol2d,
                &mut sline,
                &mut is_on_boundary,
            );

            a_pre_point_exist =
                is_seam_or_pole(q_surf, &a_ss_line, is_reversed, k - 1, tol_tang, a_delta_umax);

            if is_on_boundary && a_pre_point_exist != SpecPntType::PoleSeamU {
                a_pre_point_exist = SpecPntType::None;
            }

            if a_pre_point_exist != SpecPntType::None {
                a_b_index = k;
                is_decomposited = true;
                let a_ref_pt = a_ss_line[a_b_index - 2];
                let a_compare_tol3d = CONFUSION;
                let mut a_compare_tol2d = PCONFUSION;
                let mut a_new_point = a_ref_pt;
                let mut a_last_type = SpecPntType::None;

                if a_pre_point_exist == SpecPntType::SeamUv {
                    a_pre_point_exist = SpecPntType::None;
                    a_last_type = SpecPntType::SeamUv;
                    if let Some(np) =
                        add_cross_uv_iso_point(q_surf, p_surf, &a_ref_pt, tol_tang, is_reversed)
                    {
                        a_new_point = np;
                    }
                } else if a_pre_point_exist == SpecPntType::SeamV {
                    a_pre_point_exist = SpecPntType::None;
                    a_last_type = SpecPntType::SeamV;
                    let (a_uq_ref, a_vq_ref, a_u0, a_v0) = if is_reversed {
                        let (u0, v0, uq, vq) = a_ref_pt.parameters();
                        (uq, vq, u0, v0)
                    } else {
                        let (uq, vq, u0, v0) = a_ref_pt.parameters();
                        (uq, vq, u0, v0)
                    };
                    let (a_uq, a_vq, a_up, a_vp) = if is_reversed {
                        let (up, vp, uq, vq) = a_ss_line[k - 1].parameters();
                        (uq, vq, up, vp)
                    } else {
                        let (uq, vq, up, vp) = a_ss_line[k - 1].parameters();
                        (uq, vq, up, vp)
                    };
                    let _ = (a_vq_ref, a_vq);
                    let tol = [
                        u_resolution(p_surf, arc_tol),
                        v_resolution(p_surf, arc_tol),
                        u_resolution(q_surf, arc_tol),
                    ];
                    let start = [
                        0.5 * (a_u0 + a_up),
                        0.5 * (a_v0 + a_vp),
                        0.5 * (a_uq_ref + a_uq),
                    ];
                    let (puf, pul) = p_surf.u_range();
                    let (pvf, pvl) = p_surf.v_range();
                    let (quf, qul) = q_surf.u_range();
                    let inf = [puf, pvf, quf];
                    let sup = [pul, pvl, qul];
                    if let Some(np) = add_point_on_u_or_v_iso(
                        q_surf,
                        p_surf,
                        &a_ref_pt,
                        false,
                        0.0,
                        tol,
                        start,
                        inf,
                        sup,
                        is_reversed,
                    ) {
                        a_new_point = np;
                    }
                } else if a_pre_point_exist == SpecPntType::PoleSeamU {
                    a_pre_point_exist = SpecPntType::None;
                    if let Some(np) =
                        add_singular_pole(q_surf, p_surf, &a_ref_pt, &a_ref_pt.p, is_reversed)
                    {
                        a_pre_point_exist = SpecPntType::Pole;
                        a_last_type = SpecPntType::Pole;
                        if is_on_boundary {
                            is_on_boundary = false;
                            sline.pop();
                        }
                        a_compare_tol2d = -1.0;
                        a_new_point = np;
                    } else {
                        a_pre_point_exist = SpecPntType::SeamU;
                    }
                }

                if a_pre_point_exist == SpecPntType::SeamU {
                    a_pre_point_exist = SpecPntType::None;
                    a_last_type = SpecPntType::SeamU;
                    let (_a_uq_ref, a_vq_ref, a_u0, a_v0) = if is_reversed {
                        let (u0, v0, uq, vq) = a_ref_pt.parameters();
                        (uq, vq, u0, v0)
                    } else {
                        let (uq, vq, u0, v0) = a_ref_pt.parameters();
                        (uq, vq, u0, v0)
                    };
                    let (_a_uq, a_vq, a_up, a_vp) = if is_reversed {
                        let (up, vp, uq, vq) = a_ss_line[k - 1].parameters();
                        (uq, vq, up, vp)
                    } else {
                        let (uq, vq, up, vp) = a_ss_line[k - 1].parameters();
                        (uq, vq, up, vp)
                    };
                    let tol = [
                        u_resolution(p_surf, arc_tol),
                        v_resolution(p_surf, arc_tol),
                        v_resolution(q_surf, arc_tol),
                    ];
                    let start = [
                        0.5 * (a_u0 + a_up),
                        0.5 * (a_v0 + a_vp),
                        0.5 * (a_vq_ref + a_vq),
                    ];
                    let (puf, pul) = p_surf.u_range();
                    let (pvf, pvl) = p_surf.v_range();
                    let (qvf, qvl) = q_surf.v_range();
                    let inf = [puf, pvf, qvf];
                    let sup = [pul, pvl, qvl];
                    if let Some(np) = add_point_on_u_or_v_iso(
                        q_surf,
                        p_surf,
                        &a_ref_pt,
                        true,
                        0.0,
                        tol,
                        start,
                        inf,
                        sup,
                        is_reversed,
                    ) {
                        a_new_point = np;
                    }
                }

                if !a_new_point.is_same(&a_ref_pt, a_compare_tol3d, a_compare_tol2d) {
                    if is_on_boundary {
                        break;
                    }
                    sline.push(a_new_point);
                    a_pre_point_exist = a_last_type;
                    pre_point = a_new_point;
                } else if is_on_boundary || sline.len() == 1 {
                    pre_point = a_ref_pt;
                    a_pre_point_exist = if is_on_boundary {
                        SpecPntType::None
                    } else {
                        a_last_type
                    };
                }
                break;
            }

            pre_point = a_ss_line[k - 1];
            if is_on_boundary {
                a_b_index = k;
                is_decomposited = true;
                a_pre_point_exist = SpecPntType::None;
                break;
            }
            sline.push(a_ss_line[k - 1]);
        }

        if sline.len() == 1 {
            fl_next_line = true;
            if a_f_index < a_b_index {
                a_f_index = a_b_index;
            }
            continue;
        }

        let (a_vf, add_vf, a_vl, add_vl) = verify_vertices(
            &mut sline,
            is_reversed,
            &mut a_v_line,
            a_tol2ds,
            arc_tol,
            p_domain,
        );
        let has_int = has_internals(&sline, &a_v_line);
        let mut d3f = 0.0;
        let mut d3l = 0.0;
        to_smooth(&mut sline, is_reversed, quad, true, &mut d3f);
        to_smooth(&mut sline, is_reversed, quad, false, &mut d3l);

        if add_vf || add_vl {
            if add_vertices(&mut sline, &a_vf, add_vf, &a_vl, add_vl, d3f, d3l) {
                to_smooth(&mut sline, is_reversed, quad, true, &mut d3f);
                to_smooth(&mut sline, is_reversed, quad, false, &mut d3l);
            }
        }

        match the_line {
            GeomIntLine::Walking(_) => {
                let (t1, t2) = line_transitions(the_line);
                let mut wline = WLine::new();
                wline.base = IntPatchLine::with_transitions(false, t1, t2);
                wline.points = sline.clone();
                wline.set_creating_way(WLineWay::ImpPrm);

                let p0 = wline.points[0];
                let (a_u1, a_v1, a_u2, a_v2) = p0.parameters();
                let mut t_f = PatchPoint::new(p0.value(), 1.0, a_u1, a_v1, a_u2, a_v2);
                t_f.set_value(p0.value(), arc_tol, false);
                t_f.set_parameters(a_u1, a_v1, a_u2, a_v2);
                t_f.set_parameter(1.0);
                wline.add_vertex(t_f, false);
                wline.set_first_point(1);

                if has_int {
                    put_int_vertices(
                        false,
                        None,
                        is_reversed,
                        &wline.points,
                        &a_v_line,
                        arc_tol,
                        &mut wline.vertices,
                    );
                }

                let last = *wline.points.last().unwrap();
                let (a_u1, a_v1, a_u2, a_v2) = last.parameters();
                let mut t_l =
                    PatchPoint::new(last.value(), wline.points.len() as f64, a_u1, a_v1, a_u2, a_v2);
                t_l.set_value(last.value(), arc_tol, false);
                t_l.set_parameters(a_u1, a_v1, a_u2, a_v2);
                t_l.set_parameter(wline.points.len() as f64);
                wline.add_vertex(t_l, false);
                wline.set_last_point(wline.nb_vertex());

                let mut segm = Vec::new();
                let is_splited = split_on_segments(&wline, false, t1, t2, arc_tol, &mut segm);
                if !is_splited {
                    the_lines.push(GeomIntLine::Walking(wline));
                } else {
                    the_lines.extend(segm);
                }
            }
            GeomIntLine::Restriction(rl) => {
                if !is_decomposited && !has_been_decomposed {
                    the_lines.push(GeomIntLine::Restriction(rl.clone()));
                    return has_been_decomposed;
                }
                let mut a_r_line = rl.clone();
                a_r_line.vertices.clear();
                a_r_line.points = sline.clone();

                if has_int {
                    put_int_vertices(
                        true,
                        a_r_line.uv_arc.as_ref(),
                        is_reversed,
                        &a_r_line.points,
                        &a_v_line,
                        arc_tol,
                        &mut a_r_line.vertices,
                    );
                }

                let Some(mut an_arc) = a_r_line.uv_arc else {
                    continue;
                };
                let mut a_f_par = an_arc.first;
                let mut a_l_par = an_arc.last;
                let a_r_first = a_r_line.points[0];
                let a_r_last = *a_r_line.points.last().unwrap();

                for a_fl in 0..2 {
                    let (a_u1, a_v1, a_u2, a_v2, a_s_pnt) = if a_fl == 0 {
                        let (u1, v1, u2, v2) = a_r_first.parameters();
                        (u1, v1, u2, v2, a_r_first.value())
                    } else {
                        let (u1, v1, u2, v2) = a_r_last.parameters();
                        (u1, v1, u2, v2, a_r_last.value())
                    };
                    let a_p_surf = if is_reversed {
                        occt_core::gp::GpPnt2d::new(a_u1, a_v1)
                    } else {
                        occt_core::gp::GpPnt2d::new(a_u2, a_v2)
                    };
                    let mut a_par = an_arc.project_uv(a_p_surf).0;
                    if a_fl == 0 {
                        a_f_par = a_f_par.max(a_par);
                        a_par = a_f_par;
                    } else {
                        a_l_par = a_l_par.min(a_par);
                        a_par = a_l_par;
                    }
                    let mut a_t_pnt =
                        PatchPoint::new(a_s_pnt, a_par, a_u1, a_v1, a_u2, a_v2);
                    a_t_pnt.set_parameter(a_par);
                    a_t_pnt.set_value(a_s_pnt, arc_tol, false);
                    a_t_pnt.set_parameters(a_u1, a_v1, a_u2, a_v2);
                    a_r_line.add_vertex(a_t_pnt);
                }

                if a_l_par - a_f_par > PCONFUSION {
                    a_r_line.set_first_point(1);
                    a_r_line.set_last_point(a_r_line.nb_vertex());
                    an_arc.first = a_f_par;
                    an_arc.last = a_l_par;
                    a_r_line.param_f = a_f_par;
                    a_r_line.param_l = a_l_par;
                    a_r_line.uv_arc = Some(an_arc);
                    the_lines.push(GeomIntLine::Restriction(a_r_line));
                }
            }
            _ => {}
        }

        if is_decomposited {
            a_f_index = a_b_index;
            fl_next_line = true;
            has_been_decomposed = true;
        }
    }

    has_been_decomposed
}

/// Post-restriction decompose pass (`cxx:1915-1964`).
pub(crate) fn maybe_decompose_slin(
    slin: &mut Vec<GeomIntLine>,
    reversed: bool,
    quad: &ImplicitQuad,
    p_domain: &TopolTool,
    q_surf: &dyn Surface,
    other_surf: &dyn Surface,
    tol_arc: f64,
    tol3d: f64,
) {
    let need = matches!(
        quad,
        ImplicitQuad::Cone(_)
            | ImplicitQuad::Sphere(_)
            | ImplicitQuad::Cylinder(_)
            | ImplicitQuad::Torus(_)
    );
    if !need {
        return;
    }
    let mut dslin = Vec::new();
    let mut is_decompose = false;
    for line in slin.iter() {
        if !matches!(line, GeomIntLine::Walking(_) | GeomIntLine::Restriction(_)) {
            continue;
        }
        if decompose_result(
            line,
            reversed,
            quad,
            p_domain,
            q_surf,
            other_surf,
            tol_arc,
            tol3d,
            &mut dslin,
        ) {
            is_decompose = true;
        }
    }
    if !is_decompose {
        return;
    }
    *slin = dslin;
}
