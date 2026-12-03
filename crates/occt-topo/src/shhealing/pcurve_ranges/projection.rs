use super::*;

/// `ShapeAnalysis_Curve::Project` on `Adaptor3d_CurveOnSurface` with
/// `AdjustToEnds=false` (`ShapeAnalysis_Curve.cxx:205-261`).
pub(crate) fn project_cons(
    pc: &Arc<dyn Curve2d>,
    surf: &Arc<dyn Surface>,
    pt: &GpPnt,
    cf: f64,
    cl: f64,
    preci: f64,
) -> Option<(f64, f64)> {
    if !cf.is_finite() || !cl.is_finite() {
        return project_act(pc, surf, pt, cf, cl, preci);
    }
    let low = cons_d0(pc.as_ref(), surf.as_ref(), cf);
    let high = cons_d0(pc.as_ref(), surf.as_ref(), cl);
    let dl = low.distance(pt);
    let dh = high.distance(pt);
    if dl <= CONFUSION {
        return Some((cf, dl));
    }
    if dh <= CONFUSION {
        return Some((cl, dh));
    }
    let (param, dist) = project_act(pc, surf, pt, cf, cl, preci)?;
    if dist < dl + CONFUSION && dist < dh + CONFUSION {
        return Some((param, dist));
    }
    if dl < dh {
        Some((cf, dl))
    } else {
        Some((cl, dh))
    }
}

/// `ShapeAnalysis_Curve::ProjectOnSegments` (`ShapeAnalysis_Curve.cxx:81-122`):
/// scan `theSegmentCount + 1` samples of `[start, end]`, keep the closest, and
/// narrow the window to the segment around it.
pub(crate) fn project_on_segments(
    cons: &dyn Curve,
    pt: &GpPnt,
    segment_count: usize,
    start: &mut f64,
    end: &mut f64,
    proj_dist: &mut f64,
    proj_point: &mut GpPnt,
    proj_param: &mut f64,
) {
    if segment_count == 0 {
        return;
    }
    let step = (*end - *start) / segment_count as f64;
    let mut min_sq = *proj_dist * *proj_dist;
    let mut changed = false;
    for i in 0..=segment_count {
        let t = *start + step * i as f64;
        let q = cons.d0(t);
        let sq = q.square_distance(pt);
        if sq < min_sq {
            min_sq = sq;
            *proj_point = q;
            *proj_param = t;
            changed = true;
        }
    }
    if changed {
        *proj_dist = min_sq.sqrt();
    }
    *end = end.min(*proj_param + step);
    *start = start.max(*proj_param - step);
}

/// `ShapeAnalysis_Curve::ProjectAct` (`ShapeAnalysis_Curve.cxx:265-497`): the
/// `Extrema_ExtPC` minimum on the curve-on-surface, then the analytic arms and
/// the `ProjectOnSegments` / `Extrema_LocateExtPC` ladder of the generic arm.
pub(crate) fn project_act(
    pc: &Arc<dyn Curve2d>,
    surf: &Arc<dyn Surface>,
    pt: &GpPnt,
    cf: f64,
    cl: f64,
    preci: f64,
) -> Option<(f64, f64)> {
    let cons = occt_geom::curve_on_surface::CurveOnSurface::new(pc.clone(), surf.clone());
    let (u_min, u_max) = (cf, cl);
    // `cxx:280-303`: keep the smallest `IsMin` solution of `Extrema_ExtPC`.
    let mut param = 0.0;
    let mut proj = GpPnt::zero();
    let mut ok = false;
    let mut best_sq = f64::INFINITY;
    for s in occt_geom::extrema_pc::extrema_ext_pc_range(&cons, pt, u_min, u_max) {
        if !s.is_min {
            continue;
        }
        if s.sq_dist < best_sq {
            best_sq = s.sq_dist;
            param = s.u;
            proj = s.point;
            ok = true;
        }
    }
    // `cxx:315-325`: the values kept when the projection is not successful.
    let computed_param = param;
    let computed_proj = proj;
    let mut is_closed_curve = false;
    let mut period = 0.0;
    let mut proj_dist = f64::INFINITY;
    let mut mod_min = f64::INFINITY;
    let mut have_old = false;
    let mut old_param = 0.0;
    let mut old_proj = GpPnt::zero();
    // `cxx:327-345`.
    if ok {
        have_old = true;
        old_proj = proj;
        old_param = param;
        proj_dist = proj.distance(pt);
        mod_min = proj_dist;
        if proj_dist > preci {
            ok = false;
        }
        if cons.is_closed() {
            is_closed_curve = true;
            period = u_max - u_min;
        }
    }
    if !ok {
        // `cxx:351`: "Generally speaking, we try to ALWAYS return a result
        // that's NOT EVEN GOOD."
        param = 0.0;
        if let Some(circ) = cons.gp_circ() {
            // `cxx:357-374`.
            proj = circ.position().location();
            if circ.radius() <= occt_core::precision::REAL_SMALL
                || pt.square_distance(&proj) <= occt_core::precision::REAL_SMALL
            {
                param = u_min;
                let x_axis = circ.x_axis();
                let d = x_axis.direction();
                proj = GpPnt::new(
                    proj.x() + d.x() * circ.radius(),
                    proj.y() + d.y() * circ.radius(),
                    proj.z() + d.z() * circ.radius(),
                );
            } else {
                param = clib::circle_parameter(&circ.position(), pt);
                proj = clib::circle_value(&circ, param);
            }
            is_closed_curve = true;
            period = std::f64::consts::TAU;
        } else if let Some(hypr) = cons.gp_hyperbola() {
            // `cxx:376-381`.
            param = clib::parameter_hypr(&hypr, pt);
            proj = clib::hyperbola_value(&hypr, param);
        } else if let Some(parab) = cons.gp_parabola() {
            // `cxx:383-388`.
            param = clib::parameter_parab(&parab, pt);
            proj = clib::parabola_value(&parab, param);
        } else if let Some(lin) = cons.gp_line() {
            // `cxx:390-394`.
            param = clib::line_parameter(&lin, pt);
            proj = clib::line_value(&lin, param);
        } else if let Some(elips) = cons.gp_ellipse() {
            // `cxx:396-401`.
            param = clib::parameter_elips(&elips, pt);
            proj = clib::ellipse_value(&elips, param);
            is_closed_curve = true;
            period = std::f64::consts::TAU;
        } else {
            // `cxx:404-477`: BSpline or other, no easy solution.
            let (mut a, mut b) = (u_min, u_max);
            proj_dist = f64::INFINITY;
            project_on_segments(
                &cons,
                pt,
                25,
                &mut a,
                &mut b,
                &mut proj_dist,
                &mut proj,
                &mut param,
            );
            if proj_dist <= preci {
                return Some((param, proj_dist));
            }
            // `Extrema_LocateExtPC(thePoint, theCurve, theProjParam, uMin, uMax, theTolerance)`.
            if let Some((t, q)) =
                crate::int_tools_vertex_line::extrema_locate_ext_pc(&cons, pt, param, a, b)
            {
                param = t;
                proj = q;
                let dist_newton = pt.distance(&proj);
                if dist_newton < mod_min {
                    return Some((param, dist_newton));
                }
            }
            for segment_count in [40usize, 20, 25, 40] {
                project_on_segments(
                    &cons,
                    pt,
                    segment_count,
                    &mut a,
                    &mut b,
                    &mut proj_dist,
                    &mut proj,
                    &mut param,
                );
                if proj_dist <= preci {
                    return Some((param, proj_dist));
                }
            }
            if proj_dist > mod_min {
                proj_dist = mod_min;
                param = computed_param;
                proj = computed_proj;
            }
            let _ = proj;
            return Some((param, proj_dist));
        }
    }
    // `cxx:480-483`: closed curve, parameter outside the range.
    if is_closed_curve && (param < u_min || param > u_max) {
        param += adjust_by_period(param, 0.5 * (u_min + u_max), period);
    }
    // `cxx:485-494`: keep the better of the old and the new solution.
    if have_old && old_proj.square_distance(pt) < proj.square_distance(pt) {
        proj = old_proj;
        param = old_param;
    }
    let dist = proj.distance(pt);
    if Precision::is_infinite(dist) {
        return None;
    }
    Some((param, dist))
}
