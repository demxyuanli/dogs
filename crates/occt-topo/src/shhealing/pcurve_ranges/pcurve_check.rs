use super::*;

/// `XSAlgo_ShapeProcessor::CheckPCurve` (`XSAlgo_ShapeProcessor.cxx:344-505`).
/// The `:403-505` temporary-edge FixSameParameter / FixAddPCurve write-back is
/// on (`CHECK_PCURVE_REPROJECT`); Approx_BSplineApprox quality remains a
/// separate gap inside `fix_add_pcurve`.
const CHECK_PCURVE_REPROJECT: bool = true;

// Diagnostic only (`DOGS_PCCHECK_TIME`): splits the `CheckPCurve` budget so a
// slow STEP read can be attributed to the actual stage instead of guessed. All
// counters are inert when the variable is unset.
mod pcchk_time {
    use std::sync::atomic::{AtomicU64, Ordering};

    pub(super) static N: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_COS: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_SPAN: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_TMP: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_FIXSP: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_ADD: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_WB: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_ADD: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_USED: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_DROP_SPAN: AtomicU64 = AtomicU64::new(0);
    pub(super) static N_DROP_DIST: AtomicU64 = AtomicU64::new(0);

    pub(super) fn on() -> bool {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| std::env::var_os("DOGS_PCCHECK_TIME").is_some())
    }

    pub(super) fn add(c: &AtomicU64, t: Option<std::time::Instant>) {
        if let Some(t) = t {
            c.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
    }

    pub(super) fn dump() {
        if !on() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        eprintln!(
            "STEP_PCCHECK_TIME calls={} pcurve={:.3}s span={:.3}s tmp={:.3}s fixsp={:.3}s add_pcurve={:.3}s write_back={:.3}s add_runs={} add_used={} drop_span={} drop_dist={}",
            N.load(Ordering::Relaxed),
            s(&T_COS),
            s(&T_SPAN),
            s(&T_TMP),
            s(&T_FIXSP),
            s(&T_ADD),
            s(&T_WB),
            N_ADD.load(Ordering::Relaxed),
            N_USED.load(Ordering::Relaxed),
            N_DROP_SPAN.load(Ordering::Relaxed),
            N_DROP_DIST.load(Ordering::Relaxed)
        );
    }
}

/// `XSAlgo_ShapeProcessor::CheckPCurve` (`XSAlgo_ShapeProcessor.cxx:344-505`).
pub(crate) fn edge_pcurve_check(edge: &Edge, face: &Face, preci: f64, is_seam: bool) -> bool {
    let to = pcchk_time::on();
    if to {
        pcchk_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
    let t = if to { Some(std::time::Instant::now()) } else { None };
    let found = curve_on_surface_oriented(edge, face, false);
    pcchk_time::add(&pcchk_time::T_COS, t);
    let Some((c2d, p1, p2)) = found else {
        return false;
    };
    let Some(surf) = BRepTool::face_surface(face) else {
        return false;
    };
    let t = if to { Some(std::time::Instant::now()) } else { None };
    let uv1 = c2d.d0(p1);
    let uv2 = c2d.d0(p2);
    let (u1, u2) = surf.u_range();
    let (v1, v2) = surf.v_range();
    let span_x = (uv1.x() - uv2.x()).abs();
    let span_y = (uv1.y() - uv2.y()).abs();
    pcchk_time::add(&pcchk_time::T_SPAN, t);
    if span_x / 8.0 > (u2 / 6.0 - u1 / 6.0) || span_y / 8.0 > (v2 / 6.0 - v1 / 6.0) {
        if to {
            pcchk_time::N_DROP_SPAN.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        if crate::debug_flags::pc_set() {
            eprintln!(
                "PCSPAN edge={:p} uv1=({:.6},{:.6}) uv2=({:.6},{:.6}) u=[{u1:.6},{u2:.6}] v=[{v1:.6},{v2:.6}] span=({span_x:.6},{span_y:.6})",
                std::sync::Arc::as_ptr(&edge.0.tshape),
                uv1.x(),
                uv1.y(),
                uv2.x(),
                uv2.y()
            );
        }
        GeometryRegistry::global().remove_pcurves_on_surface(&edge.0, &face.0);
        return false;
    }
    let c3d_pt1;
    let c3d_pt2;
    let (a, b) = BRepTool::edge_parameters(edge);
    if let Some(c3d) = BRepTool::edge_curve(edge) {
        c3d_pt1 = c3d.d0(a);
        c3d_pt2 = c3d.d0(b);
    } else {
        let (v1, v2) = (first_vertex(edge), last_vertex(edge));
        let (Some(v1), Some(v2)) = (v1, v2) else {
            return false;
        };
        c3d_pt1 = BRepTool::vertex_point(&v1);
        c3d_pt2 = BRepTool::vertex_point(&v2);
    }
    let s1 = surf.d0(uv1.x(), uv1.y());
    let s2 = surf.d0(uv2.x(), uv2.y());
    let d1 = c3d_pt1.distance(&s1);
    let d2 = c3d_pt2.distance(&s2);
    if d1 > preci || d2 > preci {
        if crate::debug_flags::pc_set() {
            let reg = GeometryRegistry::global();
            let fk = GeometryRegistry::shape_key(&face.0);
            eprintln!(
                "PCDIST edge={:p} preci={preci:.6e} d1={d1:.6e} d2={d2:.6e} uv1=({:.9},{:.9}) uv2=({:.9},{:.9}) p=({p1:.9},{p2:.9}) nat=({:.9},{:.9}) rr={:?} rr2={:?} 3d=({a:.9},{b:.9})",
                std::sync::Arc::as_ptr(&edge.0.tshape),
                uv1.x(),
                uv1.y(),
                uv2.x(),
                uv2.y(),
                c2d.first_parameter(),
                c2d.last_parameter(),
                reg.pcurve_range_on_face(&edge.0, &face.0),
                reg.pcurve_range(&edge.0, fk)
            );
        }
        GeometryRegistry::global().remove_pcurves_on_surface(&edge.0, &face.0);
        if to {
            pcchk_time::N_DROP_DIST.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        return false;
    }
    // `XSAlgo_ShapeProcessor.cxx:403-505`: temporary-edge FixSameParameter,
    // optional FixAddPCurve re-projection, write-back. Gate stays on for CF
    // parity; re-projection quality still depends on `fix_add_pcurve` (no
    // Approx_BSplineApprox port). Measured inert for STEP vertex/face counts.
    if !CHECK_PCURVE_REPROJECT {
        return true;
    }
    let t = if to { Some(std::time::Instant::now()) } else { None };
    let tar = make_edge_on_curve(edge);
    pcchk_time::add(&pcchk_time::T_TMP, t);
    let Some(mut tmp) = tar else {
        return false;
    };
    let face_key = GeometryRegistry::shape_key(&face.0);
    let reg = GeometryRegistry::global();
    if is_seam {
        // `XSAlgo_ShapeProcessor.cxx:415-429`: `aSeamPCurve` is
        // `PCurve(theEdge.Reversed(), theFace, ..., false)`; a null handle (no
        // second pcurve) or a handle equal to `aCurve2D` makes it a copy of
        // `aCurve2D`.
        let seam = pcurve_on_reversed(edge, face)
            .filter(|pc| !Arc::ptr_eq(pc, &c2d))
            .unwrap_or_else(|| Arc::from(c2d.clone_dyn()));
        reg.set_edge_pcurves(&tmp.0, face_key, vec![c2d.clone(), seam]);
    } else {
        reg.set_edge_pcurve(&tmp.0, face_key, c2d.clone());
    }
    reg.set_pcurve_range(&tmp.0, face_key, p1, p2);
    reg.set_same_range(&tmp.0, false);
    if crate::debug_flags::pcset_bt() {
        eprintln!(
            "PCCHK-PRE edge={:p} tmp_range={:?} 3d=({:.17e},{:.17e})",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            reg.pcurve_range(&tmp.0, face_key),
            a,
            b
        );
    }
    let t = if to { Some(std::time::Instant::now()) } else { None };
    // `XSAlgo_ShapeProcessor.cxx:443`: `anEdgeFixer->FixSameParameter(aTmpEdge)`
    // is the *single-argument* overload, i.e. the empty-face arm
    // (`ShapeFix_Edge.cxx:790-794`), so the deviation walks every Cos.
    crate::shhealing::wire_fix::fix_same_parameter_no_face(&tmp);
    pcchk_time::add(&pcchk_time::T_FIXSP, t);
    if crate::debug_flags::do_s_pcchk_trace() {
        eprintln!(
            "PCCHK-TMP edge={:p} face={:p} tol={:.9e} same_range={} same_p={}",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            std::sync::Arc::as_ptr(&face.0.tshape),
            BRepTool::edge_tolerance(&tmp),
            reg.edge_geom(&tmp.0).map(|g| g.same_range).unwrap_or(true),
            reg.same_parameter(&tmp)
        );
    }
    if crate::debug_flags::pcset_bt() {
        eprintln!(
            "PCCHK-POST edge={:p} tmp_range={:?} same_range={} same_param={} tol={:.9e}",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            reg.pcurve_range(&tmp.0, face_key),
            reg.same_range(&tmp.0),
            reg.same_parameter(&tmp.0),
            BRepTool::edge_tolerance(&tmp)
        );
    }
    let mut tol = BRepTool::edge_tolerance(&tmp);
    let mut same_range = reg.edge_geom(&tmp.0).map(|g| g.same_range).unwrap_or(true);
    let mut same_param = BRepTool::same_parameter(&tmp);
    // True when `tmp` was replaced by a fresh `FixAddPCurve` edge. That temp
    // edge is always FORWARD-built with slots `(primary, translated)`, so the
    // REVERSED write-back swap below (`cxx:479-486`) would invert them. The
    // swap is only correct when `aCurve2D` was read from `theEdge.Reversed()`
    // (no reproject): then `(aSeam, aCurve2D)` restores `(slot1, slot2)`.
    let mut used_reproject = false;
    if tol > 1.0_f64.min(2.0 * preci) || !same_range {
        if let Some(pr) = make_edge_on_curve(edge) {
            if to {
                pcchk_time::N_ADD.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            let t0 = std::time::Instant::now();
            // `XSAlgo` drives its own `ShapeFix_Edge`, so this cache is fresh.
            let mut cache = crate::pcurve_full::ProjectorCache::new();
            let _ = fix_add_pcurve(&pr, face, is_seam, preci, &mut cache);
            // `XSAlgo_ShapeProcessor.cxx:454`: again the single-argument overload.
            crate::shhealing::wire_fix::fix_same_parameter_no_face(&pr);
            pcchk_time::add(&pcchk_time::T_ADD, t);
            if to && t0.elapsed().as_secs_f64() > 0.02 {
                let kind = BRepTool::face_surface(face)
                    .map(|s| crate::pcurve_full::classify_surface_kind(s.as_ref()));
                let c3d = BRepTool::edge_curve(edge);
                eprintln!(
                    "PCCHK-SLOW {:.3}s seam={} surf={:?} bsp3d={} tol={:.3e} preci={:.3e}",
                    t0.elapsed().as_secs_f64(),
                    is_seam as u8,
                    kind,
                    c3d.is_some_and(|c| c.bspline_poles().is_some()),
                    BRepTool::edge_tolerance(&pr),
                    preci
                );
            }
            let tol_pr = BRepTool::edge_tolerance(&pr);
            let take = tol_pr < tol || !same_range;
            if crate::debug_flags::do_s_pcchk_trace() {
                eprintln!("PCCHK-ADD tol={tol:.9e} tol_pr={tol_pr:.9e} take={}", take as i32);
            }
            if take {
                same_range = reg.edge_geom(&pr.0).map(|g| g.same_range).unwrap_or(true);
                same_param = BRepTool::same_parameter(&pr);
                tol = tol_pr;
                tmp = pr;
                used_reproject = true;
                if to {
                    pcchk_time::N_USED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
            }
        }
    }
    let t = if to { Some(std::time::Instant::now()) } else { None };
    let Some((out_pc, out_f, out_l)) = curve_on_surface_oriented(&tmp, face, false) else {
        return false;
    };
    // `cxx:465-487`: take the corrected pcurves off the temporary edge and put
    // them back on the original one.
    if is_seam {
        // `aSeamPCurve` is `PCurve(aTmpEdge.Reversed(), theFace, ..., false)`
        // (`cxx:471-477`); a null handle or a handle equal to `aCurve2D` makes
        // it a copy of `aCurve2D`. Written before `aCurve2D` when the original
        // edge is REVERSED (`cxx:479-486`) — but only when those curves were
        // oriented-read from `theEdge`. After `FixAddPCurve` the temp edge is
        // FORWARD-built as `(primary, translated)` and must stay that way
        // (Torus.step: REVERSED-first reproject + swap left slot1 at -pi and
        // the later FORWARD call then skipped reproject with tol already good).
        let seam = pcurve_on_reversed(&tmp, face)
            .filter(|pc| !Arc::ptr_eq(pc, &out_pc))
            .unwrap_or_else(|| Arc::from(out_pc.clone_dyn()));
        if edge.0.orientation().is_reversed() && !used_reproject {
            reg.set_edge_pcurves(&edge.0, face_key, vec![seam, out_pc]);
        } else {
            reg.set_edge_pcurves(&edge.0, face_key, vec![out_pc, seam]);
        }
    } else {
        replace_pcurve(edge, face, out_pc);
    }
    // `cxx:491` `aBuilder.UpdateEdge(..., aTolerance)`: `BRep_Builder::UpdateEdge`
    // (`BRep_Builder.cxx:668-671`, two-curve overload `:715-719`) ends in
    // `BRep_TEdge::UpdateTolerance(Tol)`, which only raises
    // (`BRep_TEdge.lxx:33-37`: `if (T > myTolerance) myTolerance = T;`), so the
    // write cannot lower the edge tolerance.
    let tol_cur = BRepTool::edge_tolerance(edge);
    reg.set_edge_tolerance(&edge.0, tol_cur.max(tol));
    // `cxx:492-493` `aBuilder.UpdateVertex(aVertex1/aVertex2, aTolerance)`; the
    // vertex write is `ShapeFix_ShapeTolerance`-free raise-only in practice
    // because `UpdateVertex` also routes through `BRep_TVertex::UpdateTolerance`.
    let v1_before = first_vertex(edge).map(|v| BRepTool::vertex_tolerance(&v));
    let v2_before = last_vertex(edge).map(|v| BRepTool::vertex_tolerance(&v));
    if let Some(v) = first_vertex(edge) {
        v.set_tolerance(BRepTool::vertex_tolerance(&v).max(tol));
    }
    if let Some(v) = last_vertex(edge) {
        v.set_tolerance(BRepTool::vertex_tolerance(&v).max(tol));
    }
    if crate::debug_flags::do_s_pcchk_trace() {
        let pt = |v: Option<Vertex>| match v {
            Some(v) => {
                let p = BRepTool::vertex_point(&v);
                format!("({:.6},{:.6},{:.6})", p.x(), p.y(), p.z())
            }
            None => "None".to_string(),
        };
        eprintln!(
            "PCCHK-WB edge={:p} face={:p} tol={:.9e} reproj={} v1={:?}->{:?} v2={:?}->{:?} p1={} p2={}",
            std::sync::Arc::as_ptr(&edge.0.tshape),
            std::sync::Arc::as_ptr(&face.0.tshape),
            tol,
            used_reproject as u8,
            v1_before,
            first_vertex(edge).map(|v| BRepTool::vertex_tolerance(&v)),
            v2_before,
            last_vertex(edge).map(|v| BRepTool::vertex_tolerance(&v)),
            pt(first_vertex(edge)),
            pt(last_vertex(edge)),
        );
    }
    // `cxx:494-503`.
    reg.set_pcurve_range(&edge.0, face_key, out_f, out_l);
    if reg.edge_geom(&edge.0).map(|g| g.same_range).unwrap_or(true) {
        reg.set_same_range(&edge.0, same_range);
    }
    if BRepTool::same_parameter(edge) {
        reg.set_same_parameter(&edge.0, same_param);
    }
    pcchk_time::add(&pcchk_time::T_WB, t);
    true
}

/// Print the `DOGS_PCCHECK_TIME` totals (`STEP_PCCHECK_TIME`).
pub fn dump_pcchk_time() {
    pcchk_time::dump();
}
