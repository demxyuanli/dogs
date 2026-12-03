use super::super::*;
use super::statics::*;
use super::fix_tails;
use std::sync::atomic::{AtomicU64, Ordering};

// Diagnostic only (DOGS_FIX_TIME): ShapeFix_Wire first-round stage totals.
static W1_N: AtomicU64 = AtomicU64::new(0);
static W1_ORDER: AtomicU64 = AtomicU64::new(0);
static W1_SMALL: AtomicU64 = AtomicU64::new(0);
static W1_CONNECTED: AtomicU64 = AtomicU64::new(0);
static W1_EDGECURVES: AtomicU64 = AtomicU64::new(0);
static W1_E_REV: AtomicU64 = AtomicU64::new(0);
static W1_E_ADDPC: AtomicU64 = AtomicU64::new(0);
static W1_E_ADD3D: AtomicU64 = AtomicU64::new(0);
static W1_E_SEAM: AtomicU64 = AtomicU64::new(0);
static W1_SAMEPARAM: AtomicU64 = AtomicU64::new(0);
static W1_TAIL: AtomicU64 = AtomicU64::new(0);
static W1_TOTAL: AtomicU64 = AtomicU64::new(0);

// Diagnostic only (DOGS_FIX_TIME): ShapeFix_Wire second-round stage totals.
static W2_N: AtomicU64 = AtomicU64::new(0);
static W2_REORDER: AtomicU64 = AtomicU64::new(0);
static W2_NOTCHED: AtomicU64 = AtomicU64::new(0);
static W2_TAILS: AtomicU64 = AtomicU64::new(0);
static W2_SELF: AtomicU64 = AtomicU64::new(0);
static W2_LACKING: AtomicU64 = AtomicU64::new(0);
static W2_VTOL: AtomicU64 = AtomicU64::new(0);
static W2_TOTAL: AtomicU64 = AtomicU64::new(0);


/// First wire round of `ShapeFix_Face::Perform` (`ShapeFix_Face.cxx:365-480`).
///
/// `FixLackingMode` and `FixSelfIntersectionMode` are forced off for this
/// round (`cxx:369-374`) and restored only for the post-seam round.
///
/// `FixTails` (`ShapeFix_Wire.cxx:414-420`) is gated by `myFixTailMode != 0`.
/// STEP keeps `FixTailMode = 0` (`DE_ShapeFixParameters.hxx:77`); IGES keeps
/// `-1` but `MaxTailWidth = -1`, so the body returns false at
/// `ShapeFix_Wire.cxx:4317`. The algorithm is ported in `tails.rs` and runs
/// when a caller sets a non-zero mode and a non-negative width.
///
/// The singularity sub-branch (`ShapeFix_Wire.cxx:673-863`) runs here, after
/// `FixAddPCurve` reports `DONE2`. The STEP path `check_pcurves_and_shift`
/// does not call it.
pub fn trace_wire(tag: &str, wire: &Wire) {
    let edges = stored_manifold_edges(wire);
    eprintln!("TRACEWIRE {tag} n={}", edges.len());
    for (i, e) in edges.iter().enumerate() {
        let fmt = |v: &Option<Vertex>| match v {
            Some(v) => {
                let p = BRepTool::vertex_point(v);
                format!(
                    "({:.9},{:.9},{:.9})@{:#x}",
                    p.x(),
                    p.y(),
                    p.z(),
                    std::sync::Arc::as_ptr(&v.0.tshape) as usize
                )
            }
            None => "None".to_string(),
        };
        eprintln!(
            "TRACEWIRE   e{} first={} last={}",
            i + 1,
            fmt(&first_vertex(e)),
            fmt(&last_vertex(e))
        );
    }
}


/// Status bits `ShapeFix_Face::Perform` ORs from the first wire round
/// (`ShapeFix_Face.cxx:437-444`, `:467-489`).
#[derive(Clone, Copy, Debug, Default)]
pub struct WireFirstRoundStatus {
    /// `StatusReorder(ShapeExtend_DONE)`.
    pub reorder_done: bool,
    /// `StatusReorder(ShapeExtend_DONE5)` — when set, face DONE1 is skipped.
    pub reorder_done5: bool,
    /// `StatusSmall|Connected|EdgeCurves|Notches|FixTails|Degenerated|Closed`
    /// any `DONE` (`cxx:438-444`).
    pub fixed: bool,
}

/// First wire round of `ShapeFix_Face::Perform` (`ShapeFix_Face.cxx:376-458`
/// via `ShapeFix_Wire::Perform` with Lacking/SelfIntersection off).
///
/// `cache` is the face round's `ShapeConstruct_ProjectCurveOnSurface::myCache`
/// (`cxx:66`, `:676-683`). OCCT keeps it in the `ShapeConstruct_ProjectCurveOnSurface`
/// owned by `ShapeFix_Edge`, owned by `ShapeFix_Wire`, and `ShapeFix_Face`
/// reuses ONE `theAdvFixWire` for every wire of the face (`ShapeFix_Face.cxx:349`,
/// `:378`, `:524`) with the same `ShapeAnalysis_Surface` handle, so
/// `SetSurface` (`cxx:676-683`) never clears it between wires. The anchors of
/// the previously projected pcurve therefore choose the `2*PI` branch of the
/// next wire's pcurve, which is what puts a torus corner face's seam-adjacent
/// edge into the same U period as the rest of the face.
pub fn perform_wire_first_round(
    wire: &mut Wire,
    face: &Face,
    preci: f64,
    ctx: &mut crate::shape_fix_compose_shell::SharedReShape,
    modes: &WireFixModes,
    cache: &mut crate::pcurve_full::ProjectorCache,
) -> WireFirstRoundStatus {
    let mut status = WireFirstRoundStatus::default();
    let ft = crate::debug_flags::do_s_fix_time();
    let t_total = std::time::Instant::now();
    let mut stage = std::time::Instant::now();
    let mut d_order = 0.0f64;
    let mut d_small = 0.0f64;
    let mut d_connected = 0.0f64;
    let mut d_edgecurves = 0.0f64;
    let mut d_sameparam = 0.0f64;
    let mut d_tail = 0.0f64;
    if crate::debug_flags::iges_trace_wire() {
        trace_wire("enter", wire);
    }
    // `ShapeFix_Wire::Perform` (`cxx:316-328`): CheckOrder first; FixReorder
    // only under `NeedFix(myFixReorderMode, !ReorderOK)`.
    let mut reorder_ok = check_order_3d_closed(wire, modes.closed_mode);
    if need_fix(modes.fix_reorder_mode, !reorder_ok) {
        let (ok, reorder_st) = fix_reorder_wire_3d_closed(wire, modes.closed_mode);
        reorder_ok = ok;
        if reorder_st != crate::meshing::wire_order::WireOrderStatus::Same {
            status.reorder_done = true;
        }
    }
    if crate::debug_flags::iges_trace_wire() {
        trace_wire("after-reorder", wire);
    }
    let reorder_before_small = reorder_ok;
    d_order += stage.elapsed().as_secs_f64();
    stage = std::time::Instant::now();
    if need_fix(modes.fix_small_mode, modes.topo_mode)
        && fix_small_all(
            wire,
            face,
            preci,
            SHAPE_FIX_MIN_TOLERANCE,
            !modes.topo_mode || !reorder_ok,
            Some(ctx),
        )
    {
        status.fixed = true;
        if need_fix(modes.fix_reorder_mode, !reorder_before_small) {
            let (ok2, st2) = fix_reorder_wire_3d_closed(wire, modes.closed_mode);
            reorder_ok = ok2;
            if st2 != crate::meshing::wire_order::WireOrderStatus::Same {
                status.reorder_done = true;
            }
        }
    }
    if crate::debug_flags::iges_trace_wire() {
        trace_wire("after-small-reorder", wire);
    }
    d_small += stage.elapsed().as_secs_f64();
    stage = std::time::Instant::now();
    if crate::shhealing::wire_fix::fc_trace_on()
        && !need_fix(modes.fix_connected_mode, reorder_ok)
        && crate::shhealing::wire_fix::fc_wire_has_target(wire)
    {
        eprintln!(
            "ZZFC skip-connected nb={} closed={} fix_connected_mode={} reorder_ok={}",
            wire_edges_nb(wire),
            modes.closed_mode,
            modes.fix_connected_mode,
            reorder_ok
        );
    }
    if need_fix(modes.fix_connected_mode, reorder_ok) {
        if crate::debug_flags::iges_trace_wire() {
            trace_wire("before-connected", wire);
        }
        // `ShapeFix_Wire::FixConnected(prec)` (`ShapeFix_Wire.cxx:557-596`)
        // runs with this tool's `Context()`, which the face round inherited
        // from `ShapeFix_Shape` (`ShapeFix_Face.cxx:379`).
        let connected = fix_connected_all_in_context(
            wire,
            Some(ctx),
            preci,
            SHAPE_FIX_MAX_TOLERANCE,
            modes.closed_mode,
        );
        status.fixed |= connected.done;
        if crate::debug_flags::iges_trace_wire() {
            eprintln!("TRACEWIRE connected-changed={}", connected.done);
            trace_wire("after-connected", wire);
        }
    }
    d_connected += stage.elapsed().as_secs_f64();
    stage = std::time::Instant::now();
    let mut overdegen: Option<usize> = None;
    let mut edge_curves_changed = false;
    let mut d_e_rev = 0.0f64;
    let mut d_e_addpc = 0.0f64;
    let mut d_e_add3d = 0.0f64;
    let mut d_e_seam = 0.0f64;
    let mark = |slot: &mut f64, at: &mut std::time::Instant| {
        *slot += at.elapsed().as_secs_f64();
        *at = std::time::Instant::now();
    };
    // `ShapeFix_Wire::FixEdgeCurves` (`ShapeFix_Wire.cxx:618-633`):
    // `isReady && NeedFix(myFixReversed2dMode)` — default `-1` resolves true.
    if need_fix(modes.fix_edge_curves_mode, true)
        && need_fix(modes.fix_reversed2d_mode, true)
    {
        let mut sfe = crate::shhealing::ShapeFixEdge::new();
        for edge in stored_manifold_edges(wire) {
            edge_curves_changed |= sfe.fix_reversed_2d(&edge, &face.0);
        }
    }
    mark(&mut d_e_rev, &mut stage);
    // `cxx:636-650`: `NeedFix(myFixRemovePCurveMode, false)` — off at `-1`.
    if need_fix(modes.fix_edge_curves_mode, true)
        && need_fix(modes.fix_remove_pcurve_mode, false)
    {
        let mut sfe = crate::shhealing::ShapeFixEdge::new();
        for edge in stored_manifold_edges(wire) {
            edge_curves_changed |= sfe.fix_remove_pcurve(&edge, face);
        }
    }
    // `ShapeFix_Wire.cxx:723-728,889-890`: OCCT loops over `nb = sbwd->NbEdges()`
    // and only refreshes the WireData after a singularity split (`UpdateWire()`
    // at `cxx:889`). Rebuilding the wire's edge vector on every iteration makes
    // the loop O(E^2) clones; keep one list and recompute it only when the wire
    // actually changes.
    let mut edges = stored_manifold_edges(wire);
    let mut seams = seam_flags(&edges);
    let mut i = 0usize;
    while i < edges.len() {
        let edge = edges[i].clone();
        let is_seam = seams[i];
        cache.done4 = false;
        let added = fix_add_pcurve(&edge, face, is_seam, preci, cache);
        edge_curves_changed |= added;
        if !is_seam && cache.done4 {
            if super::super::singularity::split_edge_over_singularity(wire, face, &edge, i, ctx) {
                edge_curves_changed = true;
                edges = stored_manifold_edges(wire);
                seams = seam_flags(&edges);
                continue;
            }
            overdegen = Some(i);
        }
        i += 1;
    }
    if let Some(k) = overdegen {
        super::super::singularity::adjust_overdegen_pcurve(wire, face, k, preci, cache);
        edge_curves_changed = true;
    }
    mark(&mut d_e_addpc, &mut stage);
    // `cxx:866-880`: `NeedFix(myFixRemoveCurve3dMode, false)` — off at `-1`.
    if need_fix(modes.fix_edge_curves_mode, true)
        && need_fix(modes.fix_remove_curve3d_mode, false)
    {
        let mut sfe = crate::shhealing::ShapeFixEdge::new();
        for edge in stored_manifold_edges(wire) {
            edge_curves_changed |= sfe.fix_remove_curve3d(&edge);
        }
    }
    // `ShapeFix_Wire::FixEdgeCurves` (`ShapeFix_Wire.cxx:881-918`):
    // `NeedFix(myFixAddCurve3dMode)` is true at the tool default `-1`
    // (`cxx:181`), so every edge without a 3D curve gets one built from its
    // pcurve before FixSeam / FixShifted / FixSameParameter run.
    if need_fix(modes.fix_edge_curves_mode, true)
        && need_fix(modes.fix_add_curve3d_mode, true)
    {
        edge_curves_changed |= fix_add_curve3d_or_drop(wire, face, preci, modes.topo_mode);
    }
    mark(&mut d_e_add3d, &mut stage);
    // `cxx:920-936`: `NeedFix(myFixSeamMode, false)` — off at `-1` unless the
    // mode is explicitly positive; algorithm body is `FixSeam` (`cxx:1615-1637`).
    if need_fix(modes.fix_edge_curves_mode, true) && need_fix(modes.fix_seam_mode, false) {
        let nb = stored_manifold_edges(wire).len();
        for i in 1..=nb {
            edge_curves_changed |= fix_seam(wire, face, i, preci);
        }
    }
    if need_fix(modes.fix_edge_curves_mode, true) {
        let shifted_mode = if modes.fix_shifted_mode == FIX_OR_NOT && !reorder_ok {
            NOT_FIX
        } else {
            modes.fix_shifted_mode
        };
        if need_fix(shifted_mode, true) {
            edge_curves_changed |= fix_shifted_wire(wire, face);
        }
    }
    mark(&mut d_e_seam, &mut stage);
    // `ShapeFix_Wire::FixEdgeCurves` (`ShapeFix_Wire.cxx:953-1005`): the gate is
    // `isReady && NeedFix(myFixSameParameterMode)`, and this wire tool's mode is
    // the *separate* key `FixEdgeSameParameterMode`
    // (`ShapeProcess_OperLibrary.cxx:857`), whose IGES value is `0`
    // (`DE_ShapeFixParameters.hxx:75` `FixMode::NotFix`, `DEIGES_Parameters.cxx:64-72`,
    // `XSAlgo_ShapeProcessor.cxx:681`, and the legacy
    // `IGESData.cxx:152`), so `NeedFix(0)` is false and OCCT runs neither the
    // `CheckPCurveRange` re-projection below nor `FixSameParameter(Edge, Face())`.
    // The port still runs both, before `FixDegenerated` / `FixSelfIntersection`
    // / `FixLacking`. The whole-shape equivalent OCCT does run is
    // `ShapeFix_Shape.cxx:259` -> `ShapeFix::SameParameter(Result, false, 0.0)`
    // (`ShapeFix.cxx:70-258`), which the port currently covers by calling
    // `BRepLib::SameParameter` (`iges_process_shape.rs`, `same_parameter_shape`)
    // instead of that function. Bringing the two into line is tracked as the
    // next worker package; the oracle meshes are the check on it.
    let edges = stored_manifold_edges(wire);
    let seams = seam_flags(&edges);
    let reg = GeometryRegistry::global();
    d_edgecurves += stage.elapsed().as_secs_f64();
    stage = std::time::Instant::now();
    let same_parameter_arm =
        need_fix(modes.fix_edge_curves_mode, true) && need_fix(modes.fix_same_parameter_mode, true);
    for (i, edge) in edges.iter().enumerate() {
        if same_parameter_arm {
            if let Some((c2d, fp2d, lp2d)) = curve_on_surface_oriented(edge, face, false) {
                let (first, last) = BRepTool::edge_parameters(edge);
                if first.is_finite() && last.is_finite() {
                    if (first - fp2d).abs() > PCONFUSION || (last - lp2d).abs() > PCONFUSION {
                        reg.set_same_range(&edge.0, false);
                        edge_curves_changed = true;
                    } else if !check_pcurve_range(first, last, c2d.as_ref()) {
                        let is_seam = seams[i];
                        reg.remove_pcurves_on_surface(&edge.0, &face.0);
                        let _ = fix_add_pcurve(edge, face, is_seam, preci, cache);
                        edge_curves_changed = true;
                    }
                }
            }
            fix_same_parameter(edge, face);
        }
    }
    // `ShapeFix_Wire::FixEdgeCurves` (`ShapeFix_Wire.cxx:1009-1022`):
    // `NeedFix(myFixVertexToleranceMode)`.
    if need_fix(modes.fix_vertex_tolerance_mode, true) {
        for edge in stored_manifold_edges(wire) {
            fix_vertex_tolerance_edge_on_face(&edge, face);
        }
    }
    status.fixed |= edge_curves_changed;
    d_sameparam += stage.elapsed().as_secs_f64();
    stage = std::time::Instant::now();
    // `ShapeFix_Wire::Perform` (`cxx:386-392`): FixDegenerated.
    if need_fix(modes.fix_degenerated_mode, true) {
        status.fixed |= fix_degenerated_all(wire, face, preci);
    }
    // `ShapeFix_Wire::Perform` (`cxx:400-406`): FixNotchedEdges, then FixShifted.
    if modes.fix_tail_mode <= 0
        && need_fix(modes.fix_notched_edges_mode, reorder_ok)
        && fix_notched_edges(
            wire,
            face,
            SHAPE_FIX_MIN_TOLERANCE,
            SHAPE_FIX_MAX_TOLERANCE,
            Some(ctx),
        )
    {
        status.fixed = true;
        let _ = fix_shifted_wire(wire, face);
    }
    // `ShapeFix_Wire::Perform` (`cxx:414-420`): FixTails, then FixShifted.
    if modes.fix_tail_mode != 0
        && fix_tails(
            wire,
            modes.max_tail_angle_sine,
            modes.max_tail_width,
            SHAPE_FIX_MAX_TOLERANCE,
        )
    {
        status.fixed = true;
        let _ = fix_shifted_wire(wire, face);
    }
    // `ShapeFix_Wire::Perform` (`ShapeFix_Wire.cxx:462-470`): face overload,
    // not `CheckVertexTolerance(edge)` with `checkAll=true`.
    if need_fix(modes.fix_vertex_tolerance_mode, true) {
        for edge in stored_manifold_edges(wire) {
            fix_vertex_tolerance_edge_on_face(&edge, face);
        }
    }
    if crate::debug_flags::iges_trace_wire() {
        trace_wire("end-first", wire);
    }
    d_tail += stage.elapsed().as_secs_f64();
    if ft {
        let total = t_total.elapsed().as_secs_f64();
        W1_N.fetch_add(1, Ordering::Relaxed);
        W1_ORDER.fetch_add((d_order * 1e9) as u64, Ordering::Relaxed);
        W1_SMALL.fetch_add((d_small * 1e9) as u64, Ordering::Relaxed);
        W1_CONNECTED.fetch_add((d_connected * 1e9) as u64, Ordering::Relaxed);
        W1_EDGECURVES.fetch_add((d_edgecurves * 1e9) as u64, Ordering::Relaxed);
        W1_E_REV.fetch_add((d_e_rev * 1e9) as u64, Ordering::Relaxed);
        W1_E_ADDPC.fetch_add((d_e_addpc * 1e9) as u64, Ordering::Relaxed);
        W1_E_ADD3D.fetch_add((d_e_add3d * 1e9) as u64, Ordering::Relaxed);
        W1_E_SEAM.fetch_add((d_e_seam * 1e9) as u64, Ordering::Relaxed);
        W1_SAMEPARAM.fetch_add((d_sameparam * 1e9) as u64, Ordering::Relaxed);
        W1_TAIL.fetch_add((d_tail * 1e9) as u64, Ordering::Relaxed);
        W1_TOTAL.fetch_add((total * 1e9) as u64, Ordering::Relaxed);
        let n = W1_N.load(Ordering::Relaxed);
        let secs = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        if n % 250 == 0 {
            eprintln!(
                "DOGS_FIX1 wires={} order={:.2}s small={:.2}s connected={:.2}s edgecurves={:.2}s sameparam={:.2}s tail={:.2}s total={:.2}s",
                n,
                secs(&W1_ORDER),
                secs(&W1_SMALL),
                secs(&W1_CONNECTED),
                secs(&W1_EDGECURVES),
                secs(&W1_SAMEPARAM),
                secs(&W1_TAIL),
                secs(&W1_TOTAL)
            );
            eprintln!(
                "DOGS_FIX1e rev={:.2}s addpc={:.2}s add3d={:.2}s seam+shifted={:.2}s",
                secs(&W1_E_REV),
                secs(&W1_E_ADDPC),
                secs(&W1_E_ADD3D),
                secs(&W1_E_SEAM)
            );
        }
    }
    status
}


/// Status bits `ShapeFix_Face::Perform` reads from the second wire round
/// (`ShapeFix_Face.cxx:565-590`).
#[derive(Clone, Copy, Debug, Default)]
pub struct WireSecondRoundStatus {
    /// `StatusLacking|SelfIntersection|Notches|FixTails` any `DONE`
    /// (`cxx:568-571`).
    pub fixed: bool,
    /// `StatusRemovedSegment` (`cxx:587-590`).
    pub removed_segment: bool,
}

/// Post-seam wire round of `ShapeFix_Face::Perform` (`ShapeFix_Face.cxx:508-627`).
///
/// `cxx:513-520` forces `FixSmall`, `FixConnected`, `FixEdgeCurves`, and
/// `FixDegenerated` off, then calls `ShapeFix_Wire::Perform`. With those
/// modes off, `Perform` (`ShapeFix_Wire.cxx:297-482`) still runs FixReorder,
/// FixNotchedEdges (`FixTailMode` is 0 on STEP, `cxx:400`), FixTails when
/// `FixTailMode != 0` (`cxx:414`), FixSelfIntersection (`myClosedMode` is
/// true, `cxx:171` and `cxx:428`) followed by another `FixReorder`
/// (`cxx:441`), FixLacking (`cxx:448`), and `FixVertexTolerance(edge, face)`
/// (`cxx:462-470`).
pub fn perform_wire_second_round(
    wire: &mut Wire,
    face: &Face,
    preci: f64,
    ctx: &mut crate::shape_fix_compose_shell::SharedReShape,
    modes: &WireFixModes,
) -> WireSecondRoundStatus {
    let mut status = WireSecondRoundStatus::default();
    let ft = crate::debug_flags::do_s_fix_time();
    let t_all = std::time::Instant::now();
    let t_reorder = std::time::Instant::now();
    // `cxx:316-328` again at the start of the second `Perform`.
    let mut reorder_ok = check_order_3d_closed(wire, modes.closed_mode);
    if need_fix(modes.fix_reorder_mode, !reorder_ok) {
        let (ok, _) = fix_reorder_wire_3d_closed(wire, modes.closed_mode);
        reorder_ok = ok;
    }
    let d_reorder = t_reorder.elapsed().as_secs_f64();
    if crate::debug_flags::zz_siwire() {
        let edges = stored_manifold_edges(wire);
        let ranges: Vec<(f64, f64)> = edges
            .iter()
            .map(|e| crate::boptools_2d::curve_on_surface_oriented(e, face, false).map(|(_, a, b)| (a, b)).unwrap_or((f64::NAN, f64::NAN)))
            .collect();
        if ranges.iter().any(|(_, b)| (*b - 2.3373040500000002).abs() < 1e-9) {
            eprintln!(
                "SIWIRE nb={} reorder_ok={} closed={} selfInt={} interEdges={} lacking={} ranges={:?}",
                edges.len(),
                reorder_ok as i32,
                modes.closed_mode as i32,
                modes.fix_self_intersection_mode,
                modes.fix_intersecting_edges_mode,
                modes.fix_lacking_mode,
                ranges
            );
            let inter = fix_self_intersection(
                wire,
                face,
                preci,
                need_fix(modes.fix_intersecting_edges_mode, true),
                modes.topo_mode,
                Some(ctx),
            );
            eprintln!(
                "SIWIRE after inter done={} removed={}",
                inter.done as i32, inter.removed_segment as i32
            );
            let after: Vec<(f64, f64)> = stored_manifold_edges(wire)
                .iter()
                .map(|e| crate::boptools_2d::curve_on_surface_oriented(e, face, false).map(|(_, a, b)| (a, b)).unwrap_or((f64::NAN, f64::NAN)))
                .collect();
            eprintln!("SIWIRE after ranges={:?}", after);
        }
    }
    let t_notched = std::time::Instant::now();
    if modes.fix_tail_mode <= 0
        && need_fix(modes.fix_notched_edges_mode, reorder_ok)
        && fix_notched_edges(
            wire,
            face,
            SHAPE_FIX_MIN_TOLERANCE,
            SHAPE_FIX_MAX_TOLERANCE,
            Some(ctx),
        )
    {
        status.fixed = true;
        let _ = fix_shifted_wire(wire, face);
    }
    let d_notched = t_notched.elapsed().as_secs_f64();
    let t_tails = std::time::Instant::now();
    if modes.fix_tail_mode != 0
        && fix_tails(
            wire,
            modes.max_tail_angle_sine,
            modes.max_tail_width,
            SHAPE_FIX_MAX_TOLERANCE,
        )
    {
        status.fixed = true;
        let _ = fix_shifted_wire(wire, face);
    }
    let d_tails = t_tails.elapsed().as_secs_f64();
    // `cxx:428-443`: FixSelfIntersection under
    // `NeedFix(myFixSelfIntersectionMode, myClosedMode)`, with the
    // adjacent-edge arm forced off while `ReorderOK` is false.
    let t_self = std::time::Instant::now();
    let mut inter = FixSelfIntersectionResult {
        done: false,
        removed_segment: false,
    };
    if need_fix(modes.fix_self_intersection_mode, modes.closed_mode) {
        let intersecting_edges = if modes.fix_intersecting_edges_mode == FIX_OR_NOT && !reorder_ok {
            NOT_FIX
        } else {
            modes.fix_intersecting_edges_mode
        };
        inter = fix_self_intersection(
            wire,
            face,
            preci,
            need_fix(intersecting_edges, true),
            modes.topo_mode,
            Some(ctx),
        );
        // `cxx:440`: unconditional `FixReorder()`; does **not** rewrite
        // `ReorderOK` (`cxx:449` still uses the pre-self-intersection value).
        let _ = fix_reorder_wire_3d_closed(wire, modes.closed_mode);
    }
    status.fixed |= inter.done;
    status.removed_segment = inter.removed_segment;
    let d_self = t_self.elapsed().as_secs_f64();
    let t_lacking = std::time::Instant::now();
    if need_fix(modes.fix_lacking_mode, reorder_ok) {
        status.fixed |= fix_lacking_all(
            wire,
            face,
            false,
            preci,
            SHAPE_FIX_MAX_TOLERANCE,
            modes.topo_mode,
        );
    } else if crate::debug_flags::do_s_lacking_trace() {
        eprintln!(
            "LACKING skip nb={} reorder_ok={} mode={}",
            stored_manifold_edges(wire).len(),
            reorder_ok,
            modes.fix_lacking_mode
        );
    }
    let d_lacking = t_lacking.elapsed().as_secs_f64();
    let t_vtol = std::time::Instant::now();
    if need_fix(modes.fix_vertex_tolerance_mode, true) {
        for edge in stored_manifold_edges(wire) {
            fix_vertex_tolerance_edge_on_face(&edge, face);
        }
    }
    let d_vtol = t_vtol.elapsed().as_secs_f64();
    if ft {
        let total = t_all.elapsed().as_secs_f64();
        W2_N.fetch_add(1, Ordering::Relaxed);
        W2_REORDER.fetch_add((d_reorder * 1e9) as u64, Ordering::Relaxed);
        W2_NOTCHED.fetch_add((d_notched * 1e9) as u64, Ordering::Relaxed);
        W2_TAILS.fetch_add((d_tails * 1e9) as u64, Ordering::Relaxed);
        W2_SELF.fetch_add((d_self * 1e9) as u64, Ordering::Relaxed);
        W2_LACKING.fetch_add((d_lacking * 1e9) as u64, Ordering::Relaxed);
        W2_VTOL.fetch_add((d_vtol * 1e9) as u64, Ordering::Relaxed);
        W2_TOTAL.fetch_add((total * 1e9) as u64, Ordering::Relaxed);
        let n = W2_N.load(Ordering::Relaxed);
        let secs = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        if n % 250 == 0 {
            eprintln!(
                "DOGS_FIX2 wires={} reorder={:.2}s notched={:.2}s tails={:.2}s self={:.2}s lacking={:.2}s vtol={:.2}s total={:.2}s",
                n,
                secs(&W2_REORDER),
                secs(&W2_NOTCHED),
                secs(&W2_TAILS),
                secs(&W2_SELF),
                secs(&W2_LACKING),
                secs(&W2_VTOL),
                secs(&W2_TOTAL)
            );
        }
    }
    if crate::debug_flags::iges_trace_wire() {
        trace_wire("end-second", wire);
    }
    status
}


/// `ShapeFix_Wire::Perform` with `ClearModes` (`ShapeFix_Wire.cxx:167-201`,
/// `:297-482`). This is the naked constructor used by
/// `IGESControl_IGESBoundary::Transfer` (`cxx:484-488`), not the face round
/// that forces `FixSmall` on and `FixLacking` / `FixSelfIntersection` off.
///
/// `myTopoMode` is false, so `FixSmall` does not run. `myFixTailMode` is 0,
/// so `FixTails` does not run. `Context()` is null, so the singularity split
/// inside `FixEdgeCurves` (`cxx:676`) does not run. `precision` is both
/// `SetPrecision` and `SetMaxTolerance` (`cxx:137-139`).
pub fn perform_wire_constructor_defaults(wire: &mut Wire, face: &Face, precision: f64) {
    // `ShapeFix_Wire::ShapeFix_Wire()` -> `ClearModes()`
    // (`ShapeFix_Wire.cxx:167-201`): every mode at `-1` / `0`.
    let modes = WireFixModes::default();
    let mut fixed = false;
    let reorder_ok = fix_reorder_wire(wire, face);
    if need_fix(modes.fix_connected_mode, reorder_ok) {
        fixed |= fix_connected_all(wire, precision, precision);
    }
    let mut cache = crate::pcurve_full::ProjectorCache::new();
    let edges = stored_manifold_edges(wire);
    let seams = seam_flags(&edges);
    // `cxx:618-633` / `cxx:636-650` / `cxx:866-880` / `cxx:920-936`.
    if need_fix(modes.fix_edge_curves_mode, true) {
        if need_fix(modes.fix_reversed2d_mode, true) {
            let mut sfe = crate::shhealing::ShapeFixEdge::new();
            for edge in &edges {
                fixed |= sfe.fix_reversed_2d(edge, &face.0);
            }
        }
        if need_fix(modes.fix_remove_pcurve_mode, false) {
            let mut sfe = crate::shhealing::ShapeFixEdge::new();
            for edge in &edges {
                fixed |= sfe.fix_remove_pcurve(edge, face);
            }
        }
        if need_fix(modes.fix_add_pcurve_mode, true) {
            for (i, edge) in edges.iter().enumerate() {
                let is_seam = seams[i];
                let _ = fix_add_pcurve(edge, face, is_seam, precision, &mut cache);
            }
        }
        if need_fix(modes.fix_remove_curve3d_mode, false) {
            let mut sfe = crate::shhealing::ShapeFixEdge::new();
            for edge in stored_manifold_edges(wire) {
                fixed |= sfe.fix_remove_curve3d(&edge);
            }
        }
        if need_fix(modes.fix_seam_mode, false) {
            let nb = stored_manifold_edges(wire).len();
            for i in 1..=nb {
                fixed |= fix_seam(wire, face, i, precision);
            }
        }
    }
    if reorder_ok {
        // `ShapeFix_Wire.cxx:939-951`: `FixEdgeCurves` runs `FixShifted()` and
        // folds `LastFixStatus(DONE)` into `myStatusEdgeCurves` as `DONE7`;
        // `FixEdgeCurves` then returns `StatusEdgeCurves(DONE)` (`cxx:1029`).
        // The `bool` returned by `FixShifted` itself is discarded there, so the
        // `fixed` flag follows the status bit, not the return value.
        fixed |= fix_shifted_outcome(wire, face).status.done();
    }
    let edges = stored_manifold_edges(wire);
    let seams = seam_flags(&edges);
    let reg = GeometryRegistry::global();
    for (i, edge) in edges.iter().enumerate() {
        if let Some((c2d, fp2d, lp2d)) = curve_on_surface_oriented(edge, face, false) {
            let (first, last) = BRepTool::edge_parameters(edge);
            if first.is_finite() && last.is_finite() {
                if (first - fp2d).abs() > PCONFUSION || (last - lp2d).abs() > PCONFUSION {
                    reg.set_same_range(&edge.0, false);
                } else if !check_pcurve_range(first, last, c2d.as_ref()) {
                    let is_seam = seams[i];
                    reg.remove_pcurves_on_surface(&edge.0, &face.0);
                    let _ = fix_add_pcurve(edge, face, is_seam, precision, &mut cache);
                }
            }
        }
        // `ShapeFix_Wire::FixEdgeCurves` (`ShapeFix_Wire.cxx:953-1005`). This
        // arm IS enabled here, unlike the two face-wire drivers whose preset
        // carries `fix_same_parameter_mode = 0`: this is the naked
        // `ShapeFix_Wire` of `IGESControl_IGESBoundary::Transfer`, built
        // through the `ClearModes` constructor (`ShapeFix_Wire.cxx:167-202`),
        // which leaves `myFixSameParameterMode = -1` (`cxx:185`), so
        // `NeedFix(-1)` is true (`ShapeFix_Root.lxx:100-104`). The face path
        // instead inherits the operator's `FixShape.FixEdgeSameParameterMode =
        // 0` (`ShapeProcess_OperLibrary.cxx:857`), see
        // `WireFixModes::step_face`.
        if need_fix(modes.fix_same_parameter_mode, true) {
            fix_same_parameter(edge, face);
        }
    }
    if need_fix(modes.fix_vertex_tolerance_mode, true) {
        for edge in stored_manifold_edges(wire) {
            fix_vertex_tolerance_edge_on_face(&edge, face);
        }
    }
    if need_fix(modes.fix_degenerated_mode, true) {
        fixed |= fix_degenerated_all(wire, face, precision);
    }
    if modes.fix_tail_mode <= 0
        && need_fix(modes.fix_notched_edges_mode, reorder_ok)
        && fix_notched_edges(wire, face, SHAPE_FIX_MIN_TOLERANCE, precision, None)
    {
        fixed = true;
    }
    if modes.fix_tail_mode != 0
        && fix_tails(
            wire,
            modes.max_tail_angle_sine,
            modes.max_tail_width,
            precision.max(SHAPE_FIX_MAX_TOLERANCE),
        )
    {
        fixed = true;
    }
    if reorder_ok && fixed {
        let _ = fix_shifted_wire(wire, face);
    }
    if need_fix(modes.fix_self_intersection_mode, modes.closed_mode) {
        let intersecting_edges = if modes.fix_intersecting_edges_mode == FIX_OR_NOT && !reorder_ok {
            NOT_FIX
        } else {
            modes.fix_intersecting_edges_mode
        };
        let _ = fix_self_intersection(
            wire,
            face,
            precision,
            need_fix(intersecting_edges, true),
            modes.topo_mode,
            None,
        );
        // `cxx:440`: unconditional; `ReorderOK` for FixLacking stays pre-value.
        let _ = fix_reorder_wire(wire, face);
    }
    if need_fix(modes.fix_lacking_mode, reorder_ok) {
        let _ = fix_lacking_all(wire, face, false, precision, precision, modes.topo_mode);
    }
    if need_fix(modes.fix_vertex_tolerance_mode, true) {
        for edge in stored_manifold_edges(wire) {
            fix_vertex_tolerance_edge_on_face(&edge, face);
        }
    }
    if crate::debug_flags::iges_trace_wire() {
        trace_wire("end-ctor", wire);
    }
}

