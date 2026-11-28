//! Read-path phase instrumentation (RECORD_PHASE) - diagnostic only.
//!
//! RECORD_PHASE=1 makes read_step print the per-item line its
//! resolve_representation loop already emits, plus the per-shell, per-solid,
//! ShapeFix and EncodeRegularity segments added here. The state kept in this
//! module is:
//!
//! * the entity id of the representation item currently being resolved, so a
//!   nested print (shell / solid / heal) can name its root without threading an
//!   id through every translator signature;
//! * the loop / edge sub-totals below, which translate_face samples at shell
//!   start and diffs at shell end.
//!
//! Nothing here runs unless the env var was set at process start; the counters
//! cost one relaxed add per call when enabled and one Option check when not.

use std::cell::Cell;
use std::sync::atomic::{AtomicU64, Ordering};

thread_local! {
    static CURRENT_ITEM: Cell<usize> = Cell::new(0);
}

/// RECORD_PHASE set (cached at first use).
pub(in crate::step) fn phase_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("RECORD_PHASE").is_some())
}

/// Entity id of the representation item currently being resolved (0 outside
/// one).
pub(in crate::step) fn current_item() -> usize {
    CURRENT_ITEM.with(Cell::get)
}

/// Sets the current item id, returning the previous one for the caller to
/// restore.
pub(in crate::step) fn set_current_item(id: usize) -> usize {
    CURRENT_ITEM.replace(id)
}

static LOOP_BIND: AtomicU64 = AtomicU64::new(0);
static LOOP_EDGES: AtomicU64 = AtomicU64::new(0);
static LOOP_WIRE: AtomicU64 = AtomicU64::new(0);
static EDGE_VERT: AtomicU64 = AtomicU64::new(0);
static EDGE_CURVE: AtomicU64 = AtomicU64::new(0);
static EDGE_PROJ: AtomicU64 = AtomicU64::new(0);
static EDGE_MAKE: AtomicU64 = AtomicU64::new(0);

/// Loop / edge counters, sampled before and after one shell so the diff is
/// that shell's own work rather than the file total.
#[derive(Clone, Copy, Default)]
pub(in crate::step) struct PhaseSample {
    loop_bind: u64,
    loop_edges: u64,
    loop_wire: u64,
    edge_vert: u64,
    edge_curve: u64,
    edge_proj: u64,
    edge_make: u64,
}

pub(in crate::step) fn sample() -> PhaseSample {
    PhaseSample {
        loop_bind: LOOP_BIND.load(Ordering::Relaxed),
        loop_edges: LOOP_EDGES.load(Ordering::Relaxed),
        loop_wire: LOOP_WIRE.load(Ordering::Relaxed),
        edge_vert: EDGE_VERT.load(Ordering::Relaxed),
        edge_curve: EDGE_CURVE.load(Ordering::Relaxed),
        edge_proj: EDGE_PROJ.load(Ordering::Relaxed),
        edge_make: EDGE_MAKE.load(Ordering::Relaxed),
    }
}

/// Seconds since the sample, in the order
/// [loop_bind, loop_edges, loop_wire, edge_vert, edge_curve, edge_proj, edge_make].
pub(in crate::step) fn since(s: &PhaseSample) -> [f64; 7] {
    let d = |now: u64, then: u64| now.saturating_sub(then) as f64 / 1e9;
    [
        d(LOOP_BIND.load(Ordering::Relaxed), s.loop_bind),
        d(LOOP_EDGES.load(Ordering::Relaxed), s.loop_edges),
        d(LOOP_WIRE.load(Ordering::Relaxed), s.loop_wire),
        d(EDGE_VERT.load(Ordering::Relaxed), s.edge_vert),
        d(EDGE_CURVE.load(Ordering::Relaxed), s.edge_curve),
        d(EDGE_PROJ.load(Ordering::Relaxed), s.edge_proj),
        d(EDGE_MAKE.load(Ordering::Relaxed), s.edge_make),
    ]
}

#[derive(Clone, Copy)]
pub(in crate::step) enum PhaseKind {
    LoopBind,
    LoopEdges,
    LoopWire,
    EdgeVert,
    EdgeCurve,
    EdgeProj,
    EdgeMake,
}

pub(in crate::step) fn add(kind: PhaseKind, start: Option<std::time::Instant>) {
    let Some(t) = start else { return };
    let ns = t.elapsed().as_nanos() as u64;
    let counter = match kind {
        PhaseKind::LoopBind => &LOOP_BIND,
        PhaseKind::LoopEdges => &LOOP_EDGES,
        PhaseKind::LoopWire => &LOOP_WIRE,
        PhaseKind::EdgeVert => &EDGE_VERT,
        PhaseKind::EdgeCurve => &EDGE_CURVE,
        PhaseKind::EdgeProj => &EDGE_PROJ,
        PhaseKind::EdgeMake => &EDGE_MAKE,
    };
    counter.fetch_add(ns, Ordering::Relaxed);
}
