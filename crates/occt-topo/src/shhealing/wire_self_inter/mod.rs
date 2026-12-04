//! `ShapeAnalysis_Wire` self-intersection checks
//! (`ShapeAnalysis_Wire.cxx:1245-1542`).
//!
//! Both checks feed `ShapeFix_Wire::FixSelfIntersectingEdge`
//! (`ShapeFix_Wire.cxx:2708`) and `ShapeFix_Wire::FixIntersectingEdges`
//! (`ShapeFix_Wire.cxx:2966`, `:3271`): they intersect the edge pcurves with
//! `Geom2dInt_GInter` and hand back the `IntRes2d_IntersectionPoint` sequence
//! plus, per point, the 3D point the fix must move or split on.
//!
//! The two-curve checks reach the dedicated conic-conic overloads ported in
//! `occt_geom2d::geom2d_int` (see specs/_a3n00_gap_analysis.md 9.628);
//! `CheckSelfIntersectingEdge` uses the single-curve `Perform` overload, whose
//! conic arm (`IntCurve_IntCurveCurveGen.gxx:97-106`) intersects nothing by
//! construction and whose non-conic arm runs the polygon intersector ported and
//! wired into `Geom2dInt_GInter::perform_curve` (see
//! specs/_a3n00_gap_analysis.md 9.629 and 9.631).
//!
//! Split by concern; `shhealing` re-exports the module, so the surface seen by
//! `wire_self_inter_driver` is unchanged:
//!
//! * `self_intersecting_edge.rs` - `CheckSelfIntersectingEdge` and
//!                                 `point_on_edge`.
//! * `intersecting_edges.rs`     - `CheckIntersectingEdges`.
//! * `intersection_helpers.rs`   - deviation, vertex/edge tolerance updates and
//!                                 the `FixIntersectingEdgesStatus` out-params.
//! * `intersection_fix.rs`       - `FixIntersectingEdges`.

use super::prelude::*;

use occt_core::gp::{GpDir, GpLin, GpPnt, GpVec};
use occt_core::intres2d::{IntRes2dDomain, IntRes2dIntersectionPoint, IntRes2dPosition};
use occt_core::precision::PCONFUSION;
use occt_geom::Surface;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_int::Geom2dIntGInter;

use crate::abs::Orientation;
use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_tool::BRepTool;
use crate::shhealing::wire_fix::{
    copy_replace_vertices_with, first_vertex, fix_same_parameter, last_vertex, stored_manifold_edges,
    vertices_coincide, wire_set_edge_composed, SHAPE_FIX_MAX_TOLERANCE,
};
use super::split_tool::cut_edge;
use crate::shape_fix_compose_shell::ReShape;

mod intersecting_edges;
mod intersection_fix;
mod intersection_helpers;
mod self_intersecting_edge;

pub use intersecting_edges::*;
pub use intersection_fix::*;
pub use intersection_helpers::*;
pub use self_intersecting_edge::*;

/// `double tolint = 1.0e-10;` (`ShapeAnalysis_Wire.cxx:1296`, `:1426`, `:1612`).
pub(in crate::shhealing) const TOLINT: f64 = 1.0e-10;

// Diagnostic only (DOGS_FIX_TIME): the two checks below cost 13.55 s
// (`CheckSelfIntersectingEdge`) and 17.81 s (`CheckIntersectingEdges`) of the
// Ai-14R read, so the wire-edge list, the pcurve lookup and the 2D intersector
// are timed apart. OCCT re-reads the pcurve through `sae.PCurve(edge, myFace,
// ...)` on every call too (`ShapeAnalysis_Wire.cxx:1287`, `:1401-1402`), so a
// disproportion here is a port cost, not extra control flow.
pub(in crate::shhealing) mod sic_time {
    use std::sync::atomic::{AtomicU64, Ordering};

    pub(in crate::shhealing) static N: AtomicU64 = AtomicU64::new(0);
    pub(in crate::shhealing) static T_EDGES: AtomicU64 = AtomicU64::new(0);
    pub(in crate::shhealing) static T_PCURVE: AtomicU64 = AtomicU64::new(0);
    pub(in crate::shhealing) static T_INTER: AtomicU64 = AtomicU64::new(0);

    pub(in crate::shhealing) fn on() -> bool {
        crate::debug_flags::do_s_fix_time()
    }

    pub(in crate::shhealing) fn add(c: &AtomicU64, t: std::time::Instant) {
        if on() {
            c.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
    }

    pub(in crate::shhealing) fn dump() {
        if !on() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        eprintln!(
            "DOGS_SICHK calls={} edges={:.2}s pcurve={:.2}s inter={:.2}s",
            N.load(Ordering::Relaxed),
            s(&T_EDGES),
            s(&T_PCURVE),
            s(&T_INTER)
        );
    }
}

/// Same stage split for `CheckIntersectingEdges` (`cxx:1360-1542`).
pub(in crate::shhealing) mod ie_time {    use std::sync::atomic::{AtomicU64, Ordering};

    pub(in crate::shhealing) static N: AtomicU64 = AtomicU64::new(0);
    pub(in crate::shhealing) static T_EDGES: AtomicU64 = AtomicU64::new(0);
    pub(in crate::shhealing) static T_PCURVE: AtomicU64 = AtomicU64::new(0);
    pub(in crate::shhealing) static T_INTER: AtomicU64 = AtomicU64::new(0);

    pub(in crate::shhealing) fn on() -> bool {
        crate::debug_flags::do_s_fix_time()
    }

    pub(in crate::shhealing) fn add(c: &AtomicU64, t: std::time::Instant) {
        if on() {
            c.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
    }

    pub(in crate::shhealing) fn dump() {
        if !on() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        eprintln!(
            "DOGS_IECHK calls={} edges={:.2}s pcurve={:.2}s inter={:.2}s",
            N.load(Ordering::Relaxed),
            s(&T_EDGES),
            s(&T_PCURVE),
            s(&T_INTER)
        );
    }
}

/// Print both self-intersection check stage splits.
pub fn dump_self_inter_check_time() {
    sic_time::dump();
    ie_time::dump();
}
