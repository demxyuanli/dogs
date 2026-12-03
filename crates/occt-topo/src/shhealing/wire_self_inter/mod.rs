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
