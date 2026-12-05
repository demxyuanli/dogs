//! General geometric utilities - polyline simplification, planar polygon
//! predicates, mesh topology helpers.
//!
//! **UNPORTED (audit A14)**: this package is **not** an OCCT translation. It
//! holds port-local helpers whose OCCT counterparts live elsewhere:
//! `GCPnts_*`/`BRepMesh_*` (discretization and face meshing),
//! `GeomAPI_PointsToBSpline`/`math_*` (fitting), `IntTools`/`BOPTools_AlgoTools`
//! (planar predicates) and `BRepAlgoAPI_*` + `BOPAlgo_Builder` (booleans).
//!
//! 2026-12-05 (audit A14 follow-up): the port-local modules with **no** OCCT
//! counterpart and **no** caller were deleted - `csg.rs` (voxel boolean; OCCT
//! has no voxel boolean), `delaunay.rs` (Bowyer-Watson; OCCT 2D face meshing is
//! `BRepMesh_Delaun`, ported under `occt-topo/src/meshing/delaun`),
//! `triangulate.rs` (ear clipping; `Poly_MakeLoops`/`BRepMesh` instead),
//! `fit.rs` / `fit2.rs` (`GeomAPI_PointsToBSpline` / `math_PSO` instead) and
//! `polyline.rs` (adaptive sampling; `GCPnts_UniformDeflection` instead).
pub mod polygon_ops;
pub mod polyline_simplify;
pub mod mesh_analysis;
pub mod polygon_boolean;
pub mod curve_ops3d;
pub mod curve_frenet;
pub mod curve_interp3d;
