//! Incidence-table definition structs.
//!
//! Source: `BRepGraphInc_Definition.hxx`.

use occt_core::gp::GpPnt;

use super::node_id::NodeId;
use super::parity_orientation::ParityOrientation;
use super::ref_id::VertexRefId;
use super::rep_id::{
    CoEdgeCurve2DRepId, CoEdgePolygon2DRepId, CoEdgePolygonOnTriRepId, EdgeCurve3DRepId,
    EdgePolygon3DRepId, FaceSurfaceRepId, FaceTriangulationRepId,
};
use super::{EdgeId, FaceId, WireId};

/// `BRepGraphInc::BaseDef` (`hxx:35-60`).
#[derive(Debug, Clone, Copy, Default)]
pub struct BaseDef {
    pub uid: u32,
    pub own_gen: u32,
    pub subtree_gen: u32,
    pub last_prop_wave: u32,
}

/// `VertexDef` (`hxx:63-72`).
#[derive(Debug, Clone, Copy)]
pub struct VertexDef {
    pub base: BaseDef,
    pub point: GpPnt,
    pub tolerance: f64,
}

impl Default for VertexDef {
    fn default() -> Self {
        Self {
            base: BaseDef::default(),
            point: GpPnt::zero(),
            tolerance: 0.0,
        }
    }
}

/// `EdgeDef` (`hxx:78-90`).
#[derive(Debug, Clone, Copy, Default)]
pub struct EdgeDef {
    pub base: BaseDef,
    pub curve3d_rep_id: EdgeCurve3DRepId,
    pub tolerance: f64,
    pub start_vertex_ref_id: VertexRefId,
    pub end_vertex_ref_id: VertexRefId,
    pub polygon3d_rep_id: EdgePolygon3DRepId,
}

/// `CoEdgeDef` (`hxx:98-110`).
#[derive(Debug, Clone, Copy, Default)]
pub struct CoEdgeDef {
    pub base: BaseDef,
    pub parent_wire_id: WireId,
    pub child_edge_id: EdgeId,
    pub face_id: FaceId,
    pub orientation: ParityOrientation,
    pub curve2d_rep_id: CoEdgeCurve2DRepId,
    pub polygon2d_rep_id: CoEdgePolygon2DRepId,
    pub polygon_on_tri_rep_id: CoEdgePolygonOnTriRepId,
}

/// `WireDef` (`hxx:114-117`).
#[derive(Debug, Clone, Copy, Default)]
pub struct WireDef {
    pub base: BaseDef,
}

/// `FaceDef` (`hxx:120-129`).
#[derive(Debug, Clone, Copy, Default)]
pub struct FaceDef {
    pub base: BaseDef,
    pub surface_rep_id: FaceSurfaceRepId,
    pub triangulation_rep_id: FaceTriangulationRepId,
    pub tolerance: f64,
}

/// `ShellDef` (`hxx:133-136`).
#[derive(Debug, Clone, Copy, Default)]
pub struct ShellDef {
    pub base: BaseDef,
}

/// `SolidDef` (`hxx:139-142`).
#[derive(Debug, Clone, Copy, Default)]
pub struct SolidDef {
    pub base: BaseDef,
}

/// `CompoundDef` (`hxx:145-148`).
#[derive(Debug, Clone, Copy, Default)]
pub struct CompoundDef {
    pub base: BaseDef,
}

/// `CompSolidDef` (`hxx:151-154`).
#[derive(Debug, Clone, Copy, Default)]
pub struct CompSolidDef {
    pub base: BaseDef,
}

/// `ProductDef` (`hxx:161-164`).
#[derive(Debug, Clone, Copy, Default)]
pub struct ProductDef {
    pub base: BaseDef,
}

/// `OccurrenceDef` (`hxx:171-176`).
#[derive(Debug, Clone, Copy, Default)]
pub struct OccurrenceDef {
    pub base: BaseDef,
    pub child_node_id: NodeId,
}

