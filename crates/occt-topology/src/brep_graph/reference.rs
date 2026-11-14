//! Managed reference entry structs for incidence-table storage.
//!
//! Source: `BRepGraphInc_Reference.hxx`.

use occt_core::toploc::TopLocLocation;

use super::node_id::NodeId;
use super::parity_orientation::ParityOrientation;
use super::{
    CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId, VertexId,
    WireId,
};

/// `BRepGraphInc::BaseRef` (`hxx:40-48`).
#[derive(Debug, Clone, Copy, Default)]
pub struct BaseRef {
    pub uid: u32,
}

/// `ShellRef` (`hxx:51-58`).
#[derive(Debug, Clone, Copy, Default)]
pub struct ShellRef {
    pub base: BaseRef,
    pub parent_solid_id: SolidId,
    pub child_shell_id: ShellId,
    pub orientation: ParityOrientation,
}

/// `FaceRef` (`hxx:61-68`).
#[derive(Debug, Clone, Copy, Default)]
pub struct FaceRef {
    pub base: BaseRef,
    pub parent_shell_id: ShellId,
    pub child_face_id: FaceId,
    pub orientation: ParityOrientation,
}

/// `WireRef` (`hxx:71-78`).
#[derive(Debug, Clone, Copy, Default)]
pub struct WireRef {
    pub base: BaseRef,
    pub parent_face_id: FaceId,
    pub child_wire_id: WireId,
    pub orientation: ParityOrientation,
}

/// `VertexRef` (`hxx:81-88`).
#[derive(Debug, Clone, Copy, Default)]
pub struct VertexRef {
    pub base: BaseRef,
    pub child_vertex_id: VertexId,
    pub parent_edge_id: EdgeId,
    pub orientation: ParityOrientation,
}

/// `SolidRef` (`hxx:91-98`).
#[derive(Debug, Clone, Copy, Default)]
pub struct SolidRef {
    pub base: BaseRef,
    pub parent_compsolid_id: CompSolidId,
    pub child_solid_id: SolidId,
    pub orientation: ParityOrientation,
}

/// `ChildRef` (`hxx:101-109`).
#[derive(Debug, Clone, Default)]
pub struct ChildRef {
    pub base: BaseRef,
    pub parent_compound_id: CompoundId,
    pub child_node_id: NodeId,
    pub orientation: ParityOrientation,
    pub local_location: TopLocLocation,
}

/// `OccurrenceRef` (`hxx:114-121`).
#[derive(Debug, Clone, Default)]
pub struct OccurrenceRef {
    pub base: BaseRef,
    pub parent_product_id: ProductId,
    pub child_occurrence_id: OccurrenceId,
    pub local_location: TopLocLocation,
}
