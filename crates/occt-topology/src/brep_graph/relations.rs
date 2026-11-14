//! Topology relation tables for BRepGraph incidence storage.
//!
//! Source: `BRepGraphInc_Relations.hxx`.

use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, WireRefId,
};
use super::{CoEdgeId, EdgeId};

/// `FaceRelations` (`hxx:31-36`).
#[derive(Debug, Clone, Default)]
pub struct FaceRelations {
    pub wire_ref_ids: Vec<WireRefId>,
    pub parent_face_ref_ids: Vec<FaceRefId>,
}

/// `WireRelations` (`hxx:39-43`).
#[derive(Debug, Clone, Default)]
pub struct WireRelations {
    pub coedge_ids: Vec<CoEdgeId>,
    pub parent_wire_ref_ids: Vec<WireRefId>,
}

/// `EdgeRelations` (`hxx:46-49`).
#[derive(Debug, Clone, Default)]
pub struct EdgeRelations {
    pub coedge_ids: Vec<CoEdgeId>,
}

/// `ShellRelations` (`hxx:52-56`).
#[derive(Debug, Clone, Default)]
pub struct ShellRelations {
    pub face_ref_ids: Vec<FaceRefId>,
    pub parent_shell_ref_ids: Vec<ShellRefId>,
}

/// `SolidRelations` (`hxx:59-63`).
#[derive(Debug, Clone, Default)]
pub struct SolidRelations {
    pub shell_ref_ids: Vec<ShellRefId>,
    pub parent_solid_ref_ids: Vec<SolidRefId>,
}

/// `CompoundRelations` (`hxx:66-69`).
#[derive(Debug, Clone, Default)]
pub struct CompoundRelations {
    pub child_ref_ids: Vec<ChildRefId>,
}

/// `CompSolidRelations` (`hxx:72-76`).
#[derive(Debug, Clone, Default)]
pub struct CompSolidRelations {
    pub solid_ref_ids: Vec<SolidRefId>,
}

/// `VertexRelations` (`hxx:79-82`).
#[derive(Debug, Clone, Default)]
pub struct VertexRelations {
    pub edge_ids: Vec<EdgeId>,
}

/// `ProductRelations` (`hxx:85-89`).
#[derive(Debug, Clone, Default)]
pub struct ProductRelations {
    pub occurrence_ref_ids: Vec<OccurrenceRefId>,
}

/// `OccurrenceRelations` (`hxx:92-96`).
#[derive(Debug, Clone, Default)]
pub struct OccurrenceRelations {
    pub parent_occurrence_ref_ids: Vec<OccurrenceRefId>,
}

pub(crate) fn append_unique_id<T: PartialEq>(ids: &mut Vec<T>, id: T) {
    if !ids.iter().any(|x| *x == id) {
        ids.push(id);
    }
}
