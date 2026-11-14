//! Private lookup helpers from `BRepGraph_Tool.cxx` anonymous namespace.

use crate::abs::Orientation;

use super::super::graph::BRepGraph;
use super::super::node_id::NodeKind;
use super::super::parity_orientation::ParityOrientation;
use super::super::ref_id::{FaceRefId, ShellRefId, WireRefId};
use super::super::rep_id::RepKind;
use super::super::{CoEdgeId, EdgeId, FaceId, ShellId, WireId};

/// `faceOf` (`BRepGraph_Tool.cxx:83-91`).
pub(super) fn face_of(graph: &BRepGraph, face_ref: FaceRefId) -> FaceId {
    let storage = graph.storage();
    if !face_ref.is_valid_in(storage.nb_face_refs())
        || storage.is_ref_removed(face_ref.to_ref_id())
    {
        return FaceId::invalid();
    }
    let face = storage.face_ref(face_ref).child_face_id;
    if face.is_valid_in(storage.nb(NodeKind::Face)) && !storage.is_node_removed(face.to_node_id())
    {
        face
    } else {
        FaceId::invalid()
    }
}

/// `wireOf` (`BRepGraph_Tool.cxx:93-101`).
pub(super) fn wire_of(graph: &BRepGraph, wire_ref: WireRefId) -> WireId {
    let storage = graph.storage();
    if !wire_ref.is_valid_in(storage.nb_wire_refs())
        || storage.is_ref_removed(wire_ref.to_ref_id())
    {
        return WireId::invalid();
    }
    let wire = storage.wire_ref(wire_ref).child_wire_id;
    if wire.is_valid_in(storage.nb(NodeKind::Wire)) && !storage.is_node_removed(wire.to_node_id())
    {
        wire
    } else {
        WireId::invalid()
    }
}

/// `shellOf` (`BRepGraph_Tool.cxx:103-111`).
pub(super) fn shell_of(graph: &BRepGraph, shell_ref: ShellRefId) -> ShellId {
    let storage = graph.storage();
    if !shell_ref.is_valid_in(storage.nb_shell_refs())
        || storage.is_ref_removed(shell_ref.to_ref_id())
    {
        return ShellId::invalid();
    }
    let shell = storage.shell_ref(shell_ref).child_shell_id;
    if shell.is_valid_in(storage.nb(NodeKind::Shell))
        && !storage.is_node_removed(shell.to_node_id())
    {
        shell
    } else {
        ShellId::invalid()
    }
}

/// `CoEdgeLookupContent` (`BRepGraph_Tool.cxx:118-122`).
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum CoEdgeLookupContent {
    Any,
    WithPCurve,
}

/// `matchesLookupContent` (`BRepGraph_Tool.cxx:124-131`).
fn matches_lookup_content(
    graph: &BRepGraph,
    coedge_id: CoEdgeId,
    content: CoEdgeLookupContent,
) -> bool {
    if content == CoEdgeLookupContent::Any {
        return true;
    }
    let storage = graph.storage();
    let def = storage.coedge(coedge_id);
    def.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
        && !storage.is_rep_removed(RepKind::CoEdgeCurve2D, def.curve2d_rep_id.index)
}

/// `findCoEdgeId` without orientation (`BRepGraph_Tool.cxx:133-156`).
pub(super) fn find_coedge_id(
    graph: &BRepGraph,
    edge: EdgeId,
    face: FaceId,
    content: CoEdgeLookupContent,
) -> CoEdgeId {
    let storage = graph.storage();
    if !edge.is_valid_in(storage.nb(NodeKind::Edge)) || !face.is_valid_in(storage.nb(NodeKind::Face))
    {
        return CoEdgeId::invalid();
    }
    for &coedge_id in &storage.edge_relations(edge).coedge_ids {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            continue;
        }
        let def = storage.coedge(coedge_id);
        if def.child_edge_id == edge
            && def.face_id == face
            && matches_lookup_content(graph, coedge_id, content)
        {
            return coedge_id;
        }
    }
    CoEdgeId::invalid()
}

/// `findCoEdgeId` with orientation preference (`BRepGraph_Tool.cxx:158-191`).
pub(super) fn find_coedge_id_oriented(
    graph: &BRepGraph,
    edge: EdgeId,
    face: FaceId,
    orientation: Orientation,
    content: CoEdgeLookupContent,
) -> CoEdgeId {
    let storage = graph.storage();
    if !edge.is_valid_in(storage.nb(NodeKind::Edge)) || !face.is_valid_in(storage.nb(NodeKind::Face))
    {
        return CoEdgeId::invalid();
    }
    let mut first_match = CoEdgeId::invalid();
    let want = match orientation {
        Orientation::Forward => Some(ParityOrientation::forward()),
        Orientation::Reversed => Some(ParityOrientation::reversed()),
        // CoEdgeDef stores ParityOrientation only (F/R); INTERNAL/EXTERNAL never match.
        Orientation::Internal | Orientation::External => None,
    };
    for &coedge_id in &storage.edge_relations(edge).coedge_ids {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            continue;
        }
        let def = storage.coedge(coedge_id);
        if def.child_edge_id != edge
            || def.face_id != face
            || !matches_lookup_content(graph, coedge_id, content)
        {
            continue;
        }
        if !first_match.is_valid() {
            first_match = coedge_id;
        }
        if want.is_some_and(|w| def.orientation == w) {
            return coedge_id;
        }
    }
    first_match
}
