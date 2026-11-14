//! Cross-reference and relation consistency checks for BRepGraph_Validate.

use std::collections::{HashMap, HashSet};

use super::super::derived_state;
use super::super::graph::BRepGraph;
use super::super::node_id::NodeKind;
use super::super::{CoEdgeId, EdgeId, FaceId, ShellId, SolidId, WireId};
use super::{is_valid_node_id, push_error, ValidateIssue};

pub(crate) fn check_cross_reference_bounds(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();

    for i in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(i);
        let edge = storage.edge(edge_id);
        if edge.start_vertex_ref_id.is_valid() {
            let vref = storage.vertex_ref(edge.start_vertex_ref_id);
            let child = vref.child_vertex_id.to_node_id();
            if child.is_valid() && !is_valid_node_id(graph, child) {
                push_error(
                    issues,
                    edge_id.to_node_id(),
                    "EdgeDef.StartVertexRefId resolves to out-of-bounds ChildVertexId",
                );
            }
        }
        if edge.end_vertex_ref_id.is_valid() {
            let vref = storage.vertex_ref(edge.end_vertex_ref_id);
            let child = vref.child_vertex_id.to_node_id();
            if child.is_valid() && !is_valid_node_id(graph, child) {
                push_error(
                    issues,
                    edge_id.to_node_id(),
                    "EdgeDef.EndVertexRefId resolves to out-of-bounds ChildVertexId",
                );
            }
        }
    }

    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        let coedge = storage.coedge(coedge_id);
        if coedge.face_id.is_valid() && !is_valid_node_id(graph, coedge.face_id.to_node_id()) {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.FaceId out of bounds",
            );
        }
        if coedge.child_edge_id.is_valid()
            && !is_valid_node_id(graph, coedge.child_edge_id.to_node_id())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.ChildEdgeId out of bounds",
            );
        }
        if coedge.child_edge_id.is_valid() && coedge.face_id.is_valid() {
            let mut same_face = 0u32;
            let mut has_opposite = false;
            for &other_id in &storage.edge_relations(coedge.child_edge_id).coedge_ids {
                let other = storage.coedge(other_id);
                if other.face_id != coedge.face_id {
                    continue;
                }
                same_face += 1;
                if other_id != coedge_id && other.orientation != coedge.orientation {
                    has_opposite = true;
                }
            }
            if same_face > 2 {
                push_error(
                    issues,
                    coedge_id.to_node_id(),
                    "More than 2 CoEdges share the same (ChildEdgeId, FaceId)",
                );
            } else if same_face == 2 && !has_opposite {
                push_error(
                    issues,
                    coedge_id.to_node_id(),
                    "Seam pair CoEdges have the same Orientation",
                );
            }
        }
        if coedge.curve2d_rep_id.is_valid()
            && !coedge
                .curve2d_rep_id
                .is_valid_in(storage.nb_coedge_curves2d())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.Curve2DRepId out of bounds",
            );
        }
    }

    for i in 0..storage.nb(NodeKind::Wire) {
        let wire_id = WireId::new(i);
        for &coedge_id in &storage.wire_relations(wire_id).coedge_ids {
            if !is_valid_node_id(graph, coedge_id.to_node_id()) {
                push_error(
                    issues,
                    wire_id.to_node_id(),
                    "WireDef.CoEdgeUsage CoEdgeIdx out of bounds",
                );
            } else {
                let child = storage.coedge(coedge_id).child_edge_id;
                if child.is_valid() && !is_valid_node_id(graph, child.to_node_id()) {
                    push_error(
                        issues,
                        wire_id.to_node_id(),
                        "WireDef.CoEdgeUsage EdgeIdx out of bounds",
                    );
                }
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Shell) {
        let shell_id = ShellId::new(i);
        for &ref_id in &storage.shell_relations(shell_id).face_ref_ids {
            let face_id = storage.face_ref(ref_id).child_face_id;
            if face_id.is_valid() && !is_valid_node_id(graph, face_id.to_node_id()) {
                push_error(
                    issues,
                    shell_id.to_node_id(),
                    "ShellDef.FaceUsage FaceIdx out of bounds",
                );
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Solid) {
        let solid_id = SolidId::new(i);
        for &ref_id in &storage.solid_relations(solid_id).shell_ref_ids {
            let shell_id = storage.shell_ref(ref_id).child_shell_id;
            if shell_id.is_valid() && !is_valid_node_id(graph, shell_id.to_node_id()) {
                push_error(
                    issues,
                    solid_id.to_node_id(),
                    "SolidDef.ShellUsage ShellIdx out of bounds",
                );
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        for &ref_id in &storage.face_relations(face_id).wire_ref_ids {
            let wire_id = storage.wire_ref(ref_id).child_wire_id;
            if wire_id.is_valid() && !is_valid_node_id(graph, wire_id.to_node_id()) {
                push_error(
                    issues,
                    face_id.to_node_id(),
                    "FaceDef.WireUsage WireIdx out of bounds",
                );
            }
        }
    }
}

/// `checkRelationFaceCountCache` (`Validate.cxx:454-503`).
pub(crate) fn check_relation_face_count_cache(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for e in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(e);
        if storage.is_node_removed(edge_id.to_node_id()) {
            continue;
        }
        let mut unique_faces: HashSet<u32> = HashSet::new();
        for &coedge_id in &storage.edge_relations(edge_id).coedge_ids {
            if storage.is_node_removed(coedge_id.to_node_id()) {
                continue;
            }
            let face_id = storage.coedge(coedge_id).face_id;
            if !face_id.is_valid() {
                continue;
            }
            unique_faces.insert(face_id.index);
        }
        let cached = derived_state::edge_nb_faces(graph, edge_id);
        let actual = unique_faces.len() as u32;
        if cached != actual {
            push_error(
                issues,
                edge_id.to_node_id(),
                format!(
                    "Relation face-count cache mismatch: cached={cached} actual={actual} edge={}",
                    edge_id.index
                ),
            );
        }
    }
}

/// `checkRelationConsistency` (`cxx:353-449`) — Edges.Wires vs wire-owned coedges.
pub(crate) fn check_relation_consistency(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    let mut expected: HashMap<u32, HashSet<u32>> = HashMap::new();
    for w in 0..storage.nb(NodeKind::Wire) {
        let wire_id = WireId::new(w);
        for &coedge_id in &storage.wire_relations(wire_id).coedge_ids {
            let edge_id = storage.coedge(coedge_id).child_edge_id;
            if !edge_id.is_valid() {
                continue;
            }
            expected
                .entry(edge_id.index)
                .or_default()
                .insert(wire_id.index);
        }
    }

    for e in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(e);
        let expected_wires = expected.get(&e);
        let expected_count = expected_wires.map(|s| s.len()).unwrap_or(0);

        let mut actual: HashSet<u32> = HashSet::new();
        for &coedge_id in &storage.edge_relations(edge_id).coedge_ids {
            let parent = storage.coedge(coedge_id).parent_wire_id;
            if parent.is_valid() {
                actual.insert(parent.index);
            }
        }

        if actual.len() != expected_count {
            push_error(
                issues,
                edge_id.to_node_id(),
                format!(
                    "Relation Edges.Wires size mismatch: expected={expected_count}, actual={}, edge={e}",
                    actual.len()
                ),
            );
            continue;
        }
        if let Some(exp) = expected_wires {
            for wire_idx in exp {
                if !actual.contains(wire_idx) {
                    push_error(
                        issues,
                        edge_id.to_node_id(),
                        "Relation Edges.Wires missing wire entry",
                    );
                    break;
                }
            }
        }
    }
}

/// `checkIncidenceRefConsistency` (`cxx:513-569`) — face/shell/solid refs.
pub(crate) fn check_incidence_ref_consistency(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        for &ref_id in &storage.face_relations(face_id).wire_ref_ids {
            let wire_id = storage.wire_ref(ref_id).child_wire_id;
            if wire_id.is_valid() && !is_valid_node_id(graph, wire_id.to_node_id()) {
                push_error(
                    issues,
                    face_id.to_node_id(),
                    "FaceDef.WireUsage WireIdx out of bounds",
                );
            }
        }
    }
    // Shell/Solid "references removed *" branches are no-ops until SoftRemove.
}
