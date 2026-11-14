//! `BRepGraph_Tool::Wire` (`BRepGraph_Tool.cxx:1140-1287`).

use occt_core::toploc::TopLocLocation;

use super::super::derived_state::wire_is_closed;
use super::super::graph::BRepGraph;
use super::super::node_id::NodeKind;
use super::super::ref_id::WireRefId;
use super::super::{FaceId, WireId};
use super::face;
use super::lookup::wire_of;
use super::WireUsage;

/// `BRepGraph_Tool::Wire::Usage` (`cxx:1140-1153`).
pub fn usage(graph: &BRepGraph, wire_ref: WireRefId) -> WireUsage {
    let storage = graph.storage();
    if !wire_ref.is_valid_in(storage.nb_wire_refs())
        || storage.is_ref_removed(wire_ref.to_ref_id())
    {
        return WireUsage::default();
    }
    let a_ref = storage.wire_ref(wire_ref);
    if !a_ref.child_wire_id.is_valid() || storage.is_node_removed(a_ref.child_wire_id.to_node_id())
    {
        return WireUsage::default();
    }
    WireUsage::new(
        a_ref.child_wire_id,
        TopLocLocation::identity(),
        a_ref.orientation.to_orientation(),
    )
}

/// `BRepGraph_Tool::Wire::IsClosed(WireId)` (`cxx:1157-1161`) — via derived_state.
pub fn is_closed(graph: &BRepGraph, wire: WireId) -> bool {
    wire_is_closed(graph, wire)
}

/// `BRepGraph_Tool::Wire::IsClosed(WireRefId)` (`cxx:1165-1169`).
pub fn is_closed_ref(graph: &BRepGraph, wire_ref: WireRefId) -> bool {
    let wire = wire_of(graph, wire_ref);
    wire.is_valid() && is_closed(graph, wire)
}

/// `BRepGraph_Tool::Wire::NbCoEdges(WireId)` (`cxx:1173-1176`).
pub fn nb_coedges(graph: &BRepGraph, wire: WireId) -> u32 {
    graph.storage().wire_relations(wire).coedge_ids.len() as u32
}

/// `BRepGraph_Tool::Wire::NbCoEdges(WireRefId)` (`cxx:1180-1185`).
pub fn nb_coedges_ref(graph: &BRepGraph, wire_ref: WireRefId) -> u32 {
    let wire = wire_of(graph, wire_ref);
    if wire.is_valid() {
        nb_coedges(graph, wire)
    } else {
        0
    }
}

/// `BRepGraph_Tool::Wire::NbDistinctEdges(WireId)` (`cxx:1189-1214`).
pub fn nb_distinct_edges(graph: &BRepGraph, wire: WireId) -> u32 {
    let storage = graph.storage();
    let coedges = &storage.wire_relations(wire).coedge_ids;
    let mut count = 0u32;
    for (idx, &coedge_id) in coedges.iter().enumerate() {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            continue;
        }
        let edge_id = storage.coedge(coedge_id).child_edge_id;
        let mut was_seen = false;
        for &prev_id in coedges.iter().take(idx) {
            if !prev_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                || storage.is_node_removed(prev_id.to_node_id())
            {
                continue;
            }
            if storage.coedge(prev_id).child_edge_id == edge_id {
                was_seen = true;
                break;
            }
        }
        if !was_seen {
            count += 1;
        }
    }
    count
}

/// `BRepGraph_Tool::Wire::NbDistinctEdges(WireRefId)` (`cxx:1218-1223`).
pub fn nb_distinct_edges_ref(graph: &BRepGraph, wire_ref: WireRefId) -> u32 {
    let wire = wire_of(graph, wire_ref);
    if wire.is_valid() {
        nb_distinct_edges(graph, wire)
    } else {
        0
    }
}

/// `BRepGraph_Tool::Wire::FaceOf(WireId)` (`cxx:1227-1240`).
pub fn face_of(graph: &BRepGraph, wire: WireId) -> FaceId {
    let storage = graph.storage();
    for &ref_id in &storage.wire_relations(wire).parent_wire_ref_ids {
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        return storage.wire_ref(ref_id).parent_face_id;
    }
    FaceId::invalid()
}

/// `BRepGraph_Tool::Wire::FaceOf(WireRefId)` (`cxx:1244-1249`).
pub fn face_of_ref(graph: &BRepGraph, wire_ref: WireRefId) -> FaceId {
    let wire = wire_of(graph, wire_ref);
    if wire.is_valid() {
        face_of(graph, wire)
    } else {
        FaceId::invalid()
    }
}

/// `BRepGraph_Tool::Wire::IsOuter(WireId)` (`cxx:1253-1279`).
pub fn is_outer(graph: &BRepGraph, wire: WireId) -> bool {
    let storage = graph.storage();
    for &ref_id in &storage.wire_relations(wire).parent_wire_ref_ids {
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let face_id = storage.wire_ref(ref_id).parent_face_id;
        if !face_id.is_valid() {
            continue;
        }
        for &wire_ref_id in &storage.face_relations(face_id).wire_ref_ids {
            if storage.is_ref_removed(wire_ref_id.to_ref_id()) {
                continue;
            }
            let child = storage.wire_ref(wire_ref_id).child_wire_id;
            if child == wire {
                return face::outer_wire(graph, face_id) == wire;
            }
        }
    }
    false
}

/// `BRepGraph_Tool::Wire::IsOuter(WireRefId)` (`cxx:1283-1287`).
pub fn is_outer_ref(graph: &BRepGraph, wire_ref: WireRefId) -> bool {
    let wire = wire_of(graph, wire_ref);
    wire.is_valid() && is_outer(graph, wire)
}
