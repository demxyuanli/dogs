//! Edge/Wire `Reverse` and `SetCoEdgeOrder` (`BRepGraph_EditorView.cxx`).
//!
//! Source: `EdgeOps::Reverse` (`cxx:4021-4040`), `WireOps::Reverse`
//! (`cxx:4044-4082`), `WireOps::SetCoEdgeOrder` (`cxx:4086-4134`).

use super::editor::validate_relations;
use super::graph::BRepGraph;
use super::node_id::NodeKind;
use super::parity_orientation::ParityOrientation;
use super::wire_order::{build_coedge_order, WireCoEdgeOrderStatus};
use super::{EdgeId, WireId, CoEdgeId};

fn is_active_node(
    storage: &super::storage::Storage,
    node: super::node_id::NodeId,
) -> bool {
    node.is_valid_in(storage.nb(node.kind)) && !storage.is_node_removed(node)
}

/// `TopAbs::Reverse` for stored Forward/Reversed parity (`cxx:4072`).
fn reverse_parity(o: ParityOrientation) -> ParityOrientation {
    if o.is_reversed {
        ParityOrientation::forward()
    } else {
        ParityOrientation::reversed()
    }
}

impl super::editor_setters::EdgeOps<'_> {
    /// `EdgeOps::Reverse` (`cxx:4021-4040`).
    pub fn reverse(&mut self, edge_id: EdgeId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
            return;
        }
        if !is_active_node(storage, edge_id.to_node_id()) {
            return;
        }
        let edge = storage.edge_mut(edge_id);
        std::mem::swap(&mut edge.start_vertex_ref_id, &mut edge.end_vertex_ref_id);
        BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
        let _ = validate_relations(storage);
    }
}

impl super::editor_refs::WireOps<'_> {
    /// `WireOps::Reverse` (`cxx:4044-4082`).
    pub fn reverse(&mut self, wire_id: WireId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
            return;
        }
        if !is_active_node(storage, wire_id.to_node_id()) {
            return;
        }
        storage.reverse_wire_coedges(wire_id);
        let coedges = storage.wire_relations(wire_id).coedge_ids.clone();
        for coedge_id in coedges {
            if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                || storage.is_node_removed(coedge_id.to_node_id())
            {
                continue;
            }
            let ori = storage.coedge(coedge_id).orientation;
            storage.coedge_mut(coedge_id).orientation = reverse_parity(ori);
            BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, wire_id.to_node_id());
        let _ = validate_relations(storage);
    }

    /// `WireOps::SetCoEdgeOrder` (`cxx:4086-4134`).
    pub fn set_coedge_order(&mut self, wire_id: WireId, coedge_ids: &[CoEdgeId]) -> bool {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
            return false;
        }
        if !is_active_node(storage, wire_id.to_node_id()) {
            return false;
        }
        let old = storage.wire_relations(wire_id).coedge_ids.clone();
        if old == coedge_ids {
            return true;
        }
        let (status, ordered) = build_coedge_order(storage, wire_id, coedge_ids);
        match status {
            WireCoEdgeOrderStatus::Connected
            | WireCoEdgeOrderStatus::Reordered
            | WireCoEdgeOrderStatus::ToleranceOrdered => {
                storage.set_wire_coedges(wire_id, ordered);
                BRepGraph::mark_node_modified_parts(storage, layer_registry, wire_id.to_node_id());
                let _ = validate_relations(storage);
                true
            }
            WireCoEdgeOrderStatus::Partial | WireCoEdgeOrderStatus::InvalidInput => {
                // Roll back is a no-op since we have not written yet when Invalid;
                // Partial still applied in canonicalize path — here reject.
                let _ = old;
                false
            }
        }
    }
}
