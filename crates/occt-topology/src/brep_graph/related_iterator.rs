//! `BRepGraph_RelatedIterator` — single-level semantic topology relations.
//!
//! Source: `BRepGraph_RelatedIterator.hxx` / `.cxx` (`advance` `:114-254`,
//! face/edge helpers `:34-110`). Assembly/container kinds emit nothing
//! (use ChildExplorer / ParentExplorer).

use super::graph::BRepGraph;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::WireRefId;
use super::tool;
use super::{CoEdgeId, EdgeId, FaceId, WireId};

/// `RelatedIterator::RelationKind` (`hxx:40-52`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RelationKind {
    BoundaryEdge,
    AdjacentFace,
    OuterWire,
    ReferencedByFace,
    IncidentVertex,
    WireCoEdge,
    OwningFace,
    IncidentEdge,
    ParentEdge,
    SeamPair,
}

/// `RelatedIterator::Stage` (`hxx:55-61`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
enum Stage {
    #[default]
    First,
    Second,
    Third,
    Finished,
}

/// `BRepGraph_RelatedIterator`.
pub struct RelatedIterator<'a> {
    graph: &'a BRepGraph,
    node: NodeId,
    stage: Stage,
    index: u32,
    inner_index: u32,
    deep_index: u32,
    has_current: bool,
    current: NodeId,
    relation: RelationKind,
}

impl<'a> RelatedIterator<'a> {
    pub fn new(graph: &'a BRepGraph, node: NodeId) -> Self {
        let mut it = Self {
            graph,
            node,
            stage: Stage::First,
            index: 0,
            inner_index: 0,
            deep_index: 0,
            has_current: false,
            current: NodeId::default(),
            relation: RelationKind::BoundaryEdge,
        };
        it.advance();
        it
    }

    pub fn more(&self) -> bool {
        self.has_current
    }

    pub fn current(&self) -> NodeId {
        self.current
    }

    pub fn current_relation(&self) -> RelationKind {
        self.relation
    }

    pub fn next(&mut self) {
        if !self.has_current {
            return;
        }
        self.advance();
    }

    fn storage(&self) -> &super::storage::Storage {
        self.graph.storage()
    }

    fn set_current(&mut self, node: NodeId, relation: RelationKind) -> bool {
        if !node.is_valid()
            || !node.is_valid_in(self.storage().nb(node.kind))
            || self.storage().is_node_removed(node)
        {
            return false;
        }
        self.current = node;
        self.relation = relation;
        self.has_current = true;
        true
    }

    fn advance_face_boundary_edge(&mut self) -> bool {
        let face_id = FaceId::new(self.node.index);
        let wires: Vec<WireRefId> = self
            .storage()
            .face_relations(face_id)
            .wire_ref_ids
            .clone();
        let mut wire_idx = self.index;
        while (wire_idx as usize) < wires.len() {
            let wire_ref = wires[wire_idx as usize];
            if self.storage().is_ref_removed(wire_ref.to_ref_id()) {
                wire_idx += 1;
                self.inner_index = 0;
                continue;
            }
            let wire_id = self.storage().wire_ref(wire_ref).child_wire_id;
            if !wire_id.is_valid_in(self.storage().nb(NodeKind::Wire))
                || self.storage().is_node_removed(wire_id.to_node_id())
            {
                wire_idx += 1;
                self.inner_index = 0;
                continue;
            }
            let coedges: Vec<CoEdgeId> = self.storage().wire_relations(wire_id).coedge_ids.clone();
            let mut edge_idx = if wire_idx == self.index {
                self.inner_index
            } else {
                0
            };
            while (edge_idx as usize) < coedges.len() {
                let ce = coedges[edge_idx as usize];
                if !ce.is_valid_in(self.storage().nb(NodeKind::CoEdge))
                    || self.storage().is_node_removed(ce.to_node_id())
                {
                    edge_idx += 1;
                    continue;
                }
                let edge_id = self.storage().coedge(ce).child_edge_id;
                self.index = wire_idx;
                self.inner_index = edge_idx + 1;
                if self.set_current(edge_id.to_node_id(), RelationKind::BoundaryEdge) {
                    return true;
                }
                edge_idx += 1;
            }
            wire_idx += 1;
            self.inner_index = 0;
        }
        false
    }

    fn faces_of_edge_from(&self, edge: EdgeId, _start: u32) -> Vec<FaceId> {
        let mut out = Vec::new();
        let mut seen = Vec::new();
        let coedges = self.storage().edge_relations(edge).coedge_ids.clone();
        for ce in coedges {
            if !ce.is_valid_in(self.storage().nb(NodeKind::CoEdge))
                || self.storage().is_node_removed(ce.to_node_id())
            {
                continue;
            }
            let face = self.storage().coedge(ce).face_id;
            if !face.is_valid_in(self.storage().nb(NodeKind::Face))
                || self.storage().is_node_removed(face.to_node_id())
            {
                continue;
            }
            if seen.contains(&face) {
                continue;
            }
            seen.push(face);
            out.push(face);
        }
        out
    }

    fn advance_adjacent_face(&mut self) -> bool {
        let face_id = FaceId::new(self.node.index);
        let wires: Vec<WireRefId> = self
            .storage()
            .face_relations(face_id)
            .wire_ref_ids
            .clone();
        let mut wire_idx = self.index;
        while (wire_idx as usize) < wires.len() {
            let wire_ref = wires[wire_idx as usize];
            if self.storage().is_ref_removed(wire_ref.to_ref_id()) {
                wire_idx += 1;
                self.inner_index = 0;
                self.deep_index = 0;
                continue;
            }
            let wire_id = self.storage().wire_ref(wire_ref).child_wire_id;
            if !wire_id.is_valid_in(self.storage().nb(NodeKind::Wire))
                || self.storage().is_node_removed(wire_id.to_node_id())
            {
                wire_idx += 1;
                self.inner_index = 0;
                self.deep_index = 0;
                continue;
            }
            let coedges: Vec<CoEdgeId> = self.storage().wire_relations(wire_id).coedge_ids.clone();
            let mut ce_idx = if wire_idx == self.index {
                self.inner_index
            } else {
                0
            };
            while (ce_idx as usize) < coedges.len() {
                let ce = coedges[ce_idx as usize];
                if !ce.is_valid_in(self.storage().nb(NodeKind::CoEdge))
                    || self.storage().is_node_removed(ce.to_node_id())
                {
                    ce_idx += 1;
                    self.deep_index = 0;
                    continue;
                }
                let edge_id = self.storage().coedge(ce).child_edge_id;
                let deep_start = if wire_idx == self.index && ce_idx == self.inner_index {
                    self.deep_index
                } else {
                    0
                };
                let faces = self.faces_of_edge_from(edge_id, 0);
                let mut deep = deep_start;
                while (deep as usize) < faces.len() {
                    let adj = faces[deep as usize];
                    if adj == face_id {
                        deep += 1;
                        continue;
                    }
                    self.index = wire_idx;
                    self.inner_index = ce_idx;
                    self.deep_index = deep + 1;
                    if self.set_current(adj.to_node_id(), RelationKind::AdjacentFace) {
                        return true;
                    }
                    deep += 1;
                }
                ce_idx += 1;
                self.deep_index = 0;
            }
            wire_idx += 1;
            self.inner_index = 0;
            self.deep_index = 0;
        }
        false
    }

    fn advance_edge_vertex(&mut self) -> bool {
        let edge = *self.storage().edge(EdgeId::new(self.node.index));
        let refs = [edge.start_vertex_ref_id, edge.end_vertex_ref_id];
        let mut i = self.index;
        while (i as usize) < refs.len() {
            let vref = refs[i as usize];
            self.index = i + 1;
            if !vref.is_valid()
                || !vref.is_valid_in(self.storage().nb_vertex_refs())
                || self.storage().is_ref_removed(vref.to_ref_id())
            {
                i += 1;
                continue;
            }
            let vid = self.storage().vertex_ref(vref).child_vertex_id;
            if self.set_current(vid.to_node_id(), RelationKind::IncidentVertex) {
                return true;
            }
            i += 1;
        }
        false
    }

    fn advance_edge_faces(&mut self) -> bool {
        let edge = EdgeId::new(self.node.index);
        let faces = self.faces_of_edge_from(edge, 0);
        let mut i = self.index;
        while (i as usize) < faces.len() {
            let face = faces[i as usize];
            self.index = i + 1;
            if self.set_current(face.to_node_id(), RelationKind::ReferencedByFace) {
                return true;
            }
            i += 1;
        }
        false
    }

    fn advance_wire_coedges(&mut self) -> bool {
        let wire = WireId::new(self.node.index);
        let coedges: Vec<CoEdgeId> = self.storage().wire_relations(wire).coedge_ids.clone();
        let mut i = self.index;
        while (i as usize) < coedges.len() {
            let ce = coedges[i as usize];
            self.index = i + 1;
            if !ce.is_valid_in(self.storage().nb(NodeKind::CoEdge))
                || self.storage().is_node_removed(ce.to_node_id())
            {
                i += 1;
                continue;
            }
            if self.set_current(ce.to_node_id(), RelationKind::WireCoEdge) {
                return true;
            }
            i += 1;
        }
        false
    }

    fn advance_wire_owning_faces(&mut self) -> bool {
        let wire = WireId::new(self.node.index);
        let refs: Vec<WireRefId> = self
            .storage()
            .wire_relations(wire)
            .parent_wire_ref_ids
            .clone();
        let mut i = self.index;
        while (i as usize) < refs.len() {
            let ref_id = refs[i as usize];
            self.index = i + 1;
            if self.storage().is_ref_removed(ref_id.to_ref_id()) {
                i += 1;
                continue;
            }
            let face = self.storage().wire_ref(ref_id).parent_face_id;
            if self.set_current(face.to_node_id(), RelationKind::OwningFace) {
                return true;
            }
            i += 1;
        }
        false
    }

    fn advance_vertex_edges(&mut self) -> bool {
        let vid = super::VertexId::new(self.node.index);
        let edges: Vec<EdgeId> = self.storage().vertex_relations(vid).edge_ids.clone();
        let mut i = self.index;
        while (i as usize) < edges.len() {
            let eid = edges[i as usize];
            self.index = i + 1;
            if !eid.is_valid_in(self.storage().nb(NodeKind::Edge))
                || self.storage().is_node_removed(eid.to_node_id())
            {
                i += 1;
                continue;
            }
            if self.set_current(eid.to_node_id(), RelationKind::IncidentEdge) {
                return true;
            }
            i += 1;
        }
        false
    }

    fn advance(&mut self) {
        self.has_current = false;
        if !self.node.is_valid()
            || !self.node.is_valid_in(self.storage().nb(self.node.kind))
            || self.storage().is_node_removed(self.node)
        {
            return;
        }

        loop {
            match self.node.kind {
                NodeKind::Solid
                | NodeKind::Shell
                | NodeKind::Compound
                | NodeKind::CompSolid
                | NodeKind::Product
                | NodeKind::Occurrence => {
                    return;
                }
                NodeKind::Face => {
                    if self.stage == Stage::First {
                        if self.advance_face_boundary_edge() {
                            return;
                        }
                        self.stage = Stage::Second;
                        self.index = 0;
                        self.inner_index = 0;
                        self.deep_index = 0;
                    }
                    if self.stage == Stage::Second {
                        if self.advance_adjacent_face() {
                            return;
                        }
                        self.stage = Stage::Third;
                        self.index = 0;
                    }
                    if self.stage == Stage::Third {
                        self.stage = Stage::Finished;
                        let outer =
                            tool::face::outer_wire(self.graph, FaceId::new(self.node.index));
                        if self.set_current(outer.to_node_id(), RelationKind::OuterWire) {
                            return;
                        }
                        return;
                    }
                    return;
                }
                NodeKind::Edge => {
                    if self.stage == Stage::First {
                        if self.advance_edge_faces() {
                            return;
                        }
                        self.stage = Stage::Second;
                        self.index = 0;
                    }
                    if self.advance_edge_vertex() {
                        return;
                    }
                    return;
                }
                NodeKind::Wire => {
                    if self.stage == Stage::First {
                        if self.advance_wire_coedges() {
                            return;
                        }
                        self.stage = Stage::Second;
                        self.index = 0;
                    }
                    if self.advance_wire_owning_faces() {
                        return;
                    }
                    return;
                }
                NodeKind::Vertex => {
                    if self.advance_vertex_edges() {
                        return;
                    }
                    return;
                }
                NodeKind::CoEdge => {
                    let ce = CoEdgeId::new(self.node.index);
                    if self.stage == Stage::First {
                        self.stage = Stage::Second;
                        let edge = tool::coedge::edge_of(self.graph, ce);
                        if self.set_current(edge.to_node_id(), RelationKind::ParentEdge) {
                            return;
                        }
                    }
                    if self.stage == Stage::Second {
                        self.stage = Stage::Third;
                        let face = tool::coedge::face_of(self.graph, ce);
                        if self.set_current(face.to_node_id(), RelationKind::OwningFace) {
                            return;
                        }
                    }
                    if self.stage == Stage::Third {
                        self.stage = Stage::Finished;
                        let seam = tool::coedge::seam_pair(self.graph, ce);
                        if self.set_current(seam.to_node_id(), RelationKind::SeamPair) {
                            return;
                        }
                    }
                    return;
                }
            }
        }
    }
}
