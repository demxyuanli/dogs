//! Structural SetRef* mutators (`BRepGraph_EditorView_Setters.cxx`).
//!
//! Source: SetRefOrientation / SetRefChild* / SetRefLocalLocation /
//! SetChildRef* (`:245-291`, `:394-489`, `:835-1061`). MutGuard overloads of
//! Set* live in `editor_mut_setters.rs`; `RebindChildRef` for `myNodeToCompounds`
//! is live. ReplaceEdge / CheckReplaceEdge / ReplaceVertex / ReplaceChild /
//! ReplaceSolid from `EditorView.cxx`.

use occt_core::toploc::TopLocLocation;

use super::graph::BRepGraph;
use super::node_id::NodeKind;
use super::parity_orientation::ParityOrientation;
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::storage::Storage;
use super::{
    EdgeId, FaceId, NodeId, OccurrenceId, ShellId, SolidId, VertexId, WireId,
};

/// `WireOps::ReplaceEdgeStatus` (`EditorView.hxx:435+`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReplaceEdgeStatus {
    Ready,
    AlreadyCurrent,
    InvalidWire,
    InvalidOldEdge,
    InvalidNewEdge,
    Disconnected,
}

fn is_active_node(storage: &Storage, node: NodeId) -> bool {
    node.is_valid_in(storage.nb(node.kind)) && !storage.is_node_removed(node)
}

fn coedge_oriented_vertices(
    storage: &Storage,
    coedge_id: super::CoEdgeId,
) -> Option<(VertexId, VertexId)> {
    if !is_active_node(storage, coedge_id.to_node_id()) {
        return None;
    }
    let coedge = storage.coedge(coedge_id);
    if !coedge.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
        return None;
    }
    edge_oriented_vertices(storage, coedge.child_edge_id, coedge.orientation)
}

fn edge_oriented_vertices(
    storage: &Storage,
    edge_id: EdgeId,
    orientation: ParityOrientation,
) -> Option<(VertexId, VertexId)> {
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
        return None;
    }
    let edge = storage.edge(edge_id);
    let (start_ref, end_ref) = if orientation.is_reversed {
        (edge.end_vertex_ref_id, edge.start_vertex_ref_id)
    } else {
        (edge.start_vertex_ref_id, edge.end_vertex_ref_id)
    };
    if !start_ref.is_valid_in(storage.nb_vertex_refs())
        || !end_ref.is_valid_in(storage.nb_vertex_refs())
    {
        return None;
    }
    let start = storage.vertex_ref(start_ref).child_vertex_id;
    let end = storage.vertex_ref(end_ref).child_vertex_id;
    if !start.is_valid_in(storage.nb(NodeKind::Vertex))
        || !end.is_valid_in(storage.nb(NodeKind::Vertex))
    {
        return None;
    }
    Some((start, end))
}

/// `coEdgeOrientedVerticesAfterReplacement` (`EditorView.cxx:744-769`).
fn coedge_oriented_vertices_after_replacement(
    storage: &Storage,
    coedge_id: super::CoEdgeId,
    old_edge: EdgeId,
    new_edge: EdgeId,
    reversed: bool,
) -> Option<(VertexId, VertexId)> {
    if !is_active_node(storage, coedge_id.to_node_id()) {
        return None;
    }
    let coedge = storage.coedge(coedge_id);
    if coedge.child_edge_id != old_edge {
        return coedge_oriented_vertices(storage, coedge_id);
    }
    let mut ori = coedge.orientation;
    if reversed {
        ori = if ori.is_reversed {
            ParityOrientation::forward()
        } else {
            ParityOrientation::reversed()
        };
    }
    edge_oriented_vertices(storage, new_edge, ori)
}

fn is_vertex_ref_owned_by_any_parent(storage: &Storage, ref_id: VertexRefId) -> bool {
    if !ref_id.is_valid_in(storage.nb_vertex_refs()) || storage.is_ref_removed(ref_id.to_ref_id())
    {
        return false;
    }
    let vertex_id = storage.vertex_ref(ref_id).child_vertex_id;
    if !vertex_id.is_valid_in(storage.nb(NodeKind::Vertex)) {
        return false;
    }
    for &edge_id in &storage.vertex_relations(vertex_id).edge_ids {
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(edge_id.to_node_id())
        {
            continue;
        }
        let edge = storage.edge(edge_id);
        if edge.start_vertex_ref_id == ref_id || edge.end_vertex_ref_id == ref_id {
            return true;
        }
    }
    false
}

/// `EditorView::EdgeOps::ReplaceVertex` (`EditorView.cxx:4702-4788`).
impl super::editor_setters::EdgeOps<'_> {
    pub fn replace_vertex(
        &mut self,
        edge_id: EdgeId,
        old_vertex_ref: VertexRefId,
        new_child_vertex: VertexId,
    ) -> VertexRefId {
        let storage = self.graph.storage();
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
            || !old_vertex_ref.is_valid_in(storage.nb_vertex_refs())
            || !new_child_vertex.is_valid_in(storage.nb(NodeKind::Vertex))
        {
            return VertexRefId::default();
        }
        if !is_active_node(storage, edge_id.to_node_id())
            || !is_active_node(storage, new_child_vertex.to_node_id())
        {
            return VertexRefId::default();
        }

        let old_ref = *storage.vertex_ref(old_vertex_ref);
        let edge = *storage.edge(edge_id);
        if storage.is_ref_removed(old_vertex_ref.to_ref_id())
            || (edge.start_vertex_ref_id != old_vertex_ref
                && edge.end_vertex_ref_id != old_vertex_ref)
            || !old_ref.child_vertex_id.is_valid()
        {
            return VertexRefId::default();
        }
        let old_child = old_ref.child_vertex_id;
        let old_ori = old_ref.orientation;
        if old_child == new_child_vertex {
            return old_vertex_ref;
        }

        let (new_ref_id, remove_old) = {
            let BRepGraph { storage, layer_registry: _, .. } = self.graph;
            let new_ref_id =
                storage.append_vertex_ref_filled(new_child_vertex, old_ori, edge_id);
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Vertex, new_ref_id.index);

            let edge_mut = storage.edge_mut(edge_id);
            if edge_mut.start_vertex_ref_id == old_vertex_ref {
                edge_mut.start_vertex_ref_id = new_ref_id;
            } else if edge_mut.end_vertex_ref_id == old_vertex_ref {
                edge_mut.end_vertex_ref_id = new_ref_id;
            } else {
                let _ = storage.mark_removed_ref(new_ref_id.to_ref_id());
                return VertexRefId::default();
            }
            let remove_old = !is_vertex_ref_owned_by_any_parent(storage, old_vertex_ref);
            (new_ref_id, remove_old)
        };

        if remove_old {
            let _ =
                super::editor::EditorGen::new(self.graph).remove_ref(old_vertex_ref.to_ref_id());
        }

        let BRepGraph { storage, layer_registry, .. } = self.graph;
        storage.rebind_vertex_edge(old_child, new_child_vertex, edge_id, old_vertex_ref);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, new_ref_id.to_ref_id());
        BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
        if !storage.deferred_mode() {
            let _ = super::editor::validate_relations(storage);
        }
        new_ref_id
    }
}

/// `EditorView::VertexOps` SetRef* (`cxx:453-459`, `:835-848`).
impl super::editor_setters::VertexOps<'_> {
    /// `SetRefOrientation` (`cxx:453-459`).
    pub fn set_ref_orientation(
        &mut self,
        vertex_ref: VertexRefId,
        orientation: ParityOrientation,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !vertex_ref.is_valid_in(storage.nb_vertex_refs()) {
            return;
        }
        storage.vertex_refs[vertex_ref.index as usize].orientation = orientation;
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, vertex_ref.to_ref_id());
    }

    /// `SetRefChildVertexId` (`cxx:835-848`).
    pub fn set_ref_child_vertex_id(&mut self, vertex_ref: VertexRefId, vertex_id: VertexId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !vertex_ref.is_valid_in(storage.nb_vertex_refs()) {
            return;
        }
        let old_vertex = storage.vertex_ref(vertex_ref).child_vertex_id;
        if old_vertex == vertex_id {
            return;
        }
        storage.rebind_vertex_ref(vertex_ref, old_vertex, vertex_id);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, vertex_ref.to_ref_id());
    }
}

/// `EditorView::FaceOps` SetRef* (`cxx:245-252`, `:897-910`).
impl super::editor_setters::FaceOps<'_> {
    /// `SetRefOrientation` (`cxx:245-252`).
    pub fn set_ref_orientation(&mut self, face_ref: FaceRefId, orientation: ParityOrientation) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !face_ref.is_valid_in(storage.nb_face_refs()) {
            return;
        }
        storage.face_refs[face_ref.index as usize].orientation = orientation;
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, face_ref.to_ref_id());
    }

    /// `SetRefFaceId` (`cxx:897-910`).
    pub fn set_ref_face_id(&mut self, face_ref: FaceRefId, face_id: FaceId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !face_ref.is_valid_in(storage.nb_face_refs()) {
            return;
        }
        let old_face = storage.face_ref(face_ref).child_face_id;
        if old_face == face_id {
            return;
        }
        storage.face_refs[face_ref.index as usize].child_face_id = face_id;
        storage.rebind_face_ref(face_ref, old_face, face_id);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, face_ref.to_ref_id());
    }
}

/// `EditorView::WireOps` (`cxx:394-401`, `:865-878`).
pub struct WireOps<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> WireOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `SetRefOrientation` (`cxx:394-401`).
    pub fn set_ref_orientation(&mut self, wire_ref: WireRefId, orientation: ParityOrientation) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !wire_ref.is_valid_in(storage.nb_wire_refs()) {
            return;
        }
        storage.wire_refs[wire_ref.index as usize].orientation = orientation;
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, wire_ref.to_ref_id());
    }

    /// `SetRefChildWireId` (`cxx:865-878`).
    pub fn set_ref_child_wire_id(&mut self, wire_ref: WireRefId, wire_id: WireId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !wire_ref.is_valid_in(storage.nb_wire_refs()) {
            return;
        }
        let old_wire = storage.wire_ref(wire_ref).child_wire_id;
        if old_wire == wire_id {
            return;
        }
        storage.wire_refs[wire_ref.index as usize].child_wire_id = wire_id;
        storage.rebind_wire_ref(wire_ref, old_wire, wire_id);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, wire_ref.to_ref_id());
    }

    /// `CheckReplaceEdge` (`EditorView.cxx:1328-1385`).
    pub fn check_replace_edge(
        &self,
        wire_id: WireId,
        old_edge: EdgeId,
        new_edge: EdgeId,
        reversed: bool,
    ) -> ReplaceEdgeStatus {
        let storage = self.graph.storage();
        if !wire_id.is_valid_in(storage.nb(NodeKind::Wire))
            || storage.is_node_removed(wire_id.to_node_id())
        {
            return ReplaceEdgeStatus::InvalidWire;
        }
        if !is_active_node(storage, old_edge.to_node_id()) {
            return ReplaceEdgeStatus::InvalidOldEdge;
        }
        if !is_active_node(storage, new_edge.to_node_id()) {
            return ReplaceEdgeStatus::InvalidNewEdge;
        }
        if old_edge == new_edge && !reversed {
            return ReplaceEdgeStatus::AlreadyCurrent;
        }

        let mut has_old_edge = false;
        let mut has_prev = false;
        let mut prev_end = VertexId::default();
        let coedges = storage.wire_relations(wire_id).coedge_ids.clone();
        for coedge_id in coedges {
            if !is_active_node(storage, coedge_id.to_node_id())
                || storage.coedge(coedge_id).parent_wire_id != wire_id
            {
                return ReplaceEdgeStatus::InvalidOldEdge;
            }
            has_old_edge =
                has_old_edge || storage.coedge(coedge_id).child_edge_id == old_edge;
            let Some((start, end)) = coedge_oriented_vertices_after_replacement(
                storage, coedge_id, old_edge, new_edge, reversed,
            ) else {
                return ReplaceEdgeStatus::Disconnected;
            };
            if has_prev && start != prev_end {
                return ReplaceEdgeStatus::Disconnected;
            }
            prev_end = end;
            has_prev = true;
        }
        if has_old_edge {
            ReplaceEdgeStatus::Ready
        } else {
            ReplaceEdgeStatus::InvalidOldEdge
        }
    }

    /// `ReplaceEdge` (`EditorView.cxx:3923-4017`).
    pub fn replace_edge(
        &mut self,
        wire_id: WireId,
        old_edge: EdgeId,
        new_edge: EdgeId,
        reversed: bool,
    ) {
        use super::rep_id::RepKind;
        use std::sync::Arc;

        let storage = &self.graph.storage;
        if !wire_id.is_valid_in(storage.nb(NodeKind::Wire))
            || !old_edge.is_valid_in(storage.nb(NodeKind::Edge))
            || !new_edge.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(new_edge.to_node_id())
        {
            return;
        }
        if !is_active_node(storage, wire_id.to_node_id())
            || !is_active_node(storage, old_edge.to_node_id())
        {
            return;
        }

        let status = self.check_replace_edge(wire_id, old_edge, new_edge, reversed);
        if status == ReplaceEdgeStatus::AlreadyCurrent || status != ReplaceEdgeStatus::Ready {
            return;
        }

        let BRepGraph { storage, layer_registry, .. } = self.graph;
        let coedges = storage.wire_relations(wire_id).coedge_ids.clone();
        for coedge_id in coedges {
            if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                || storage.is_node_removed(coedge_id.to_node_id())
            {
                continue;
            }
            if storage.coedge(coedge_id).child_edge_id != old_edge {
                continue;
            }
            storage.coedge_mut(coedge_id).child_edge_id = new_edge;
            if reversed {
                let ori = storage.coedge(coedge_id).orientation;
                storage.coedge_mut(coedge_id).orientation = if ori.is_reversed {
                    ParityOrientation::forward()
                } else {
                    ParityOrientation::reversed()
                };
                let curve_rep_id = storage.coedge(coedge_id).curve2d_rep_id;
                if curve_rep_id.is_valid_in(storage.nb_coedge_curves2d())
                    && !storage.is_rep_removed(RepKind::CoEdgeCurve2D, curve_rep_id.index)
                {
                    let rep = storage.coedge_curve2d_rep_mut(curve_rep_id);
                    if let Some(curve) = rep.curve.clone() {
                        let old_first = rep.param_first;
                        let old_last = rep.param_last;
                        rep.param_first = curve.reversed_parameter(old_last);
                        rep.param_last = curve.reversed_parameter(old_first);
                        rep.curve = Some(Arc::from(curve.reversed()));
                    }
                }
            }
            storage.rebind_coedge_edge(coedge_id, old_edge, new_edge);
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, wire_id.to_node_id());
        if !storage.deferred_mode() {
            let _ = super::editor::validate_relations(storage);
        }
    }

    /// `WireOps::Mut` (`EditorView_Mut.cxx:287-294`).
    pub fn mut_wire(self, wire_id: WireId) -> Option<super::mut_guard::NodeMutGuard<'a>> {
        super::mut_guard::NodeMutGuard::acquire(self.graph, wire_id.to_node_id())
    }

    /// `WireOps::MutRef` (`EditorView_Mut.cxx:467-474`).
    pub fn mut_ref(self, wire_ref: WireRefId) -> Option<super::mut_guard::RefMutGuard<'a>> {
        if !wire_ref.is_valid_in(self.graph.storage().nb_wire_refs())
            || self.graph.storage().is_ref_removed(wire_ref.to_ref_id())
        {
            return None;
        }
        super::mut_guard::RefMutGuard::acquire(self.graph, wire_ref.to_ref_id())
    }
}

/// `EditorView::ShellOps` (`cxx:414-421`, `:928-941`).
pub struct ShellOps<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> ShellOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `SetRefOrientation` (`cxx:414-421`).
    pub fn set_ref_orientation(&mut self, shell_ref: ShellRefId, orientation: ParityOrientation) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !shell_ref.is_valid_in(storage.nb_shell_refs()) {
            return;
        }
        storage.shell_refs[shell_ref.index as usize].orientation = orientation;
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, shell_ref.to_ref_id());
    }

    /// `SetRefChildShellId` (`cxx:928-941`).
    pub fn set_ref_child_shell_id(&mut self, shell_ref: ShellRefId, shell_id: ShellId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !shell_ref.is_valid_in(storage.nb_shell_refs()) {
            return;
        }
        let old_shell = storage.shell_ref(shell_ref).child_shell_id;
        if old_shell == shell_id {
            return;
        }
        storage.shell_refs[shell_ref.index as usize].child_shell_id = shell_id;
        storage.rebind_shell_ref(shell_ref, old_shell, shell_id);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, shell_ref.to_ref_id());
    }

    /// `ShellOps::Mut` (`EditorView_Mut.cxx:317-324`).
    pub fn mut_shell(self, shell_id: ShellId) -> Option<super::mut_guard::NodeMutGuard<'a>> {
        super::mut_guard::NodeMutGuard::acquire(self.graph, shell_id.to_node_id())
    }

    /// `ShellOps::MutRef` (`EditorView_Mut.cxx:437-444`).
    pub fn mut_ref(self, shell_ref: ShellRefId) -> Option<super::mut_guard::RefMutGuard<'a>> {
        if !shell_ref.is_valid_in(self.graph.storage().nb_shell_refs())
            || self.graph.storage().is_ref_removed(shell_ref.to_ref_id())
        {
            return None;
        }
        super::mut_guard::RefMutGuard::acquire(self.graph, shell_ref.to_ref_id())
    }
}

/// `EditorView::SolidOps` (`cxx:473-480`, `:960-973`).
pub struct SolidOps<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> SolidOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `SetRefOrientation` (`cxx:473-480`).
    pub fn set_ref_orientation(&mut self, solid_ref: SolidRefId, orientation: ParityOrientation) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !solid_ref.is_valid_in(storage.nb_solid_refs()) {
            return;
        }
        storage.solid_refs[solid_ref.index as usize].orientation = orientation;
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, solid_ref.to_ref_id());
    }

    /// `SetRefChildSolidId` (`cxx:960-973`).
    pub fn set_ref_child_solid_id(&mut self, solid_ref: SolidRefId, solid_id: SolidId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !solid_ref.is_valid_in(storage.nb_solid_refs()) {
            return;
        }
        let old_solid = storage.solid_ref(solid_ref).child_solid_id;
        if old_solid == solid_id {
            return;
        }
        storage.solid_refs[solid_ref.index as usize].child_solid_id = solid_id;
        storage.rebind_solid_ref(solid_ref, old_solid, solid_id);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, solid_ref.to_ref_id());
    }

    /// `SolidOps::Mut` (`EditorView_Mut.cxx:332-339`).
    pub fn mut_solid(self, solid_id: SolidId) -> Option<super::mut_guard::NodeMutGuard<'a>> {
        super::mut_guard::NodeMutGuard::acquire(self.graph, solid_id.to_node_id())
    }

    /// `SolidOps::MutRef` (`EditorView_Mut.cxx:482-489`).
    pub fn mut_ref(self, solid_ref: SolidRefId) -> Option<super::mut_guard::RefMutGuard<'a>> {
        if !solid_ref.is_valid_in(self.graph.storage().nb_solid_refs())
            || self.graph.storage().is_ref_removed(solid_ref.to_ref_id())
        {
            return None;
        }
        super::mut_guard::RefMutGuard::acquire(self.graph, solid_ref.to_ref_id())
    }
}

/// `EditorView::OccurrenceOps` (`cxx:265-272`, `:1026-1044`).
pub struct OccurrenceOps<'a> {
    graph: &'a mut BRepGraph,
}

impl<'a> OccurrenceOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `SetRefLocalLocation` (`cxx:265-272`).
    pub fn set_ref_local_location(
        &mut self,
        occurrence_ref: OccurrenceRefId,
        location: TopLocLocation,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !occurrence_ref.is_valid_in(storage.nb_occurrence_refs()) {
            return;
        }
        storage.occurrence_refs[occurrence_ref.index as usize].local_location = location;
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, occurrence_ref.to_ref_id());
    }

    /// `SetRefChildOccurrenceId` (`cxx:1026-1044`).
    pub fn set_ref_child_occurrence_id(
        &mut self,
        occurrence_ref: OccurrenceRefId,
        occurrence_id: OccurrenceId,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !occurrence_ref.is_valid_in(storage.nb_occurrence_refs()) {
            return;
        }
        let old_occ = storage.occurrence_ref(occurrence_ref).child_occurrence_id;
        if old_occ == occurrence_id {
            return;
        }
        if occurrence_has_other_active_ref(storage, occurrence_id, occurrence_ref) {
            return;
        }
        storage.occurrence_refs[occurrence_ref.index as usize].child_occurrence_id = occurrence_id;
        storage.rebind_occurrence_ref(occurrence_ref, old_occ, occurrence_id);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, occurrence_ref.to_ref_id());
    }

    /// `SetChildNodeId` (`cxx:493-515`) — OccurrenceDef child rewrite.
    pub fn set_child_node_id(
        &mut self,
        occurrence_id: OccurrenceId,
        child_node_id: super::node_id::NodeId,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !occurrence_id.is_valid_in(storage.nb(NodeKind::Occurrence))
            || storage.is_node_removed(occurrence_id.to_node_id())
        {
            return;
        }
        if !is_active_occurrence_child(storage, child_node_id) {
            return;
        }
        let old_child = storage.occurrence(occurrence_id).child_node_id;
        if old_child == child_node_id {
            return;
        }
        storage.occurrence_mut(occurrence_id).child_node_id = child_node_id;
        storage.rebind_occurrence_child(occurrence_id, old_child, child_node_id);
        BRepGraph::mark_node_modified_parts(storage, layer_registry, occurrence_id.to_node_id());
    }

    /// `OccurrenceOps::Mut` (`EditorView_Mut.cxx:407-414`).
    pub fn mut_occurrence(
        self,
        occurrence_id: OccurrenceId,
    ) -> Option<super::mut_guard::NodeMutGuard<'a>> {
        super::mut_guard::NodeMutGuard::acquire(self.graph, occurrence_id.to_node_id())
    }

    /// `OccurrenceOps::MutRef` (`EditorView_Mut.cxx:512-519`).
    pub fn mut_ref(
        self,
        occurrence_ref: OccurrenceRefId,
    ) -> Option<super::mut_guard::RefMutGuard<'a>> {
        if !occurrence_ref.is_valid_in(self.graph.storage().nb_occurrence_refs())
            || self.graph.storage().is_ref_removed(occurrence_ref.to_ref_id())
        {
            return None;
        }
        super::mut_guard::RefMutGuard::acquire(self.graph, occurrence_ref.to_ref_id())
    }
}

impl<'a> super::editor::EditorGen<'a> {
    /// `SetChildRefLocalLocation` (`cxx:285-291`).
    pub fn set_child_ref_local_location(
        &mut self,
        child_ref: ChildRefId,
        location: TopLocLocation,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !child_ref.is_valid_in(storage.nb_child_refs()) {
            return;
        }
        storage.child_refs[child_ref.index as usize].local_location = location;
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, child_ref.to_ref_id());
    }

    /// `SetChildRefChildNodeId` (`cxx:994-1007`).
    pub fn set_child_ref_child_node_id(
        &mut self,
        child_ref: ChildRefId,
        child_node: NodeId,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !child_ref.is_valid_in(storage.nb_child_refs()) {
            return;
        }
        let old_child = storage.child_ref(child_ref).child_node_id;
        if old_child == child_node {
            return;
        }
        storage.child_refs[child_ref.index as usize].child_node_id = child_node;
        storage.rebind_child_ref(child_ref, old_child, child_node);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, child_ref.to_ref_id());
    }

    /// `GenOps::MutChildRef` (`EditorView_Mut.cxx:497-504`).
    pub fn mut_child_ref(
        self,
        child_ref: ChildRefId,
    ) -> Option<super::mut_guard::RefMutGuard<'a>> {
        if !child_ref.is_valid_in(self.graph.storage().nb_child_refs()) {
            return None;
        }
        if self.graph.storage().is_ref_removed(child_ref.to_ref_id()) {
            return None;
        }
        super::mut_guard::RefMutGuard::acquire(self.graph, child_ref.to_ref_id())
    }

    /// `Editor().Vertices()`.
    pub fn vertices(&mut self) -> super::editor_setters::VertexOps<'_> {
        super::editor_setters::VertexOps::new(self.graph)
    }

    /// `Editor().Wires()`.
    pub fn wires(&mut self) -> WireOps<'_> {
        WireOps::new(self.graph)
    }

    /// `Editor().Shells()`.
    pub fn shells(&mut self) -> ShellOps<'_> {
        ShellOps::new(self.graph)
    }

    /// `Editor().Solids()`.
    pub fn solids(&mut self) -> SolidOps<'_> {
        SolidOps::new(self.graph)
    }

    /// `Editor().Occurrences()`.
    pub fn occurrences(&mut self) -> OccurrenceOps<'_> {
        OccurrenceOps::new(self.graph)
    }
}

fn occurrence_has_other_active_ref(
    storage: &super::storage::Storage,
    occurrence_id: OccurrenceId,
    excluded: OccurrenceRefId,
) -> bool {
    if !occurrence_id.is_valid_in(storage.nb(NodeKind::Occurrence)) {
        return false;
    }
    for &ref_id in &storage.occurrence_relations(occurrence_id).parent_occurrence_ref_ids {
        if ref_id == excluded
            || !ref_id.is_valid_in(storage.nb_occurrence_refs())
            || storage.is_ref_removed(ref_id.to_ref_id())
        {
            continue;
        }
        if storage.occurrence_ref(ref_id).child_occurrence_id == occurrence_id {
            return true;
        }
    }
    false
}

fn is_active_occurrence_child(
    storage: &super::storage::Storage,
    child: super::node_id::NodeId,
) -> bool {
    if !child.is_valid() {
        return true;
    }
    match child.kind {
        NodeKind::Product | NodeKind::Solid | NodeKind::Shell | NodeKind::Face
        | NodeKind::Wire | NodeKind::Edge | NodeKind::Vertex | NodeKind::Compound
        | NodeKind::CompSolid => {
            child.is_valid_in(storage.nb(child.kind)) && !storage.is_node_removed(child)
        }
        _ => false,
    }
}
