//! `RemoveRef` / `CleanupRemovedReferences` (`BRepGraph_EditorView.cxx`).
//!
//! Source: `GenOps::RemoveRef` (`cxx:2418-2582`),
//! `CleanupRemovedReferences` (`cxx:2586-3014`), helper
//! `detachRefRelations` (`cxx:481-518`).

use std::collections::HashSet;

use super::cascade;
use super::editor::validate_relations;
use super::graph::BRepGraph;
use super::item_id::ItemId;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, RefId, RefKind, ShellRefId, SolidRefId, VertexRefId,
    WireRefId,
};
use super::rep_id::RepKind;
use super::storage::Storage;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};

fn is_active_node(storage: &Storage, node: NodeId) -> bool {
    node.is_valid_in(storage.nb(node.kind)) && !storage.is_node_removed(node)
}

/// `detachRefRelations` (`cxx:481-518`).
fn detach_ref_relations(storage: &mut Storage, ref_id: RefId) -> bool {
    if !ref_id.is_valid() || !storage.ref_in_range(ref_id) {
        return false;
    }
    match ref_id.kind {
        RefKind::Wire => {
            let wire_ref = WireRefId::new(ref_id.index);
            let parent = storage.wire_ref(wire_ref).parent_face_id;
            storage.detach_wire_from_face(parent, wire_ref)
        }
        RefKind::Face => {
            let face_ref = FaceRefId::new(ref_id.index);
            let parent = storage.face_ref(face_ref).parent_shell_id;
            storage.detach_face_from_shell(parent, face_ref)
        }
        RefKind::Shell => {
            let shell_ref = ShellRefId::new(ref_id.index);
            let parent = storage.shell_ref(shell_ref).parent_solid_id;
            storage.detach_shell_from_solid(parent, shell_ref)
        }
        RefKind::Solid => {
            let solid_ref = SolidRefId::new(ref_id.index);
            let parent = storage.solid_ref(solid_ref).parent_compsolid_id;
            storage.detach_solid_from_compsolid(parent, solid_ref)
        }
        RefKind::Child => {
            let child_ref = ChildRefId::new(ref_id.index);
            let parent = storage.child_ref(child_ref).parent_compound_id;
            storage.detach_child_from_compound(parent, child_ref)
        }
        RefKind::Occurrence => {
            let occ_ref = OccurrenceRefId::new(ref_id.index);
            let parent = storage.occurrence_ref(occ_ref).parent_product_id;
            storage.detach_occurrence_from_product(parent, occ_ref)
        }
        RefKind::Vertex => true,
    }
}

fn mark_removed_ref_entry(graph: &mut BRepGraph, ref_id: RefId) {
    {
        let storage = &mut graph.storage;
        if !ref_id.is_valid()
            || !storage.ref_in_range(ref_id)
            || storage.is_ref_removed(ref_id)
            || !storage.mark_removed_ref(ref_id)
        {
            return;
        }
    }
    graph.mark_ref_modified(ref_id);
    // `myRefUIDToRefId.UnBind` (`cxx:2441-2446`) — dogs has no ref-UID reverse
    // map yet; BaseRef.UID remains for forward `ref_uid` queries.
}

fn ref_child_node(storage: &Storage, ref_id: RefId) -> NodeId {
    match ref_id.kind {
        RefKind::Vertex => {
            let v = VertexRefId::new(ref_id.index);
            if v.is_valid_in(storage.nb_vertex_refs()) {
                storage.vertex_ref(v).child_vertex_id.to_node_id()
            } else {
                NodeId::default()
            }
        }
        RefKind::Wire => {
            let w = WireRefId::new(ref_id.index);
            if w.is_valid_in(storage.nb_wire_refs()) {
                storage.wire_ref(w).child_wire_id.to_node_id()
            } else {
                NodeId::default()
            }
        }
        RefKind::Face => {
            let f = FaceRefId::new(ref_id.index);
            if f.is_valid_in(storage.nb_face_refs()) {
                storage.face_ref(f).child_face_id.to_node_id()
            } else {
                NodeId::default()
            }
        }
        RefKind::Shell => {
            let s = ShellRefId::new(ref_id.index);
            if s.is_valid_in(storage.nb_shell_refs()) {
                storage.shell_ref(s).child_shell_id.to_node_id()
            } else {
                NodeId::default()
            }
        }
        RefKind::Solid => {
            let s = SolidRefId::new(ref_id.index);
            if s.is_valid_in(storage.nb_solid_refs()) {
                storage.solid_ref(s).child_solid_id.to_node_id()
            } else {
                NodeId::default()
            }
        }
        RefKind::Child => {
            let c = ChildRefId::new(ref_id.index);
            if c.is_valid_in(storage.nb_child_refs()) {
                storage.child_ref(c).child_node_id
            } else {
                NodeId::default()
            }
        }
        RefKind::Occurrence => {
            let o = OccurrenceRefId::new(ref_id.index);
            if o.is_valid_in(storage.nb_occurrence_refs()) {
                let occ = storage.occurrence_ref(o).child_occurrence_id;
                if occ.is_valid_in(storage.nb(NodeKind::Occurrence)) {
                    storage.occurrence(occ).child_node_id
                } else {
                    NodeId::default()
                }
            } else {
                NodeId::default()
            }
        }
    }
}

fn is_expected_parent_kind(parent: NodeId, kind: RefKind) -> bool {
    matches!(
        (parent.kind, kind),
        (NodeKind::Edge, RefKind::Vertex)
            | (NodeKind::Solid, RefKind::Shell)
            | (NodeKind::Shell, RefKind::Face)
            | (NodeKind::Face, RefKind::Wire)
            | (NodeKind::CompSolid, RefKind::Solid)
            | (NodeKind::Compound, RefKind::Child)
            | (NodeKind::Product, RefKind::Occurrence)
    )
}

fn clear_coedge_face_scoped_reps(storage: &mut Storage, coedge_id: CoEdgeId) {
    let curve2d = storage.coedge(coedge_id).curve2d_rep_id;
    let poly2d = storage.coedge(coedge_id).polygon2d_rep_id;
    let on_tri = storage.coedge(coedge_id).polygon_on_tri_rep_id;
    if curve2d.is_valid() {
        storage.mark_rep_removed(RepKind::CoEdgeCurve2D, curve2d.index);
    }
    if poly2d.is_valid() {
        storage.mark_rep_removed(RepKind::CoEdgePolygon2D, poly2d.index);
    }
    if on_tri.is_valid() {
        storage.mark_rep_removed(RepKind::CoEdgePolygonOnTri, on_tri.index);
    }
    let coedge = storage.coedge_mut(coedge_id);
    coedge.curve2d_rep_id = Default::default();
    coedge.polygon2d_rep_id = Default::default();
    coedge.polygon_on_tri_rep_id = Default::default();
}

fn collect_removed_nodes(storage: &Storage) -> HashSet<NodeId> {
    let mut removed = HashSet::new();
    for kind in [
        NodeKind::Vertex,
        NodeKind::Edge,
        NodeKind::CoEdge,
        NodeKind::Wire,
        NodeKind::Face,
        NodeKind::Shell,
        NodeKind::Solid,
        NodeKind::Compound,
        NodeKind::CompSolid,
        NodeKind::Product,
        NodeKind::Occurrence,
    ] {
        let nb = storage.nb(kind);
        for i in 0..nb {
            let node = NodeId::new(kind, i);
            if storage.is_node_removed(node) {
                removed.insert(node);
            }
        }
    }
    removed
}

impl super::editor::EditorGen<'_> {
    /// `GenOps::RemoveRef(RefId)` (`cxx:2418-2456`).
    pub fn remove_ref(&mut self, ref_id: RefId) -> bool {
        if !ref_id.is_valid() {
            return false;
        }
        let item = ItemId::from_ref(ref_id);
        if !self.require_unlocked(item) || !self.require_no_active_guard(item) {
            return false;
        }
        if self.graph.storage.is_ref_removed(ref_id) {
            return false;
        }
        detach_ref_relations(&mut self.graph.storage, ref_id);
        if !self.graph.storage.mark_removed_ref(ref_id) {
            return false;
        }
        self.graph.mark_ref_modified(ref_id);
        if self.graph.storage.remove_subgraph_depth() == 0 {
            let _ = validate_relations(&self.graph.storage);
        }
        true
    }

    /// `GenOps::RemoveRef(parent, ref, prune)` (`cxx:2458-2582`).
    pub fn remove_ref_from_parent(
        &mut self,
        parent: NodeId,
        ref_id: RefId,
        prune_orphaned_child: bool,
    ) -> bool {
        if !ref_id.is_valid() {
            return false;
        }
        let item = ItemId::from_ref(ref_id);
        if !self.require_unlocked(item) || !self.require_no_active_guard(item) {
            return false;
        }
        if !is_expected_parent_kind(parent, ref_id.kind) {
            return false;
        }
        if !is_active_node(&self.graph.storage, parent)
            || !self.graph.storage.ref_in_range(ref_id)
            || self.graph.storage.is_ref_removed(ref_id)
        {
            return false;
        }

        let child_node = ref_child_node(&self.graph.storage, ref_id);
        let removed = match ref_id.kind {
            RefKind::Vertex => {
                let edge_id = EdgeId::new(parent.index);
                let vertex_ref = VertexRefId::new(ref_id.index);
                let edge = *self.graph.storage.edge(edge_id);
                if edge.start_vertex_ref_id != vertex_ref && edge.end_vertex_ref_id != vertex_ref {
                    return false;
                }
                if edge.start_vertex_ref_id == vertex_ref {
                    self.graph.storage.edge_mut(edge_id).start_vertex_ref_id =
                        VertexRefId::default();
                }
                if self.graph.storage.edge(edge_id).end_vertex_ref_id == vertex_ref {
                    self.graph.storage.edge_mut(edge_id).end_vertex_ref_id =
                        VertexRefId::default();
                }
                if !self.remove_ref(vertex_ref.to_ref_id()) {
                    return false;
                }
                if prune_orphaned_child
                    && child_node.is_valid()
                    && !cascade::has_any_active_usage(&self.graph.storage, child_node)
                {
                    cascade::remove_subgraph(self.graph, child_node);
                }
                true
            }
            RefKind::Shell
            | RefKind::Face
            | RefKind::Wire
            | RefKind::Solid
            | RefKind::Child
            | RefKind::Occurrence => {
                if !detach_ref_relations(&mut self.graph.storage, ref_id) {
                    return false;
                }
                if !self.remove_ref(ref_id) {
                    return false;
                }
                if prune_orphaned_child
                    && child_node.is_valid()
                    && !cascade::has_any_active_usage(&self.graph.storage, child_node)
                {
                    cascade::remove_subgraph(self.graph, child_node);
                }
                true
            }
        };
        if !removed {
            return false;
        }
        self.graph.mark_node_modified(parent);
        true
    }

    /// `CleanupRemovedReferences` (`cxx:2586-3014`).
    pub fn cleanup_removed_references(&mut self) {
        let mut removed_nodes = collect_removed_nodes(&self.graph.storage);

        // Phase 1: mark owned refs of removed parents (`cxx:2687-2730`).
        let phase1: Vec<NodeId> = removed_nodes.iter().copied().collect();
        for node in phase1 {
            match node.kind {
                NodeKind::Edge => {
                    let edge = *self.graph.storage.edge(EdgeId::new(node.index));
                    mark_removed_ref_entry(self.graph, edge.start_vertex_ref_id.to_ref_id());
                    mark_removed_ref_entry(self.graph, edge.end_vertex_ref_id.to_ref_id());
                }
                NodeKind::Face => {
                    let refs = self
                        .graph
                        .storage
                        .face_relations(FaceId::new(node.index))
                        .wire_ref_ids
                        .clone();
                    for r in refs {
                        mark_removed_ref_entry(self.graph, r.to_ref_id());
                    }
                }
                NodeKind::Shell => {
                    let refs = self
                        .graph
                        .storage
                        .shell_relations(ShellId::new(node.index))
                        .face_ref_ids
                        .clone();
                    for r in refs {
                        mark_removed_ref_entry(self.graph, r.to_ref_id());
                    }
                }
                NodeKind::Solid => {
                    let refs = self
                        .graph
                        .storage
                        .solid_relations(SolidId::new(node.index))
                        .shell_ref_ids
                        .clone();
                    for r in refs {
                        mark_removed_ref_entry(self.graph, r.to_ref_id());
                    }
                }
                NodeKind::CompSolid => {
                    let refs = self
                        .graph
                        .storage
                        .compsolid_relations(CompSolidId::new(node.index))
                        .solid_ref_ids
                        .clone();
                    for r in refs {
                        mark_removed_ref_entry(self.graph, r.to_ref_id());
                    }
                }
                NodeKind::Compound => {
                    let refs = self
                        .graph
                        .storage
                        .compound_relations(CompoundId::new(node.index))
                        .child_ref_ids
                        .clone();
                    for r in refs {
                        mark_removed_ref_entry(self.graph, r.to_ref_id());
                    }
                }
                NodeKind::Product => {
                    let refs = self
                        .graph
                        .storage
                        .product_relations(ProductId::new(node.index))
                        .occurrence_ref_ids
                        .clone();
                    for r in refs {
                        mark_removed_ref_entry(self.graph, r.to_ref_id());
                    }
                }
                _ => {}
            }
        }

        // Phase 2: CoEdges clear ChildEdgeId / FaceId (`cxx:2732-2749`).
        let nb_coedges = self.graph.storage.nb(NodeKind::CoEdge);
        for i in 0..nb_coedges {
            let coedge_id = CoEdgeId::new(i);
            if self.graph.storage.is_node_removed(coedge_id.to_node_id()) {
                continue;
            }
            let child_edge = self.graph.storage.coedge(coedge_id).child_edge_id;
            if child_edge.is_valid_in(self.graph.storage.nb(NodeKind::Edge))
                && removed_nodes.contains(&child_edge.to_node_id())
            {
                let old = child_edge;
                self.graph.storage.coedge_mut(coedge_id).child_edge_id = EdgeId::default();
                self.graph
                    .storage
                    .rebind_coedge_edge(coedge_id, old, EdgeId::default());
            }
            let face_id = self.graph.storage.coedge(coedge_id).face_id;
            if face_id.is_valid_in(self.graph.storage.nb(NodeKind::Face))
                && removed_nodes.contains(&face_id.to_node_id())
            {
                self.graph.storage.coedge_mut(coedge_id).face_id = FaceId::default();
                clear_coedge_face_scoped_reps(&mut self.graph.storage, coedge_id);
            }
        }

        // Phase 3: EdgeDefs clear vertex refs (`cxx:2751-2794`).
        let nb_edges = self.graph.storage.nb(NodeKind::Edge);
        for i in 0..nb_edges {
            let edge_id = EdgeId::new(i);
            if self.graph.storage.is_node_removed(edge_id.to_node_id()) {
                continue;
            }
            for is_start in [true, false] {
                let vref = if is_start {
                    self.graph.storage.edge(edge_id).start_vertex_ref_id
                } else {
                    self.graph.storage.edge(edge_id).end_vertex_ref_id
                };
                if !vref.is_valid_in(self.graph.storage.nb_vertex_refs()) {
                    continue;
                }
                let child = self.graph.storage.vertex_ref(vref).child_vertex_id;
                let drop = self.graph.storage.is_ref_removed(vref.to_ref_id())
                    || (child.is_valid_in(self.graph.storage.nb(NodeKind::Vertex))
                        && removed_nodes.contains(&child.to_node_id()));
                if !drop {
                    continue;
                }
                mark_removed_ref_entry(self.graph, vref.to_ref_id());
                if is_start {
                    self.graph.storage.edge_mut(edge_id).start_vertex_ref_id =
                        VertexRefId::default();
                } else {
                    self.graph.storage.edge_mut(edge_id).end_vertex_ref_id =
                        VertexRefId::default();
                }
                self.graph.storage.rebind_vertex_edge(
                    child,
                    VertexId::default(),
                    edge_id,
                    VertexRefId::default(),
                );
            }
        }

        // Phase 4a: retire orphaned coedges (`cxx:2796-2814`).
        for i in 0..self.graph.storage.nb(NodeKind::CoEdge) {
            let coedge_id = CoEdgeId::new(i);
            if self.graph.storage.is_node_removed(coedge_id.to_node_id()) {
                continue;
            }
            let parent_wire = self.graph.storage.coedge(coedge_id).parent_wire_id;
            let child_edge = self.graph.storage.coedge(coedge_id).child_edge_id;
            if parent_wire.is_valid_in(self.graph.storage.nb(NodeKind::Wire))
                && removed_nodes.contains(&parent_wire.to_node_id())
            {
                self.graph.storage.detach_coedge_use(parent_wire, coedge_id);
                let _ = self.graph.storage.mark_node_removed(coedge_id.to_node_id());
            } else if !child_edge.is_valid() {
                let _ = self.graph.storage.mark_node_removed(coedge_id.to_node_id());
            }
        }

        // Phase 4b: WireDefs prune dangling coedges (`cxx:2816-2842`).
        for i in 0..self.graph.storage.nb(NodeKind::Wire) {
            let wire_id = WireId::new(i);
            if self.graph.storage.is_node_removed(wire_id.to_node_id()) {
                continue;
            }
            let mut idx = 0;
            while idx < self.graph.storage.wire_relations(wire_id).coedge_ids.len() {
                let ce_id = self.graph.storage.wire_relations(wire_id).coedge_ids[idx];
                if !ce_id.is_valid_in(self.graph.storage.nb(NodeKind::CoEdge)) {
                    idx += 1;
                    continue;
                }
                let child_edge = self.graph.storage.coedge(ce_id).child_edge_id;
                let drop = self.graph.storage.is_node_removed(ce_id.to_node_id())
                    || !child_edge.is_valid()
                    || (child_edge.is_valid_in(self.graph.storage.nb(NodeKind::Edge))
                        && removed_nodes.contains(&child_edge.to_node_id()));
                if drop {
                    self.graph.storage.detach_coedge_use(wire_id, ce_id);
                    continue;
                }
                idx += 1;
            }
        }

        // Phases 5-9: detach refs whose children are removed.
        cleanup_parent_refs_for_removed(self.graph, &removed_nodes);

        // Phase 10: OccurrenceDefs (`cxx:2970-2983`).
        for i in 0..self.graph.storage.nb(NodeKind::Occurrence) {
            let occ_id = OccurrenceId::new(i);
            if self.graph.storage.is_node_removed(occ_id.to_node_id()) {
                continue;
            }
            let child = self.graph.storage.occurrence(occ_id).child_node_id;
            if child.is_valid() && removed_nodes.contains(&child) {
                self.graph.storage.occurrence_mut(occ_id).child_node_id = NodeId::default();
                let _ = self.graph.storage.mark_node_removed(occ_id.to_node_id());
                removed_nodes.insert(occ_id.to_node_id());
            }
        }

        // Phase 11: ProductDefs (`cxx:2985-3009`).
        for i in 0..self.graph.storage.nb(NodeKind::Product) {
            let prod_id = ProductId::new(i);
            if self.graph.storage.is_node_removed(prod_id.to_node_id()) {
                continue;
            }
            let mut idx = 0;
            while idx
                < self
                    .graph
                    .storage
                    .product_relations(prod_id)
                    .occurrence_ref_ids
                    .len()
            {
                let or_id = self.graph.storage.product_relations(prod_id).occurrence_ref_ids[idx];
                if self.graph.storage.is_ref_removed(or_id.to_ref_id()) {
                    idx += 1;
                    continue;
                }
                let child_occ = self.graph.storage.occurrence_ref(or_id).child_occurrence_id;
                if child_occ.is_valid_in(self.graph.storage.nb(NodeKind::Occurrence))
                    && removed_nodes.contains(&child_occ.to_node_id())
                {
                    let _ = self.graph.storage.mark_removed_ref(or_id.to_ref_id());
                    self.graph
                        .storage
                        .detach_occurrence_from_product(prod_id, or_id);
                    continue;
                }
                idx += 1;
            }
        }

        self.graph.storage.rebuild_derived_relations();
        let _ = validate_relations(&self.graph.storage);
    }
}

fn cleanup_parent_refs_for_removed(graph: &mut BRepGraph, removed_nodes: &HashSet<NodeId>) {
    // Phase 5 faces
    for i in 0..graph.storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        if graph.storage.is_node_removed(face_id.to_node_id()) {
            continue;
        }
        let mut idx = 0;
        while idx < graph.storage.face_relations(face_id).wire_ref_ids.len() {
            let wr = graph.storage.face_relations(face_id).wire_ref_ids[idx];
            if graph.storage.is_ref_removed(wr.to_ref_id()) {
                idx += 1;
                continue;
            }
            let child = graph.storage.wire_ref(wr).child_wire_id;
            if child.is_valid_in(graph.storage.nb(NodeKind::Wire))
                && removed_nodes.contains(&child.to_node_id())
            {
                let _ = graph.storage.mark_removed_ref(wr.to_ref_id());
                graph.storage.detach_wire_from_face(face_id, wr);
                continue;
            }
            idx += 1;
        }
    }
    // Phase 6 shells
    for i in 0..graph.storage.nb(NodeKind::Shell) {
        let shell_id = ShellId::new(i);
        if graph.storage.is_node_removed(shell_id.to_node_id()) {
            continue;
        }
        let mut idx = 0;
        while idx < graph.storage.shell_relations(shell_id).face_ref_ids.len() {
            let fr = graph.storage.shell_relations(shell_id).face_ref_ids[idx];
            if graph.storage.is_ref_removed(fr.to_ref_id()) {
                idx += 1;
                continue;
            }
            let child = graph.storage.face_ref(fr).child_face_id;
            if child.is_valid_in(graph.storage.nb(NodeKind::Face))
                && removed_nodes.contains(&child.to_node_id())
            {
                let _ = graph.storage.mark_removed_ref(fr.to_ref_id());
                graph.storage.detach_face_from_shell(shell_id, fr);
                continue;
            }
            idx += 1;
        }
    }
    // Phase 7 solids
    for i in 0..graph.storage.nb(NodeKind::Solid) {
        let solid_id = SolidId::new(i);
        if graph.storage.is_node_removed(solid_id.to_node_id()) {
            continue;
        }
        let mut idx = 0;
        while idx < graph.storage.solid_relations(solid_id).shell_ref_ids.len() {
            let sr = graph.storage.solid_relations(solid_id).shell_ref_ids[idx];
            if graph.storage.is_ref_removed(sr.to_ref_id()) {
                idx += 1;
                continue;
            }
            let child = graph.storage.shell_ref(sr).child_shell_id;
            if child.is_valid_in(graph.storage.nb(NodeKind::Shell))
                && removed_nodes.contains(&child.to_node_id())
            {
                let _ = graph.storage.mark_removed_ref(sr.to_ref_id());
                graph.storage.detach_shell_from_solid(solid_id, sr);
                continue;
            }
            idx += 1;
        }
    }
    // Phase 8 compounds
    for i in 0..graph.storage.nb(NodeKind::Compound) {
        let compound_id = CompoundId::new(i);
        if graph.storage.is_node_removed(compound_id.to_node_id()) {
            continue;
        }
        let mut idx = 0;
        while idx < graph.storage.compound_relations(compound_id).child_ref_ids.len() {
            let cr = graph.storage.compound_relations(compound_id).child_ref_ids[idx];
            if graph.storage.is_ref_removed(cr.to_ref_id()) {
                idx += 1;
                continue;
            }
            let child = graph.storage.child_ref(cr).child_node_id;
            if child.is_valid() && removed_nodes.contains(&child) {
                let _ = graph.storage.mark_removed_ref(cr.to_ref_id());
                graph.storage.detach_child_from_compound(compound_id, cr);
                continue;
            }
            idx += 1;
        }
    }
    // Phase 9 compsolids
    for i in 0..graph.storage.nb(NodeKind::CompSolid) {
        let cs_id = CompSolidId::new(i);
        if graph.storage.is_node_removed(cs_id.to_node_id()) {
            continue;
        }
        let mut idx = 0;
        while idx < graph.storage.compsolid_relations(cs_id).solid_ref_ids.len() {
            let sr = graph.storage.compsolid_relations(cs_id).solid_ref_ids[idx];
            if graph.storage.is_ref_removed(sr.to_ref_id()) {
                idx += 1;
                continue;
            }
            let child = graph.storage.solid_ref(sr).child_solid_id;
            if child.is_valid_in(graph.storage.nb(NodeKind::Solid))
                && removed_nodes.contains(&child.to_node_id())
            {
                let _ = graph.storage.mark_removed_ref(sr.to_ref_id());
                graph.storage.detach_solid_from_compsolid(cs_id, sr);
                continue;
            }
            idx += 1;
        }
    }
}
