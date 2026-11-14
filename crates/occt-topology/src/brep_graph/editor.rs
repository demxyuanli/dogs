//! `BRepGraph::EditorView` — mutation-boundary subset.
//!
//! Source: `BRepGraph_EditorView.hxx` / `.cxx` (`ValidateMutationBoundary`
//! `:4800-4881`, `IsDeferredMode` `:1324`). SoftRemove subgraph cascade is
//! in `cascade.rs`; geometry / SetRef setters in `editor_setters.rs` /
//! `editor_refs.rs`. MutGuard bit-plane + RAII live in `mut_guard.rs`.

use super::cascade;
use super::graph::BRepGraph;
use super::layer::{kind_bit, ref_kind_bit};
use super::node_id::{NodeId, NodeKind, NODE_KIND_COUNT};
use super::rep_id::RepKind;
use super::storage::Storage;
use super::{CoEdgeId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, WireId};

/// `EditorView::BoundaryIssue` (`hxx:1327-1331`).
#[derive(Debug, Clone)]
pub struct BoundaryIssue {
    pub node_id: NodeId,
    pub description: String,
}

/// `BRepGraph::EditorView` const boundary checks.
pub struct EditorView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> EditorView<'a> {
    pub(crate) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    /// `IsDeferredMode` (`hxx:1324` / `EditorView.cxx:3388-3390`).
    pub fn is_deferred_mode(&self) -> bool {
        self.graph.storage().deferred_mode()
    }

    /// `ValidateMutationBoundary` (`cxx:4800-4881`).
    ///
    /// Returns true when no issues are found. Optional `issues` collects
    /// BoundaryIssue details.
    pub fn validate_mutation_boundary(
        &self,
        mut issues: Option<&mut Vec<BoundaryIssue>>,
    ) -> bool {
        let mut ok = true;
        let storage = self.graph.storage();

        if !validate_relations(storage) {
            ok = false;
            if let Some(out) = issues.as_mut() {
                out.push(BoundaryIssue {
                    node_id: NodeId::default(),
                    description: "Mutation boundary relation inconsistency".into(),
                });
            }
        }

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
            let cached = storage.nb_active(kind) as i32;
            let actual = count_active(storage, kind) as i32;
            if cached == actual {
                continue;
            }
            ok = false;
            if let Some(out) = issues.as_mut() {
                out.push(BoundaryIssue {
                    node_id: NodeId::invalid(kind),
                    description: format!(
                        "Mutation boundary active count mismatch for {}: cached={} actual={}",
                        kind_name(kind),
                        cached,
                        actual
                    ),
                });
            }
        }

        for i in 0..storage.nb(NodeKind::Occurrence) {
            let occ_id = OccurrenceId::new(i);
            if storage.is_node_removed(occ_id.to_node_id()) {
                continue;
            }
            let child = storage.occurrence(occ_id).child_node_id;
            if !child.is_valid() || is_valid_occurrence_child_kind(child.kind) {
                continue;
            }
            ok = false;
            if let Some(out) = issues.as_mut() {
                out.push(BoundaryIssue {
                    node_id: occ_id.to_node_id(),
                    description: format!(
                        "Storage occurrence child kind invalid at occurrence idx={}: child kind={}",
                        i, child.kind as u8
                    ),
                });
            }
        }

        ok
    }
}

/// `EditorView::GenOps` mutable subset (`RemoveSubgraph` / `RemoveNode`).
pub struct EditorGen<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> EditorGen<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `BeginDeferredInvalidation` (`EditorView.cxx:3117-3120`).
    pub fn begin_deferred_invalidation(&mut self) {
        self.graph.storage_mut().set_deferred_mode(true);
    }

    /// `EndDeferredInvalidation` (`EditorView.cxx:3124-3384`).
    pub fn end_deferred_invalidation(&mut self) {
        end_deferred_invalidation_impl(self.graph);
    }

    /// `CommitMutation` (`EditorView.cxx:4792-4796`).
    pub fn commit_mutation(&mut self) {
        let _ = EditorView::new(self.graph).validate_mutation_boundary(None);
    }

    /// `RemoveSubgraph` (`cxx:2266-2414`).
    pub fn remove_subgraph(&mut self, node: NodeId) {
        let item = super::item_id::ItemId::from_node(node);
        if !self.require_unlocked(item) || !self.require_no_active_guard(item) {
            return;
        }
        cascade::remove_subgraph(self.graph, node);
    }

    /// `RemoveNode` (`cxx:1855-2064`).
    pub fn remove_node(&mut self, node: NodeId) {
        let item = super::item_id::ItemId::from_node(node);
        if !self.require_unlocked(item) || !self.require_no_active_guard(item) {
            return;
        }
        cascade::remove_node(self.graph, node);
    }

    /// `ReplaceNode` (`cxx:2068-2240`).
    pub fn replace_node(&mut self, node: NodeId, replacement: NodeId) {
        let item = super::item_id::ItemId::from_node(node);
        if !self.require_unlocked(item) || !self.require_no_active_guard(item) {
            return;
        }
        cascade::replace_node(self.graph, node, replacement);
    }

    /// `Editor().Edges()` geometry setters.
    pub fn edges(&mut self) -> super::editor_setters::EdgeOps<'_> {
        super::editor_setters::EdgeOps::new(self.graph)
    }

    /// `Editor().CoEdges()` geometry setters.
    pub fn coedges(&mut self) -> super::editor_setters::CoEdgeOps<'_> {
        super::editor_setters::CoEdgeOps::new(self.graph)
    }

    /// `Editor().Faces()` geometry setters.
    pub fn faces(&mut self) -> super::editor_setters::FaceOps<'_> {
        super::editor_setters::FaceOps::new(self.graph)
    }
}

/// `EndDeferredInvalidation` body (`EditorView.cxx:3124-3384`).
fn end_deferred_invalidation_impl(graph: &mut BRepGraph) {
    if !graph.storage().deferred_mode() {
        return;
    }
    graph.storage_mut().set_deferred_mode(false);

    let deferred = std::mem::take(&mut graph.storage_mut().deferred_modified);
    if deferred.is_empty() {
        let deferred_refs = std::mem::take(&mut graph.storage_mut().deferred_ref_modified);
        if !deferred_refs.is_empty() && graph.layer_registry().has_ref_modification_subscribers() {
            let mut mask = 0i32;
            for r in &deferred_refs {
                mask |= ref_kind_bit(r.kind);
            }
            graph
                .layer_registry_mut()
                .dispatch_refs_modified(&deferred_refs, mask);
        }
        graph.storage_mut().clear_deferred_queues();
        return;
    }

    // Dense per-kind visited flags (`cxx:3158-3206`).
    let mut visited: [Vec<bool>; NODE_KIND_COUNT] = std::array::from_fn(|_| Vec::new());
    {
        let storage = graph.storage();
        let kind_counts: [u32; NODE_KIND_COUNT] = [
            storage.nb(NodeKind::Solid),
            storage.nb(NodeKind::Shell),
            storage.nb(NodeKind::Face),
            storage.nb(NodeKind::Wire),
            storage.nb(NodeKind::Edge),
            storage.nb(NodeKind::Vertex),
            storage.nb(NodeKind::Compound),
            storage.nb(NodeKind::CompSolid),
            storage.nb(NodeKind::CoEdge),
            0,
            storage.nb(NodeKind::Product),
            storage.nb(NodeKind::Occurrence),
        ];
        for (kind_idx, count) in kind_counts.into_iter().enumerate() {
            if count > 0 {
                visited[kind_idx] = vec![false; count as usize];
            }
        }
    }

    let mut all_modified: Vec<NodeId> = Vec::with_capacity(deferred.len() * 2);
    let mut modified_kinds_mask = 0i32;

    for node in deferred {
        if mark_deferred_visited(&mut visited, node) {
            all_modified.push(node);
            modified_kinds_mask |= kind_bit(node.kind);
        }
    }

    let mut i = 0usize;
    while i < all_modified.len() {
        let node = all_modified[i];
        i += 1;

        let parents = deferred_flush_parents(graph, node);
        for parent in parents {
            if !mark_deferred_visited(&mut visited, parent) {
                continue;
            }
            if graph.storage().is_node_removed(parent) || graph.storage().base_def(parent).is_none()
            {
                continue;
            }
            if let Some(base) = graph.storage_mut().base_def_mut(parent) {
                base.subtree_gen = base.subtree_gen.wrapping_add(1);
            }
            all_modified.push(parent);
            modified_kinds_mask |= kind_bit(parent.kind);
        }
    }

    if graph.layer_registry().has_modification_subscribers() && !all_modified.is_empty() {
        graph
            .layer_registry_mut()
            .dispatch_nodes_modified(&all_modified, modified_kinds_mask);
    }

    let deferred_refs = std::mem::take(&mut graph.storage_mut().deferred_ref_modified);
    if !deferred_refs.is_empty() && graph.layer_registry().has_ref_modification_subscribers() {
        let mut mask = 0i32;
        for r in &deferred_refs {
            mask |= ref_kind_bit(r.kind);
        }
        graph
            .layer_registry_mut()
            .dispatch_refs_modified(&deferred_refs, mask);
    }
    graph.storage_mut().clear_deferred_queues();
}

/// `markVisited` (`EditorView.cxx:3193-3206`).
fn mark_deferred_visited(visited: &mut [Vec<bool>; NODE_KIND_COUNT], node: NodeId) -> bool {
    let kind_idx = node.kind as usize;
    if kind_idx >= visited.len() {
        return false;
    }
    let arr = &mut visited[kind_idx];
    let idx = node.index as usize;
    if arr.is_empty() || idx >= arr.len() {
        return false;
    }
    if arr[idx] {
        return false;
    }
    arr[idx] = true;
    true
}

/// Parent collection for deferred SubtreeGen flush (`cxx:3251-3358`).
fn deferred_flush_parents(graph: &BRepGraph, node: NodeId) -> Vec<NodeId> {
    let storage = graph.storage();
    let mut parents = Vec::new();
    match node.kind {
        NodeKind::Vertex => {}
        NodeKind::Edge => {
            let mut wires = graph.topo().edges().wires_of(EdgeId::new(node.index));
            while wires.more() {
                parents.push(wires.current_id().to_node_id());
                wires.next();
            }
        }
        NodeKind::CoEdge => {
            let coedge = CoEdgeId::new(node.index);
            if coedge.is_valid_in(storage.nb(NodeKind::CoEdge))
                && !storage.is_node_removed(coedge.to_node_id())
            {
                let wire = storage.coedge(coedge).parent_wire_id;
                if wire.is_valid_in(storage.nb(NodeKind::Wire)) {
                    parents.push(wire.to_node_id());
                }
            }
        }
        NodeKind::Wire => {
            let wire = WireId::new(node.index);
            for &rid in &storage.wire_relations(wire).parent_wire_ref_ids {
                if !rid.is_valid_in(storage.nb_wire_refs())
                    || storage.is_ref_removed(rid.to_ref_id())
                {
                    continue;
                }
                let face = storage.wire_ref(rid).parent_face_id;
                if face.is_valid_in(storage.nb(NodeKind::Face)) {
                    parents.push(face.to_node_id());
                }
            }
        }
        NodeKind::Face => {
            let face = FaceId::new(node.index);
            for &rid in &storage.face_relations(face).parent_face_ref_ids {
                if !rid.is_valid_in(storage.nb_face_refs())
                    || storage.is_ref_removed(rid.to_ref_id())
                {
                    continue;
                }
                let shell = storage.face_ref(rid).parent_shell_id;
                if shell.is_valid_in(storage.nb(NodeKind::Shell)) {
                    parents.push(shell.to_node_id());
                }
            }
        }
        NodeKind::Shell => {
            let shell = ShellId::new(node.index);
            for &rid in &storage.shell_relations(shell).parent_shell_ref_ids {
                if !rid.is_valid_in(storage.nb_shell_refs())
                    || storage.is_ref_removed(rid.to_ref_id())
                {
                    continue;
                }
                let solid = storage.shell_ref(rid).parent_solid_id;
                if solid.is_valid_in(storage.nb(NodeKind::Solid)) {
                    parents.push(solid.to_node_id());
                }
            }
        }
        NodeKind::Occurrence => {
            let occ = OccurrenceId::new(node.index);
            for pi in 0..storage.nb(NodeKind::Product) {
                let product = ProductId::new(pi);
                if storage.is_node_removed(product.to_node_id()) {
                    continue;
                }
                for &rid in &storage.product_relations(product).occurrence_ref_ids {
                    if !rid.is_valid_in(storage.nb_occurrence_refs())
                        || storage.is_ref_removed(rid.to_ref_id())
                    {
                        continue;
                    }
                    if storage.occurrence_ref(rid).child_occurrence_id == occ {
                        parents.push(product.to_node_id());
                        break;
                    }
                }
            }
        }
        // Solid / Compound / CompSolid / Product (`cxx:3334-3356`).
        NodeKind::Solid | NodeKind::Compound | NodeKind::CompSolid | NodeKind::Product => {
            for &rid in storage.occurrence_refs_of_node(node) {
                if !rid.is_valid_in(storage.nb_occurrence_refs())
                    || storage.is_ref_removed(rid.to_ref_id())
                {
                    continue;
                }
                let occ = storage.occurrence_ref(rid).child_occurrence_id;
                if occ.is_valid_in(storage.nb(NodeKind::Occurrence))
                    && !storage.is_node_removed(occ.to_node_id())
                {
                    parents.push(occ.to_node_id());
                }
            }
        }
    }
    parents
}

fn kind_name(kind: NodeKind) -> &'static str {
    match kind {
        NodeKind::Vertex => "Vertex",
        NodeKind::Edge => "Edge",
        NodeKind::CoEdge => "CoEdge",
        NodeKind::Wire => "Wire",
        NodeKind::Face => "Face",
        NodeKind::Shell => "Shell",
        NodeKind::Solid => "Solid",
        NodeKind::Compound => "Compound",
        NodeKind::CompSolid => "CompSolid",
        NodeKind::Product => "Product",
        NodeKind::Occurrence => "Occurrence",
    }
}

fn is_valid_occurrence_child_kind(kind: NodeKind) -> bool {
    kind.is_topology() || kind == NodeKind::Product
}

fn count_active(storage: &Storage, kind: NodeKind) -> u32 {
    let n = storage.nb(kind);
    let mut count = 0u32;
    for i in 0..n {
        let id = NodeId::new(kind, i);
        if !storage.is_node_removed(id) {
            count += 1;
        }
    }
    count
}

/// `BRepGraphInc_Storage::ValidateRelations` coedge subset (`cxx:1537-1600+`).
pub(crate) fn validate_relations(storage: &Storage) -> bool {
    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        if storage.is_node_removed(coedge_id.to_node_id()) {
            continue;
        }
        let coedge = storage.coedge(coedge_id);
        let has_active_face = coedge.face_id.is_valid_in(storage.nb(NodeKind::Face))
            && !storage.is_node_removed(coedge.face_id.to_node_id());

        if coedge.curve2d_rep_id.is_valid() {
            if !coedge
                .curve2d_rep_id
                .is_valid_in(storage.nb_coedge_curves2d())
            {
                return false;
            }
            if !storage.is_rep_removed(RepKind::CoEdgeCurve2D, coedge.curve2d_rep_id.index)
                && (!has_active_face
                    || storage
                        .coedge_curve2d_rep(coedge.curve2d_rep_id)
                        .parent_coedge_id
                        != coedge_id)
            {
                return false;
            }
        }

        if coedge.polygon2d_rep_id.is_valid() {
            if !coedge
                .polygon2d_rep_id
                .is_valid_in(storage.nb_coedge_polygons2d())
            {
                return false;
            }
            if !storage.is_rep_removed(RepKind::CoEdgePolygon2D, coedge.polygon2d_rep_id.index)
                && (!has_active_face
                    || storage
                        .coedge_polygon2d_rep(coedge.polygon2d_rep_id)
                        .parent_coedge_id
                        != coedge_id)
            {
                return false;
            }
        }

        if coedge.polygon_on_tri_rep_id.is_valid() {
            if !coedge
                .polygon_on_tri_rep_id
                .is_valid_in(storage.nb_coedge_polygons_on_tri())
            {
                return false;
            }
            if !storage.is_rep_removed(
                RepKind::CoEdgePolygonOnTri,
                coedge.polygon_on_tri_rep_id.index,
            ) && (!has_active_face
                || storage
                    .coedge_polygon_on_tri_rep(coedge.polygon_on_tri_rep_id)
                    .parent_coedge_id
                    != coedge_id)
            {
                return false;
            }
        }

        if coedge.parent_wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
            let wire_rels = storage.wire_relations(coedge.parent_wire_id);
            if !wire_rels.coedge_ids.iter().any(|c| *c == coedge_id) {
                return false;
            }
        }
        if coedge.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
            let edge_rels = storage.edge_relations(coedge.child_edge_id);
            if !edge_rels.coedge_ids.iter().any(|c| *c == coedge_id) {
                return false;
            }
            if coedge.parent_wire_id.is_valid_in(storage.nb(NodeKind::Wire))
                && coedge.face_id.is_valid_in(storage.nb(NodeKind::Face))
            {
                let mut has_face_wire_use = false;
                for &wire_ref_id in &storage.face_relations(coedge.face_id).wire_ref_ids {
                    if !wire_ref_id.is_valid()
                        || wire_ref_id.index >= storage.nb_wire_refs()
                    {
                        continue;
                    }
                    if storage.is_ref_removed(wire_ref_id.to_ref_id()) {
                        continue;
                    }
                    let wire_ref = storage.wire_ref(wire_ref_id);
                    if wire_ref.parent_face_id == coedge.face_id
                        && wire_ref.child_wire_id == coedge.parent_wire_id
                    {
                        has_face_wire_use = true;
                        break;
                    }
                }
                if !has_face_wire_use {
                    return false;
                }
            }
        }
    }
    true
}
