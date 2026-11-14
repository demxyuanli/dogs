//! Generation / subgraph invalidation helpers from `BRepGraph.cxx`.
//!
//! Source: `BRepGraph.cxx` (`invalidateSubgraphImpl` `:504-655`,
//! `markModified` `:659-700`, `markParentSubtreeGen` `:838-859`,
//! `propagateSubtreeGen` `:863-979`).
//!
//! Immediate `DispatchNodeModified` / `DispatchRefModified` live on
//! `BRepGraph::mark_node_modified` / `mark_ref_modified` (`graph.rs`);
//! `Storage` only bumps gens / queues. Deferred flush still dispatches via
//! `EditorGen::end_deferred_invalidation` (`editor.rs`).

use std::collections::HashSet;

use super::node_id::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, NodeId, NodeKind, OccurrenceId, ProductId,
    ShellId, SolidId, VertexId, WireId,
};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, RefId, RefKind, ShellRefId, SolidRefId, VertexRefId,
    WireRefId,
};
use super::storage::Storage;

impl Storage {
    /// `BRepGraph::invalidateSubgraphImpl` (`cxx:504-655`).
    pub(crate) fn invalidate_subgraph_impl(&mut self, root: NodeId) {
        if !root.is_valid() || self.base_def(root).is_none() {
            return;
        }

        let nb_nodes = self.nb(NodeKind::Solid)
            + self.nb(NodeKind::Shell)
            + self.nb(NodeKind::Face)
            + self.nb(NodeKind::Wire)
            + self.nb(NodeKind::Edge)
            + self.nb(NodeKind::Vertex)
            + self.nb(NodeKind::Compound)
            + self.nb(NodeKind::CompSolid)
            + self.nb(NodeKind::Product)
            + self.nb(NodeKind::Occurrence);
        let max_depth = if nb_nodes > 0 { nb_nodes } else { 1 };

        struct StackEntry {
            node: NodeId,
            depth: u32,
        }

        let mut stack = vec![StackEntry {
            node: root,
            depth: 0,
        }];
        let mut visited: HashSet<NodeId> = HashSet::new();

        while let Some(current) = stack.pop() {
            if current.depth > max_depth
                || !current.node.is_valid()
                || !visited.insert(current.node)
            {
                continue;
            }
            if self.base_def(current.node).is_none() {
                continue;
            }

            if let Some(base) = self.base_def_mut(current.node) {
                base.own_gen = base.own_gen.wrapping_add(1);
                base.subtree_gen = base.subtree_gen.wrapping_add(1);
            }

            let next_depth = current.depth.wrapping_add(1);
            let mut push_child = |child: NodeId| {
                if child.is_valid() {
                    stack.push(StackEntry {
                        node: child,
                        depth: next_depth,
                    });
                }
            };

            match current.node.kind {
                NodeKind::Compound => {
                    let compound = CompoundId::new(current.node.index);
                    if !compound.is_valid_in(self.nb(NodeKind::Compound)) {
                        continue;
                    }
                    let refs = self.compound_relations(compound).child_ref_ids.clone();
                    for rid in refs {
                        if !rid.is_valid_in(self.nb_child_refs()) || self.is_ref_removed(rid.to_ref_id())
                        {
                            continue;
                        }
                        push_child(self.child_ref(rid).child_node_id);
                    }
                }
                NodeKind::CompSolid => {
                    let cs = CompSolidId::new(current.node.index);
                    if !cs.is_valid_in(self.nb(NodeKind::CompSolid)) {
                        continue;
                    }
                    let refs = self.compsolid_relations(cs).solid_ref_ids.clone();
                    for rid in refs {
                        if !rid.is_valid_in(self.nb_solid_refs()) || self.is_ref_removed(rid.to_ref_id())
                        {
                            continue;
                        }
                        push_child(self.solid_ref(rid).child_solid_id.to_node_id());
                    }
                }
                NodeKind::Solid => {
                    let solid = SolidId::new(current.node.index);
                    if !solid.is_valid_in(self.nb(NodeKind::Solid)) {
                        continue;
                    }
                    let refs = self.solid_relations(solid).shell_ref_ids.clone();
                    for rid in refs {
                        if !rid.is_valid_in(self.nb_shell_refs()) || self.is_ref_removed(rid.to_ref_id())
                        {
                            continue;
                        }
                        push_child(self.shell_ref(rid).child_shell_id.to_node_id());
                    }
                }
                NodeKind::Shell => {
                    let shell = ShellId::new(current.node.index);
                    if !shell.is_valid_in(self.nb(NodeKind::Shell)) {
                        continue;
                    }
                    let refs = self.shell_relations(shell).face_ref_ids.clone();
                    for rid in refs {
                        if !rid.is_valid_in(self.nb_face_refs()) || self.is_ref_removed(rid.to_ref_id())
                        {
                            continue;
                        }
                        push_child(self.face_ref(rid).child_face_id.to_node_id());
                    }
                }
                NodeKind::Face => {
                    let face = FaceId::new(current.node.index);
                    if !face.is_valid_in(self.nb(NodeKind::Face)) {
                        continue;
                    }
                    let refs = self.face_relations(face).wire_ref_ids.clone();
                    for rid in refs {
                        if !rid.is_valid_in(self.nb_wire_refs()) || self.is_ref_removed(rid.to_ref_id())
                        {
                            continue;
                        }
                        push_child(self.wire_ref(rid).child_wire_id.to_node_id());
                    }
                }
                NodeKind::Wire => {
                    let wire = WireId::new(current.node.index);
                    if !wire.is_valid_in(self.nb(NodeKind::Wire)) {
                        continue;
                    }
                    let coedges = self.wire_relations(wire).coedge_ids.clone();
                    for ce in coedges {
                        if !ce.is_valid_in(self.nb(NodeKind::CoEdge))
                            || self.is_node_removed(ce.to_node_id())
                        {
                            continue;
                        }
                        push_child(self.coedge(ce).child_edge_id.to_node_id());
                    }
                }
                NodeKind::Edge => {
                    let edge = EdgeId::new(current.node.index);
                    if !edge.is_valid_in(self.nb(NodeKind::Edge)) {
                        continue;
                    }
                    let e = *self.edge(edge);
                    for rid in [e.start_vertex_ref_id, e.end_vertex_ref_id] {
                        if !rid.is_valid_in(self.nb_vertex_refs())
                            || self.is_ref_removed(rid.to_ref_id())
                        {
                            continue;
                        }
                        push_child(self.vertex_ref(rid).child_vertex_id.to_node_id());
                    }
                }
                NodeKind::Product => {
                    let product = ProductId::new(current.node.index);
                    if !product.is_valid_in(self.nb(NodeKind::Product)) {
                        continue;
                    }
                    let refs = self.product_relations(product).occurrence_ref_ids.clone();
                    for rid in refs {
                        if !rid.is_valid_in(self.nb_occurrence_refs())
                            || self.is_ref_removed(rid.to_ref_id())
                        {
                            continue;
                        }
                        push_child(self.occurrence_ref(rid).child_occurrence_id.to_node_id());
                    }
                }
                NodeKind::Occurrence => {
                    let occ = OccurrenceId::new(current.node.index);
                    if !occ.is_valid_in(self.nb(NodeKind::Occurrence)) {
                        continue;
                    }
                    push_child(self.occurrence(occ).child_node_id);
                }
                _ => {}
            }
        }
    }

    /// `BRepGraph::markModified(NodeId)` (`cxx:659-673` / `:677-700`).
    ///
    /// Bumps OwnGen + SubtreeGen, advances the propagation wave, then either
    /// queues the node (deferred mode) or runs `propagateSubtreeGen`.
    pub(crate) fn mark_node_modified(&mut self, node: NodeId) {
        if !node.is_valid() || self.base_def(node).is_none() {
            return;
        }

        let wave = self.advance_propagation_wave();
        if let Some(base) = self.base_def_mut(node) {
            base.own_gen = base.own_gen.wrapping_add(1);
            base.subtree_gen = base.subtree_gen.wrapping_add(1);
            base.last_prop_wave = wave;
        }

        if self.deferred_mode {
            self.deferred_modified.push(node);
            return;
        }

        // `DispatchNodeModified` is applied by `BRepGraph::mark_node_modified`
        // (`BRepGraph.cxx:693-696`) after this Storage update.
        self.propagate_subtree_gen(node);
    }

    /// `BRepGraph::markParentSubtreeGen` (`cxx:838-859`).
    pub(crate) fn mark_parent_subtree_gen(&mut self, parent: NodeId) {
        let wave = self.propagation_wave();
        let Some(base) = self.base_def_mut(parent) else {
            return;
        };
        if base.last_prop_wave == wave {
            return;
        }
        base.last_prop_wave = wave;
        base.subtree_gen = base.subtree_gen.wrapping_add(1);
        self.propagate_subtree_gen(parent);
    }

    /// `BRepGraph::propagateSubtreeGen` (`cxx:863-979`).
    pub(crate) fn propagate_subtree_gen(&mut self, node: NodeId) {
        match node.kind {
            NodeKind::Vertex => {
                let vertex = VertexId::new(node.index);
                if !vertex.is_valid_in(self.nb(NodeKind::Vertex)) {
                    return;
                }
                let edges = self.vertex_relations(vertex).edge_ids.clone();
                for edge in edges {
                    self.mark_parent_subtree_gen(edge.to_node_id());
                }
            }
            NodeKind::Edge => {
                let edge = EdgeId::new(node.index);
                if !edge.is_valid_in(self.nb(NodeKind::Edge)) {
                    return;
                }
                let coedges = self.edge_relations(edge).coedge_ids.clone();
                for ce in coedges {
                    if !ce.is_valid_in(self.nb(NodeKind::CoEdge)) || self.is_node_removed(ce.to_node_id())
                    {
                        continue;
                    }
                    let wire = self.coedge(ce).parent_wire_id;
                    if wire.is_valid_in(self.nb(NodeKind::Wire))
                        && !self.is_node_removed(wire.to_node_id())
                    {
                        self.mark_parent_subtree_gen(wire.to_node_id());
                    }
                }
            }
            NodeKind::CoEdge => {
                let ce = CoEdgeId::new(node.index);
                if !ce.is_valid_in(self.nb(NodeKind::CoEdge)) || self.is_node_removed(ce.to_node_id())
                {
                    return;
                }
                let wire = self.coedge(ce).parent_wire_id;
                if wire.is_valid_in(self.nb(NodeKind::Wire)) {
                    self.mark_parent_subtree_gen(wire.to_node_id());
                }
            }
            NodeKind::Wire => {
                let wire = WireId::new(node.index);
                if !wire.is_valid_in(self.nb(NodeKind::Wire)) {
                    return;
                }
                let refs = self.wire_relations(wire).parent_wire_ref_ids.clone();
                for rid in refs {
                    if rid.is_valid_in(self.nb_wire_refs()) && !self.is_ref_removed(rid.to_ref_id()) {
                        self.mark_parent_subtree_gen(self.wire_ref(rid).parent_face_id.to_node_id());
                    }
                }
            }
            NodeKind::Face => {
                let face = FaceId::new(node.index);
                if !face.is_valid_in(self.nb(NodeKind::Face)) {
                    return;
                }
                let refs = self.face_relations(face).parent_face_ref_ids.clone();
                for rid in refs {
                    if rid.is_valid_in(self.nb_face_refs()) && !self.is_ref_removed(rid.to_ref_id()) {
                        self.mark_parent_subtree_gen(
                            self.face_ref(rid).parent_shell_id.to_node_id(),
                        );
                    }
                }
            }
            NodeKind::Shell => {
                let shell = ShellId::new(node.index);
                if !shell.is_valid_in(self.nb(NodeKind::Shell)) {
                    return;
                }
                let refs = self.shell_relations(shell).parent_shell_ref_ids.clone();
                for rid in refs {
                    if rid.is_valid_in(self.nb_shell_refs()) && !self.is_ref_removed(rid.to_ref_id())
                    {
                        self.mark_parent_subtree_gen(
                            self.shell_ref(rid).parent_solid_id.to_node_id(),
                        );
                    }
                }
            }
            NodeKind::Occurrence => {
                let occ = OccurrenceId::new(node.index);
                if !occ.is_valid_in(self.nb(NodeKind::Occurrence)) {
                    return;
                }
                let refs = self.occurrence_relations(occ).parent_occurrence_ref_ids.clone();
                for rid in refs {
                    if !rid.is_valid_in(self.nb_occurrence_refs())
                        || self.is_ref_removed(rid.to_ref_id())
                    {
                        continue;
                    }
                    let product = self.occurrence_ref(rid).parent_product_id;
                    if product.is_valid_in(self.nb(NodeKind::Product))
                        && !self.is_node_removed(product.to_node_id())
                    {
                        self.mark_parent_subtree_gen(product.to_node_id());
                    }
                }
            }
            _ => {
                // Solid / Compound / CompSolid / Product: occurrence parents.
                if node.kind.is_topology() || node.kind == NodeKind::Product {
                    let refs: Vec<OccurrenceRefId> =
                        self.occurrence_refs_of_node(node).to_vec();
                    for rid in refs {
                        if !rid.is_valid_in(self.nb_occurrence_refs())
                            || self.is_ref_removed(rid.to_ref_id())
                        {
                            continue;
                        }
                        let occ = self.occurrence_ref(rid).child_occurrence_id;
                        if occ.is_valid_in(self.nb(NodeKind::Occurrence))
                            && !self.is_node_removed(occ.to_node_id())
                        {
                            self.mark_parent_subtree_gen(occ.to_node_id());
                        }
                    }
                }
            }
        }
    }

    /// Parent node owning a reference (`UIDsView.cxx` `resolveRefParentNodeId`).
    pub(crate) fn resolve_ref_parent_node_id(&self, ref_id: RefId) -> NodeId {
        if !ref_id.is_valid() || !self.ref_in_range(ref_id) {
            return NodeId::default();
        }
        match ref_id.kind {
            RefKind::Shell => {
                let id = ShellRefId::new(ref_id.index);
                self.shell_ref(id).parent_solid_id.to_node_id()
            }
            RefKind::Face => {
                let id = FaceRefId::new(ref_id.index);
                self.face_ref(id).parent_shell_id.to_node_id()
            }
            RefKind::Wire => {
                let id = WireRefId::new(ref_id.index);
                self.wire_ref(id).parent_face_id.to_node_id()
            }
            RefKind::Solid => {
                let id = SolidRefId::new(ref_id.index);
                self.solid_ref(id).parent_compsolid_id.to_node_id()
            }
            RefKind::Child => {
                let id = ChildRefId::new(ref_id.index);
                self.child_ref(id).parent_compound_id.to_node_id()
            }
            RefKind::Occurrence => {
                let id = OccurrenceRefId::new(ref_id.index);
                self.occurrence_ref(id).parent_product_id.to_node_id()
            }
            RefKind::Vertex => {
                let id = VertexRefId::new(ref_id.index);
                self.vertex_ref(id).parent_edge_id.to_node_id()
            }
        }
    }
}
