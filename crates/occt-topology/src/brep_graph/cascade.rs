//! Soft-remove subgraph cascade — `RemoveSubgraph` / `RemoveNode`.
//!
//! Source: `BRepGraph_EditorView.cxx` (`RemoveNode` `:1855-2064`,
//! `RemoveSubgraph` `:2266-2414`, helpers `hasOtherActiveParent` /
//! `hasAnyActiveUsage` `:87-168`). Child/parent enumeration inlines
//! DirectChildren / DirectParents relation walks (ChildExplorer /
//! ParentExplorer full port remains separate).

use super::editor::validate_relations;
use super::graph::BRepGraph;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::{
    FaceRefId, RefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::rep_id::RepKind;
use super::storage::Storage;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};

/// `EditorView::GenOps::ReplaceNode` (`cxx:2068-2240`) subset.
pub fn replace_node(graph: &mut BRepGraph, node: NodeId, replacement: NodeId) {
    if !node.is_valid() || replacement == node {
        return;
    }
    {
        let storage = graph.storage();
        if !replacement.is_valid()
            || !replacement.is_valid_in(storage.nb(replacement.kind))
            || storage.is_node_removed(replacement)
        {
            remove_node(graph, node);
            return;
        }
    }
    let mut pending_marks = Vec::new();
    {
        let storage = &mut graph.storage;

        if node.kind == NodeKind::Edge && replacement.kind == NodeKind::Edge {
            if !node.is_valid_in(storage.nb(NodeKind::Edge))
                || storage.is_node_removed(replacement)
            {
                return;
            }
            rebind_coedges_for_edge_replacement(
                storage,
                EdgeId::new(node.index),
                EdgeId::new(replacement.index),
            );
        }

        if !node.is_valid_in(storage.nb(node.kind)) || storage.is_node_removed(node) {
            return;
        }

        // Propagate SubtreeGen upward before unbinding (`cxx:2111-2123`).
        match node.kind {
            NodeKind::Vertex | NodeKind::CoEdge | NodeKind::Product | NodeKind::Occurrence => {}
            _ => {
                storage.propagate_subtree_gen(node);
            }
        }

        match node.kind {
            NodeKind::Edge => {
                let edge_id = EdgeId::new(node.index);
                unbind_coedges_of_removed_edge(storage, edge_id);
                let edge = *storage.edge(edge_id);
                mark_owned_ref_removed(storage, edge.start_vertex_ref_id.to_ref_id());
                mark_owned_ref_removed(storage, edge.end_vertex_ref_id.to_ref_id());
            }
            NodeKind::CoEdge => {
                let coedge_id = CoEdgeId::new(node.index);
                let parent_wire = storage.coedge(coedge_id).parent_wire_id;
                if parent_wire.is_valid_in(storage.nb(NodeKind::Wire)) {
                    storage.detach_coedge_use(parent_wire, coedge_id);
                }
            }
            NodeKind::Wire => {
                let wire_id = WireId::new(node.index);
                let coedges = storage.wire_relations(wire_id).coedge_ids.clone();
                for coedge_id in coedges {
                    if coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                        && !storage.is_node_removed(coedge_id.to_node_id())
                    {
                        storage.detach_coedge_use(wire_id, coedge_id);
                        storage.mark_node_removed(coedge_id.to_node_id());
                        pending_marks.push(coedge_id.to_node_id());
                    }
                }
                for i in 0..storage.nb(NodeKind::CoEdge) {
                    let coedge_id = CoEdgeId::new(i);
                    if storage.is_node_removed(coedge_id.to_node_id()) {
                        continue;
                    }
                    if storage.coedge(coedge_id).parent_wire_id == wire_id {
                        storage.detach_coedge_use(wire_id, coedge_id);
                        storage.mark_node_removed(coedge_id.to_node_id());
                        pending_marks.push(coedge_id.to_node_id());
                    }
                }
            }
            _ => {}
        }

        if !storage.is_node_removed(node) {
            storage.mark_node_removed(node);
            if node.kind == NodeKind::Product {
                storage.remove_from_root_products(ProductId::new(node.index));
            }
        }
        if let Some(base) = storage.base_def_mut(node) {
            base.own_gen = base.own_gen.wrapping_add(1);
            base.subtree_gen = base.subtree_gen.wrapping_add(1);
        }
        storage.unbind_node_uid(node);
    }

    for marked in pending_marks {
        graph.mark_node_modified(marked);
    }

    // `LayerRegistry.DispatchOnNodeReplaced` (`cxx:2238-2239`).
    let BRepGraph {
        storage,
        layer_registry,
        ..
    } = graph;
    let layer_lock = layer_registry
        .find_mut::<super::layer_lock::LayerLock>(super::layer::LAYER_LOCK_ID)
        .expect("LayerLock ensured");
    layer_lock.on_node_replaced(storage, node, replacement);
}

fn rebind_coedges_for_edge_replacement(
    storage: &mut Storage,
    source: EdgeId,
    replacement: EdgeId,
) {
    let coedges = storage.edge_relations(source).coedge_ids.clone();
    for coedge_id in coedges {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            continue;
        }
        if storage.is_node_removed(coedge_id.to_node_id())
            || storage.coedge(coedge_id).child_edge_id != source
        {
            continue;
        }
        storage.coedge_mut(coedge_id).child_edge_id = replacement;
        storage.rebind_coedge_edge(coedge_id, source, replacement);
    }
}

fn unbind_coedges_of_removed_edge(storage: &mut Storage, edge_id: EdgeId) {
    let coedges = storage.edge_relations(edge_id).coedge_ids.clone();
    for coedge_id in coedges {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            continue;
        }
        if storage.is_node_removed(coedge_id.to_node_id()) {
            continue;
        }
        if storage.coedge(coedge_id).child_edge_id == edge_id {
            storage.coedge_mut(coedge_id).child_edge_id = EdgeId::invalid();
            storage.rebind_coedge_edge(coedge_id, edge_id, EdgeId::invalid());
        }
    }
}

/// `EditorView::GenOps::RemoveSubgraph` (`cxx:2266-2414`).
pub fn remove_subgraph(graph: &mut BRepGraph, node: NodeId) {
    if !node.is_valid() {
        return;
    }
    graph.storage.increment_remove_subgraph_depth();
    let is_outermost = graph.storage.remove_subgraph_depth() == 1;

    match node.kind {
        NodeKind::Product => {
            if node.is_valid_in(graph.storage.nb(NodeKind::Product)) {
                let product_id = ProductId::new(node.index);
                let occ_indices: Vec<u32> = graph
                    .storage
                    .product_relations(product_id)
                    .occurrence_ref_ids
                    .iter()
                    .filter_map(|&ref_id| {
                        if !ref_id.is_valid_in(graph.storage.nb_occurrence_refs())
                            || graph.storage.is_ref_removed(ref_id.to_ref_id())
                        {
                            return None;
                        }
                        let occ = graph.storage.occurrence_ref(ref_id).child_occurrence_id;
                        occ.is_valid_in(graph.storage.nb(NodeKind::Occurrence))
                            .then_some(occ.index)
                    })
                    .collect();
                for occ_idx in occ_indices {
                    remove_subgraph(graph, OccurrenceId::new(occ_idx).to_node_id());
                }
            }
        }
        NodeKind::Occurrence => {
            if node.is_valid_in(graph.storage.nb(NodeKind::Occurrence)) {
                let occ_id = OccurrenceId::new(node.index);
                let child = graph.storage.occurrence(occ_id).child_node_id;
                if child.is_valid()
                    && child.kind.is_topology()
                    && !has_any_active_usage(&graph.storage, child)
                {
                    remove_subgraph(graph, child);
                }

                let mut parent_products = Vec::new();
                for i in 0..graph.storage.nb(NodeKind::Product) {
                    let product_id = ProductId::new(i);
                    if product_has_occurrence(&graph.storage, product_id, occ_id) {
                        parent_products.push(product_id);
                    }
                }
                for product_id in parent_products {
                    if !product_id.is_valid_in(graph.storage.nb(NodeKind::Product))
                        || graph.storage.is_node_removed(product_id.to_node_id())
                    {
                        continue;
                    }
                    let ref_ids = graph
                        .storage
                        .product_relations(product_id)
                        .occurrence_ref_ids
                        .clone();
                    for ref_id in ref_ids {
                        if !ref_id.is_valid_in(graph.storage.nb_occurrence_refs()) {
                            continue;
                        }
                        let entry = graph.storage.occurrence_ref(ref_id);
                        if !graph.storage.is_ref_removed(ref_id.to_ref_id())
                            && entry.child_occurrence_id == occ_id
                        {
                            graph.storage.mark_removed_ref(ref_id.to_ref_id());
                            graph
                                .storage
                                .detach_occurrence_from_product(product_id, ref_id);
                            break;
                        }
                    }
                }

                if child.is_valid() && child.kind == NodeKind::Product {
                    let child_product = ProductId::new(child.index);
                    if child_product.is_valid_in(graph.storage.nb(NodeKind::Product))
                        && !graph.storage.is_node_removed(child)
                        && !has_any_active_usage(&graph.storage, child)
                    {
                        graph.storage.append_document_root(child_product);
                    }
                }
            }
        }
        _ => {
            let children = direct_children(&graph.storage, node);
            for child in children {
                if !has_other_active_parent(&graph.storage, child, node) {
                    remove_subgraph(graph, child);
                }
            }
        }
    }

    remove_node(graph, node);

    graph.storage.decrement_remove_subgraph_depth();
    if is_outermost {
        let _ = validate_relations(&graph.storage);
    }
}

/// `EditorView::GenOps::RemoveNode` (`cxx:1855-2064`) subset.
pub fn remove_node(graph: &mut BRepGraph, node: NodeId) {
    let storage = &mut graph.storage;
    if !node.is_valid_in(storage.nb(node.kind)) || storage.is_node_removed(node) {
        return;
    }

    match node.kind {
        NodeKind::Edge => {
            let edge_id = EdgeId::new(node.index);
            let edge = *storage.edge(edge_id);
            let start_vtx = if edge.start_vertex_ref_id.is_valid_in(storage.nb_vertex_refs()) {
                storage
                    .vertex_ref(edge.start_vertex_ref_id)
                    .child_vertex_id
            } else {
                VertexId::invalid()
            };
            let end_vtx = if edge.end_vertex_ref_id.is_valid_in(storage.nb_vertex_refs()) {
                storage.vertex_ref(edge.end_vertex_ref_id).child_vertex_id
            } else {
                VertexId::invalid()
            };
            mark_owned_ref_removed(storage, edge.start_vertex_ref_id.to_ref_id());
            mark_owned_ref_removed(storage, edge.end_vertex_ref_id.to_ref_id());
            storage.rebind_vertex_edge(
                start_vtx,
                VertexId::invalid(),
                edge_id,
                VertexRefId::invalid(),
            );
            storage.rebind_vertex_edge(
                end_vtx,
                VertexId::invalid(),
                edge_id,
                VertexRefId::invalid(),
            );
            let curve3d = storage.edge(edge_id).curve3d_rep_id;
            let poly3d = storage.edge(edge_id).polygon3d_rep_id;
            if curve3d.is_valid() {
                storage.mark_rep_removed(RepKind::EdgeCurve3D, curve3d.index);
            }
            if poly3d.is_valid() {
                storage.mark_rep_removed(RepKind::EdgePolygon3D, poly3d.index);
            }
        }
        NodeKind::CoEdge => {
            let coedge_id = CoEdgeId::new(node.index);
            let parent_wire = storage.coedge(coedge_id).parent_wire_id;
            let curve2d = storage.coedge(coedge_id).curve2d_rep_id;
            let poly2d = storage.coedge(coedge_id).polygon2d_rep_id;
            let poly_tri = storage.coedge(coedge_id).polygon_on_tri_rep_id;
            if curve2d.is_valid() {
                storage.mark_rep_removed(RepKind::CoEdgeCurve2D, curve2d.index);
            }
            if poly2d.is_valid() {
                storage.mark_rep_removed(RepKind::CoEdgePolygon2D, poly2d.index);
            }
            if poly_tri.is_valid() {
                storage.mark_rep_removed(RepKind::CoEdgePolygonOnTri, poly_tri.index);
            }
            if parent_wire.is_valid_in(storage.nb(NodeKind::Wire)) {
                storage.detach_coedge_use(parent_wire, coedge_id);
            }
        }
        NodeKind::Face => {
            let face_id = FaceId::new(node.index);
            storage.mark_node_removed(node);
            let surface = storage.face(face_id).surface_rep_id;
            let tri = storage.face(face_id).triangulation_rep_id;
            if surface.is_valid() {
                storage.mark_rep_removed(RepKind::FaceSurface, surface.index);
            }
            if tri.is_valid() {
                storage.mark_rep_removed(RepKind::FaceTriangulation, tri.index);
            }
            while let Some(&wire_ref_id) = storage.face_relations(face_id).wire_ref_ids.first() {
                mark_owned_ref_removed(storage, wire_ref_id.to_ref_id());
                storage.detach_wire_from_face(face_id, wire_ref_id);
            }
            while let Some(&face_ref_id) =
                storage.face_relations(face_id).parent_face_ref_ids.first()
            {
                let parent_shell = if face_ref_id.is_valid_in(storage.nb_face_refs()) {
                    storage.face_ref(face_ref_id).parent_shell_id
                } else {
                    ShellId::invalid()
                };
                mark_owned_ref_removed(storage, face_ref_id.to_ref_id());
                if parent_shell.is_valid_in(storage.nb(NodeKind::Shell)) {
                    storage.detach_face_from_shell(parent_shell, face_ref_id);
                }
            }
            for i in 0..storage.nb(NodeKind::CoEdge) {
                let coedge_id = CoEdgeId::new(i);
                if storage.coedge(coedge_id).face_id != face_id {
                    continue;
                }
                let coedge = storage.coedge_mut(coedge_id);
                coedge.face_id = FaceId::invalid();
                if coedge.curve2d_rep_id.is_valid() {
                    let rid = coedge.curve2d_rep_id;
                    storage.mark_rep_removed(RepKind::CoEdgeCurve2D, rid.index);
                }
                let coedge = storage.coedge_mut(coedge_id);
                if coedge.polygon2d_rep_id.is_valid() {
                    let rid = coedge.polygon2d_rep_id;
                    storage.mark_rep_removed(RepKind::CoEdgePolygon2D, rid.index);
                }
                let coedge = storage.coedge_mut(coedge_id);
                if coedge.polygon_on_tri_rep_id.is_valid() {
                    let rid = coedge.polygon_on_tri_rep_id;
                    storage.mark_rep_removed(RepKind::CoEdgePolygonOnTri, rid.index);
                }
            }
        }
        NodeKind::Shell => {
            let shell_id = ShellId::new(node.index);
            for &ref_id in &storage.shell_relations(shell_id).face_ref_ids.clone() {
                mark_owned_ref_removed(storage, ref_id.to_ref_id());
            }
        }
        NodeKind::Solid => {
            let solid_id = SolidId::new(node.index);
            for &ref_id in &storage.solid_relations(solid_id).shell_ref_ids.clone() {
                mark_owned_ref_removed(storage, ref_id.to_ref_id());
            }
        }
        NodeKind::CompSolid => {
            let id = CompSolidId::new(node.index);
            for &ref_id in &storage.compsolid_relations(id).solid_ref_ids.clone() {
                mark_owned_ref_removed(storage, ref_id.to_ref_id());
            }
        }
        NodeKind::Compound => {
            let id = CompoundId::new(node.index);
            for &ref_id in &storage.compound_relations(id).child_ref_ids.clone() {
                mark_owned_ref_removed(storage, ref_id.to_ref_id());
            }
        }
        NodeKind::Product => {
            let id = ProductId::new(node.index);
            for &ref_id in &storage.product_relations(id).occurrence_ref_ids.clone() {
                mark_owned_ref_removed(storage, ref_id.to_ref_id());
            }
        }
        _ => {}
    }

    if !storage.is_node_removed(node) {
        storage.mark_node_removed(node);
        if node.kind == NodeKind::Product {
            storage.remove_from_root_products(ProductId::new(node.index));
        }
    }

    if let Some(base) = storage.base_def_mut(node) {
        base.own_gen = base.own_gen.wrapping_add(1);
        base.subtree_gen = base.subtree_gen.wrapping_add(1);
    }
    storage.unbind_node_uid(node);
}

fn mark_owned_ref_removed(storage: &mut Storage, ref_id: RefId) {
    if !ref_id.is_valid() || storage.is_ref_removed(ref_id) {
        return;
    }
    let _ = storage.mark_removed_ref(ref_id);
}

fn product_has_occurrence(storage: &Storage, product_id: ProductId, occ_id: OccurrenceId) -> bool {
    for &ref_id in &storage.product_relations(product_id).occurrence_ref_ids {
        if ref_id.is_valid_in(storage.nb_occurrence_refs())
            && !storage.is_ref_removed(ref_id.to_ref_id())
            && storage.occurrence_ref(ref_id).child_occurrence_id == occ_id
        {
            return true;
        }
    }
    false
}

/// DirectChildren subset of `BRepGraph_ChildExplorer` (`ChildExplorer.cxx:398-625`).
pub(crate) fn direct_children(storage: &Storage, node: NodeId) -> Vec<NodeId> {
    let mut out = Vec::new();
    if !node.is_valid_in(storage.nb(node.kind)) || storage.is_node_removed(node) {
        return out;
    }
    match node.kind {
        NodeKind::Compound => {
            let id = CompoundId::new(node.index);
            for &ref_id in &storage.compound_relations(id).child_ref_ids {
                if !ref_id.is_valid_in(storage.nb_child_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let child = storage.child_ref(ref_id).child_node_id;
                if child.is_valid() {
                    out.push(child);
                }
            }
        }
        NodeKind::CompSolid => {
            let id = CompSolidId::new(node.index);
            for &ref_id in &storage.compsolid_relations(id).solid_ref_ids {
                push_ref_child_solid(storage, ref_id, &mut out);
            }
        }
        NodeKind::Solid => {
            let id = SolidId::new(node.index);
            for &ref_id in &storage.solid_relations(id).shell_ref_ids {
                push_ref_child_shell(storage, ref_id, &mut out);
            }
        }
        NodeKind::Shell => {
            let id = ShellId::new(node.index);
            for &ref_id in &storage.shell_relations(id).face_ref_ids {
                push_ref_child_face(storage, ref_id, &mut out);
            }
        }
        NodeKind::Face => {
            let id = FaceId::new(node.index);
            for &ref_id in &storage.face_relations(id).wire_ref_ids {
                push_ref_child_wire(storage, ref_id, &mut out);
            }
        }
        NodeKind::Wire => {
            let id = WireId::new(node.index);
            for &coedge_id in &storage.wire_relations(id).coedge_ids {
                if coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                    && !storage.is_node_removed(coedge_id.to_node_id())
                {
                    out.push(coedge_id.to_node_id());
                }
            }
        }
        NodeKind::Edge => {
            let edge = storage.edge(EdgeId::new(node.index));
            push_vertex_ref_child(storage, edge.start_vertex_ref_id, &mut out);
            push_vertex_ref_child(storage, edge.end_vertex_ref_id, &mut out);
        }
        NodeKind::CoEdge => {
            let edge_id = storage.coedge(CoEdgeId::new(node.index)).child_edge_id;
            if edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
                out.push(edge_id.to_node_id());
            }
        }
        _ => {}
    }
    out
}

fn push_ref_child_solid(storage: &Storage, ref_id: SolidRefId, out: &mut Vec<NodeId>) {
    if !ref_id.is_valid_in(storage.nb_solid_refs()) || storage.is_ref_removed(ref_id.to_ref_id()) {
        return;
    }
    let child = storage.solid_ref(ref_id).child_solid_id;
    if child.is_valid_in(storage.nb(NodeKind::Solid)) {
        out.push(child.to_node_id());
    }
}

fn push_ref_child_shell(storage: &Storage, ref_id: ShellRefId, out: &mut Vec<NodeId>) {
    if !ref_id.is_valid_in(storage.nb_shell_refs()) || storage.is_ref_removed(ref_id.to_ref_id()) {
        return;
    }
    let child = storage.shell_ref(ref_id).child_shell_id;
    if child.is_valid_in(storage.nb(NodeKind::Shell)) {
        out.push(child.to_node_id());
    }
}

fn push_ref_child_face(storage: &Storage, ref_id: FaceRefId, out: &mut Vec<NodeId>) {
    if !ref_id.is_valid_in(storage.nb_face_refs()) || storage.is_ref_removed(ref_id.to_ref_id()) {
        return;
    }
    let child = storage.face_ref(ref_id).child_face_id;
    if child.is_valid_in(storage.nb(NodeKind::Face)) {
        out.push(child.to_node_id());
    }
}

fn push_ref_child_wire(storage: &Storage, ref_id: WireRefId, out: &mut Vec<NodeId>) {
    if !ref_id.is_valid_in(storage.nb_wire_refs()) || storage.is_ref_removed(ref_id.to_ref_id()) {
        return;
    }
    let child = storage.wire_ref(ref_id).child_wire_id;
    if child.is_valid_in(storage.nb(NodeKind::Wire)) {
        out.push(child.to_node_id());
    }
}

fn push_vertex_ref_child(storage: &Storage, ref_id: VertexRefId, out: &mut Vec<NodeId>) {
    if !ref_id.is_valid() || !ref_id.is_valid_in(storage.nb_vertex_refs()) {
        return;
    }
    if storage.is_ref_removed(ref_id.to_ref_id()) {
        return;
    }
    let child = storage.vertex_ref(ref_id).child_vertex_id;
    if child.is_valid_in(storage.nb(NodeKind::Vertex)) {
        out.push(child.to_node_id());
    }
}

/// DirectParents subset of `BRepGraph_ParentExplorer` (`ParentExplorer.cxx:453-649`).
fn has_other_active_parent(storage: &Storage, child: NodeId, excluded: NodeId) -> bool {
    for parent in direct_parents(storage, child) {
        if parent != excluded {
            return true;
        }
    }
    false
}

pub(crate) fn has_any_active_usage(storage: &Storage, child: NodeId) -> bool {
    !direct_parents(storage, child).is_empty()
}

pub(crate) fn direct_parents(storage: &Storage, child: NodeId) -> Vec<NodeId> {
    let mut out = Vec::new();
    if !child.is_valid_in(storage.nb(child.kind)) || storage.is_node_removed(child) {
        return out;
    }
    match child.kind {
        NodeKind::Vertex => {
            let id = VertexId::new(child.index);
            for &edge_id in &storage.vertex_relations(id).edge_ids {
                if edge_id.is_valid_in(storage.nb(NodeKind::Edge))
                    && !storage.is_node_removed(edge_id.to_node_id())
                {
                    out.push(edge_id.to_node_id());
                }
            }
            push_compound_or_occurrence_parents(storage, child, &mut out);
        }
        NodeKind::Edge => {
            let id = EdgeId::new(child.index);
            for &coedge_id in &storage.edge_relations(id).coedge_ids {
                if coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                    && !storage.is_node_removed(coedge_id.to_node_id())
                {
                    out.push(coedge_id.to_node_id());
                }
            }
            push_compound_or_occurrence_parents(storage, child, &mut out);
        }
        NodeKind::CoEdge => {
            let wire_id = storage.coedge(CoEdgeId::new(child.index)).parent_wire_id;
            if wire_id.is_valid_in(storage.nb(NodeKind::Wire))
                && !storage.is_node_removed(wire_id.to_node_id())
            {
                out.push(wire_id.to_node_id());
            }
            push_compound_or_occurrence_parents(storage, child, &mut out);
        }
        NodeKind::Wire => {
            let id = WireId::new(child.index);
            for &ref_id in &storage.wire_relations(id).parent_wire_ref_ids {
                if !ref_id.is_valid_in(storage.nb_wire_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let face_id = storage.wire_ref(ref_id).parent_face_id;
                if face_id.is_valid_in(storage.nb(NodeKind::Face))
                    && !storage.is_node_removed(face_id.to_node_id())
                {
                    out.push(face_id.to_node_id());
                }
            }
            push_compound_or_occurrence_parents(storage, child, &mut out);
        }
        NodeKind::Face => {
            let id = FaceId::new(child.index);
            for &ref_id in &storage.face_relations(id).parent_face_ref_ids {
                if !ref_id.is_valid_in(storage.nb_face_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let shell_id = storage.face_ref(ref_id).parent_shell_id;
                if shell_id.is_valid_in(storage.nb(NodeKind::Shell))
                    && !storage.is_node_removed(shell_id.to_node_id())
                {
                    out.push(shell_id.to_node_id());
                }
            }
            push_compound_or_occurrence_parents(storage, child, &mut out);
        }
        NodeKind::Shell => {
            let id = ShellId::new(child.index);
            for &ref_id in &storage.shell_relations(id).parent_shell_ref_ids {
                if !ref_id.is_valid_in(storage.nb_shell_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let solid_id = storage.shell_ref(ref_id).parent_solid_id;
                if solid_id.is_valid_in(storage.nb(NodeKind::Solid))
                    && !storage.is_node_removed(solid_id.to_node_id())
                {
                    out.push(solid_id.to_node_id());
                }
            }
            push_compound_or_occurrence_parents(storage, child, &mut out);
        }
        NodeKind::Solid => {
            let id = SolidId::new(child.index);
            for &ref_id in &storage.solid_relations(id).parent_solid_ref_ids {
                if !ref_id.is_valid_in(storage.nb_solid_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let cs_id = storage.solid_ref(ref_id).parent_compsolid_id;
                if cs_id.is_valid_in(storage.nb(NodeKind::CompSolid))
                    && !storage.is_node_removed(cs_id.to_node_id())
                {
                    out.push(cs_id.to_node_id());
                }
            }
            push_compound_or_occurrence_parents(storage, child, &mut out);
        }
        NodeKind::Compound | NodeKind::CompSolid => {
            push_compound_or_occurrence_parents(storage, child, &mut out);
        }
        NodeKind::Product => {
            // Occurrence parents via reverse scan of occurrence defs.
            for i in 0..storage.nb(NodeKind::Occurrence) {
                let occ_id = OccurrenceId::new(i);
                if storage.is_node_removed(occ_id.to_node_id()) {
                    continue;
                }
                if storage.occurrence(occ_id).child_node_id == child {
                    out.push(occ_id.to_node_id());
                }
            }
        }
        NodeKind::Occurrence => {
            let id = OccurrenceId::new(child.index);
            for &ref_id in &storage.occurrence_relations(id).parent_occurrence_ref_ids {
                if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let product_id = storage.occurrence_ref(ref_id).parent_product_id;
                if product_id.is_valid_in(storage.nb(NodeKind::Product))
                    && !storage.is_node_removed(product_id.to_node_id())
                {
                    out.push(product_id.to_node_id());
                }
            }
        }
    }
    out
}

fn push_compound_or_occurrence_parents(
    storage: &Storage,
    child: NodeId,
    out: &mut Vec<NodeId>,
) {
    for &ref_id in storage.compound_refs_of_node(child) {
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let parent = storage.child_ref(ref_id).parent_compound_id;
        if parent.is_valid_in(storage.nb(NodeKind::Compound))
            && !storage.is_node_removed(parent.to_node_id())
        {
            out.push(parent.to_node_id());
        }
    }
    for &ref_id in storage.occurrence_refs_of_node(child) {
        if storage.is_ref_removed(ref_id.to_ref_id()) {
            continue;
        }
        let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
        if occ_id.is_valid_in(storage.nb(NodeKind::Occurrence))
            && !storage.is_node_removed(occ_id.to_node_id())
            && storage.occurrence(occ_id).child_node_id == child
        {
            out.push(occ_id.to_node_id());
        }
    }
}
