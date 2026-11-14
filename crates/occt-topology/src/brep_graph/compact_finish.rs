//! Product rebuild, UID counters, and swap for `BRepGraph_Compact::Perform`.
//!
//! Source: `BRepGraph_Compact.cxx:928-1477`.

use std::collections::HashSet;

use occt_core::toploc::TopLocLocation;

use super::compact::{CompactCachePolicy, CompactMaps, CompactOptions};
use super::copy_remap::{CopyMode, CopyRemap};
use super::definition::{OccurrenceDef, ProductDef};
use super::graph::BRepGraph;
use super::layer_history::HistoryKind;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::RefKind;
use super::{OccurrenceId, ProductId};

/// Rebuild products / occurrences (`cxx:928-1119`).
pub(crate) fn rebuild_products(
    old: &BRepGraph,
    new: &mut BRepGraph,
    maps: &mut CompactMaps,
    reachable: Option<&HashSet<NodeId>>,
) {
    let storage = old.storage();
    for i in 0..storage.nb(NodeKind::Product) {
        let old_product = ProductId::new(i);
        let old_node = old_product.to_node_id();
        if let Some(filter) = reachable {
            if !filter.contains(&old_node) {
                continue;
            }
        }
        if storage.is_node_removed(old_node) {
            continue;
        }

        let mut new_product = ProductId::invalid();
        let old_shape_root = storage.product_shape_root(old_product);
        if old_shape_root.is_valid() && old_shape_root.kind.is_topology() {
            let new_shape_root = maps.remap_node(old_shape_root);
            if new_shape_root.is_valid() {
                let mut root_loc = TopLocLocation::identity();
                for &occ_ref in &storage.product_relations(old_product).occurrence_ref_ids {
                    if !occ_ref.is_valid_in(storage.nb_occurrence_refs())
                        || storage.is_ref_removed(occ_ref.to_ref_id())
                    {
                        continue;
                    }
                    let occ_ref_entry = storage.occurrence_ref(occ_ref);
                    let occ_id = occ_ref_entry.child_occurrence_id;
                    if !occ_id.is_valid_in(storage.nb(NodeKind::Occurrence))
                        || storage.is_node_removed(occ_id.to_node_id())
                    {
                        continue;
                    }
                    let child = storage.occurrence(occ_id).child_node_id;
                    if child.is_valid() && child.kind.is_topology() {
                        root_loc = occ_ref_entry.local_location.clone();
                        break;
                    }
                }
                new_product = new
                    .storage_mut()
                    .add_product_for_shape_root(new_shape_root, root_loc);
                if new_product.is_valid() {
                    let _ = new
                        .storage_mut()
                        .allocate_node_uid(new_product.to_node_id());
                    // UID for the auto-created occurrence.
                    let occ_refs = new
                        .storage()
                        .product_relations(new_product)
                        .occurrence_ref_ids
                        .clone();
                    for &occ_ref in &occ_refs {
                        let occ = new.storage().occurrence_ref(occ_ref).child_occurrence_id;
                        if occ.is_valid_in(new.storage().nb(NodeKind::Occurrence)) {
                            let _ = new.storage_mut().allocate_node_uid(occ.to_node_id());
                        }
                        let _ = new
                            .storage_mut()
                            .allocate_ref_uid(RefKind::Occurrence, occ_ref.index);
                    }
                    new.storage_mut().append_document_root(new_product);
                }
            }
        }

        if !new_product.is_valid() {
            new_product = {
                let dst = new.storage_mut();
                let id = dst.append_product(ProductDef::default());
                let _ = dst.allocate_node_uid(id.to_node_id());
                dst.append_document_root(id);
                id
            };
        }

        if !new_product.is_valid() {
            continue;
        }
        maps.products.insert(old_product, new_product);

        // Map part-root occurrence (`cxx:989-1045`).
        let mut old_part_occ = OccurrenceId::invalid();
        let mut old_part_occ_ref = None;
        for &occ_ref in &storage.product_relations(old_product).occurrence_ref_ids {
            if !occ_ref.is_valid_in(storage.nb_occurrence_refs())
                || storage.is_ref_removed(occ_ref.to_ref_id())
            {
                continue;
            }
            let occ_id = storage.occurrence_ref(occ_ref).child_occurrence_id;
            if !occ_id.is_valid_in(storage.nb(NodeKind::Occurrence))
                || storage.is_node_removed(occ_id.to_node_id())
            {
                continue;
            }
            let child = storage.occurrence(occ_id).child_node_id;
            if child.is_valid() && child.kind.is_topology() {
                old_part_occ = occ_id;
                old_part_occ_ref = Some(occ_ref);
                break;
            }
        }
        if !old_part_occ.is_valid() {
            continue;
        }
        for &new_occ_ref in &new.storage().product_relations(new_product).occurrence_ref_ids {
            let new_occ = new.storage().occurrence_ref(new_occ_ref).child_occurrence_id;
            if !new_occ.is_valid_in(new.storage().nb(NodeKind::Occurrence))
                || new.storage().is_node_removed(new_occ.to_node_id())
            {
                continue;
            }
            let child = new.storage().occurrence(new_occ).child_node_id;
            if child.is_valid() && child.kind.is_topology() {
                maps.occurrences.insert(old_part_occ, new_occ);
                if let Some(old_ref) = old_part_occ_ref {
                    maps.occurrence_refs.insert(old_ref, new_occ_ref);
                }
                break;
            }
        }
    }

    // Restore product-product assembly links (`cxx:1048-1119`).
    for i in 0..storage.nb(NodeKind::Product) {
        let old_parent = ProductId::new(i);
        let old_node = old_parent.to_node_id();
        if let Some(filter) = reachable {
            if !filter.contains(&old_node) {
                continue;
            }
        }
        if storage.is_node_removed(old_node) {
            continue;
        }
        let Some(&new_parent) = maps.products.get(&old_parent) else {
            continue;
        };
        for &occ_ref in &storage.product_relations(old_parent).occurrence_ref_ids {
            if !occ_ref.is_valid_in(storage.nb_occurrence_refs())
                || storage.is_ref_removed(occ_ref.to_ref_id())
            {
                continue;
            }
            let old_occ_ref = storage.occurrence_ref(occ_ref);
            let old_occ = old_occ_ref.child_occurrence_id;
            if !old_occ.is_valid_in(storage.nb(NodeKind::Occurrence))
                || storage.is_node_removed(old_occ.to_node_id())
            {
                continue;
            }
            let child_node = storage.occurrence(old_occ).child_node_id;
            if !child_node.is_valid() || child_node.kind != NodeKind::Product {
                continue;
            }
            let old_child_product = ProductId::new(child_node.index);
            let Some(&new_child) = maps.products.get(&old_child_product) else {
                continue;
            };
            let loc = old_occ_ref.local_location.clone();
            let new_occ = {
                let dst = new.storage_mut();
                let mut def = OccurrenceDef::default();
                def.child_node_id = new_child.to_node_id();
                let occ_id = dst.append_occurrence(def);
                let _ = dst.allocate_node_uid(occ_id.to_node_id());
                let new_ref = dst.attach_occurrence_to_product(new_parent, occ_id, loc);
                let _ = dst.allocate_ref_uid(RefKind::Occurrence, new_ref.index);
                (occ_id, new_ref)
            };
            maps.occurrences.entry(old_occ).or_insert(new_occ.0);
            maps.occurrence_refs.insert(occ_ref, new_occ.1);
        }
    }

    // Copy OwnGen/UID for products / occurrences that were remapped.
    for (&old_p, &new_p) in &maps.products {
        let old_def = storage.products[old_p.index as usize];
        let dst = &mut new.storage_mut().products[new_p.index as usize];
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
    for (&old_o, &new_o) in &maps.occurrences {
        let old_def = storage.occurrence(old_o);
        let dst = new.storage_mut().occurrence_mut(new_o);
        dst.base.own_gen = old_def.base.own_gen;
        dst.base.subtree_gen = old_def.base.subtree_gen;
        dst.base.uid = old_def.base.uid;
    }
}

/// Recompute next UID counters as max(UID)+1 (`cxx:1123-1246`).
pub(crate) fn recompute_uid_counters(graph: &mut BRepGraph) {
    let storage = graph.storage_mut();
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
        let mut max_uid = 0u32;
        for i in 0..storage.nb(kind) {
            let node = NodeId::new(kind, i);
            if let Some(base) = storage.base_def(node) {
                if base.uid > max_uid {
                    max_uid = base.uid;
                }
            }
        }
        storage.set_next_node_uid_counter(kind, max_uid.saturating_add(1));
    }

    recompute_ref_counter(storage, RefKind::Shell, storage.nb_shell_refs(), |s, i| {
        s.shell_refs[i as usize].base.uid
    });
    recompute_ref_counter(storage, RefKind::Face, storage.nb_face_refs(), |s, i| {
        s.face_refs[i as usize].base.uid
    });
    recompute_ref_counter(storage, RefKind::Wire, storage.nb_wire_refs(), |s, i| {
        s.wire_refs[i as usize].base.uid
    });
    recompute_ref_counter(storage, RefKind::Vertex, storage.nb_vertex_refs(), |s, i| {
        s.vertex_refs[i as usize].base.uid
    });
    recompute_ref_counter(storage, RefKind::Solid, storage.nb_solid_refs(), |s, i| {
        s.solid_refs[i as usize].base.uid
    });
    recompute_ref_counter(storage, RefKind::Child, storage.nb_child_refs(), |s, i| {
        s.child_refs[i as usize].base.uid
    });
    recompute_ref_counter(
        storage,
        RefKind::Occurrence,
        storage.nb_occurrence_refs(),
        |s, i| s.occurrence_refs[i as usize].base.uid,
    );
}

fn recompute_ref_counter(
    storage: &mut super::storage::Storage,
    kind: RefKind,
    nb: u32,
    uid_of: impl Fn(&super::storage::Storage, u32) -> u32,
) {
    let mut max_uid = 0u32;
    for i in 0..nb {
        let uid = uid_of(storage, i);
        if uid > max_uid {
            max_uid = uid;
        }
    }
    storage.set_next_ref_uid_counter(kind, max_uid.saturating_add(1));
}

/// Swap new graph into place and restore layers / originals (`cxx:1255-1477`).
pub(crate) fn swap_and_restore(
    graph: &mut BRepGraph,
    mut new_graph: BRepGraph,
    maps: &CompactMaps,
    options: CompactOptions,
    was_history_enabled: bool,
) {
    // Save layers before swap (`cxx:1257-1259`).
    let saved_registry = std::mem::replace(
        &mut graph.layer_registry,
        super::layer_registry::LayerRegistry::new(),
    );
    let saved_cache = std::mem::take(graph.cache_mesh_mut());
    let saved_derived = std::mem::take(graph.cache_derived_state_mut());

    // Capture original / shape bindings before swap (`cxx:1261-1271`).
    let mut original_bindings = Vec::new();
    graph
        .storage()
        .for_each_original_binding(|node, shape| {
            original_bindings.push((node, shape.clone()));
        });

    let item_remap = maps.build_item_remap();

    if options.cache_mode == CompactCachePolicy::CopyFresh {
        let mut remap = CopyRemap::with_map(graph, &mut new_graph, &item_remap, CopyMode::Compact);
        saved_cache.copy_fresh_to(&mut remap);
        saved_derived.copy_fresh_to(&mut remap);
    }

    // Swap (`cxx:1357-1358`).
    let old_root = graph.root();
    let old_flat = graph.flat_roots().to_vec();
    *graph = new_graph;

    // Restore layers (`cxx:1360-1370`).
    graph.layer_registry = saved_registry;
    if options.cache_mode == CompactCachePolicy::Drop {
        *graph.cache_mesh_mut() = saved_cache;
        graph.cache_mesh_mut().clear();
        *graph.cache_derived_state_mut() = saved_derived;
        graph.cache_derived_state_mut().clear();
    }

    // Remap root / flat roots.
    let node_remap = maps.build_node_remap();
    if let Some(&mapped) = node_remap.get(&old_root) {
        graph.set_root(mapped);
    } else {
        graph.set_root(NodeId::default());
    }
    let mut remapped_flat = Vec::new();
    for r in old_flat {
        if let Some(&mapped) = node_remap.get(&r) {
            remapped_flat.push(mapped);
        }
    }
    graph.append_flat_roots(remapped_flat);

    // `LayerRegistry().CopyLayersTo` Compact (`cxx:1372-1373`).
    graph.copy_layers_to_compact(&item_remap);

    // Restore original / definition shape bindings (`cxx:1424-1441`).
    for (old_id, shape) in original_bindings {
        if let Some(&new_id) = node_remap.get(&old_id) {
            graph.storage_mut().bind_original(new_id, &shape);
            graph
                .storage_mut()
                .set_definition_shape_binding(&shape, new_id);
        }
    }

    // History RecordBatch (`cxx:1443-1469`) when HistoryMode.
    if options.history_mode {
        let history = graph.layer_history_mut();
        history.set_enabled(true);
        let mut originals = Vec::with_capacity(node_remap.len());
        let mut replacements = Vec::with_capacity(node_remap.len());
        for (&old_id, &new_id) in &node_remap {
            originals.push(old_id);
            replacements.push(new_id);
        }
        if !originals.is_empty() {
            history.record_batch("Compact:Remap", &originals, &replacements, "", HistoryKind::Modified);
        }
    }

    // `Editor().CommitMutation` (`cxx:1472`).
    graph.editor_gen().commit_mutation();

    // Restore enabled state (`cxx:1473-1476`).
    graph.layer_history_mut().set_enabled(was_history_enabled);
}
