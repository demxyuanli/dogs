//! `BRepGraph_Compact` — rebuild-and-swap compaction of soft-removed slots.
//!
//! Source: `BRepGraph_Compact.hxx` / `.cxx` (~1478 lines). Topology rebuild in
//! `compact_rebuild.rs`; product/UID/swap finish in `compact_finish.rs`.
//!
//! Distinct from `CopyMode::Compact` in `copy_remap.rs` (layer copy context).

use std::collections::{HashMap, HashSet};

use super::cascade;
use super::copy_remap::CopyMode;
use super::graph::BRepGraph;
use super::item_id::ItemId;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::storage::Storage;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};

/// `BRepGraph_Compact::Options::CachePolicy` (`hxx:37-41`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum CompactCachePolicy {
    #[default]
    Drop,
    CopyFresh,
}

/// `BRepGraph_Compact::Options` (`hxx:35-45`).
#[derive(Debug, Clone, Copy)]
pub struct CompactOptions {
    /// Record index remapping in history (`hxx:43`).
    pub history_mode: bool,
    /// Runtime cache migration policy (`hxx:44`).
    pub cache_mode: CompactCachePolicy,
}

impl Default for CompactOptions {
    fn default() -> Self {
        Self {
            history_mode: true,
            cache_mode: CompactCachePolicy::Drop,
        }
    }
}

/// `BRepGraph_Compact::Result` (`hxx:48-64`).
#[derive(Debug, Clone, Copy, Default)]
pub struct CompactResult {
    pub nb_removed_vertices: u32,
    pub nb_removed_edges: u32,
    pub nb_removed_wires: u32,
    pub nb_removed_faces: u32,
    pub nb_removed_shells: u32,
    pub nb_removed_solids: u32,
    pub nb_removed_compounds: u32,
    pub nb_removed_compsolids: u32,
    pub nb_removed_surfaces: u32,
    pub nb_removed_curves: u32,
    pub nb_nodes_before: u32,
    pub nb_nodes_after: u32,
    /// Active defs not present in any remap (orphans + drop-outs).
    pub nb_unmapped_active_defs: u32,
}

/// Old->new index maps built during compaction (`cxx:233-294`).
pub(crate) struct CompactMaps {
    pub vertices: HashMap<VertexId, VertexId>,
    pub edges: HashMap<EdgeId, EdgeId>,
    pub coedges: HashMap<CoEdgeId, CoEdgeId>,
    pub wires: HashMap<WireId, WireId>,
    pub faces: HashMap<FaceId, FaceId>,
    pub shells: HashMap<ShellId, ShellId>,
    pub solids: HashMap<SolidId, SolidId>,
    pub compounds: HashMap<CompoundId, CompoundId>,
    pub compsolids: HashMap<CompSolidId, CompSolidId>,
    pub products: HashMap<ProductId, ProductId>,
    pub occurrences: HashMap<OccurrenceId, OccurrenceId>,
    pub vertex_refs: HashMap<VertexRefId, VertexRefId>,
    pub wire_refs: HashMap<WireRefId, WireRefId>,
    pub face_refs: HashMap<FaceRefId, FaceRefId>,
    pub shell_refs: HashMap<ShellRefId, ShellRefId>,
    pub child_refs: HashMap<ChildRefId, ChildRefId>,
    pub solid_refs: HashMap<SolidRefId, SolidRefId>,
    pub occurrence_refs: HashMap<OccurrenceRefId, OccurrenceRefId>,
}

impl CompactMaps {
    fn new() -> Self {
        Self {
            vertices: HashMap::new(),
            edges: HashMap::new(),
            coedges: HashMap::new(),
            wires: HashMap::new(),
            faces: HashMap::new(),
            shells: HashMap::new(),
            solids: HashMap::new(),
            compounds: HashMap::new(),
            compsolids: HashMap::new(),
            products: HashMap::new(),
            occurrences: HashMap::new(),
            vertex_refs: HashMap::new(),
            wire_refs: HashMap::new(),
            face_refs: HashMap::new(),
            shell_refs: HashMap::new(),
            child_refs: HashMap::new(),
            solid_refs: HashMap::new(),
            occurrence_refs: HashMap::new(),
        }
    }

    /// `remapNodeId` (`cxx:73-134`).
    pub(crate) fn remap_node(&self, id: NodeId) -> NodeId {
        if !id.is_valid() {
            return NodeId::default();
        }
        match id.kind {
            NodeKind::Vertex => self
                .vertices
                .get(&VertexId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            NodeKind::Edge => self
                .edges
                .get(&EdgeId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            NodeKind::Wire => self
                .wires
                .get(&WireId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            NodeKind::Face => self
                .faces
                .get(&FaceId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            NodeKind::Shell => self
                .shells
                .get(&ShellId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            NodeKind::Solid => self
                .solids
                .get(&SolidId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            NodeKind::Compound => self
                .compounds
                .get(&CompoundId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            NodeKind::CompSolid => self
                .compsolids
                .get(&CompSolidId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            NodeKind::CoEdge => self
                .coedges
                .get(&CoEdgeId::from_node_id(id))
                .map(|n| n.to_node_id())
                .unwrap_or_default(),
            // Product/Occurrence remapped independently (`cxx:129-131`).
            _ => NodeId::default(),
        }
    }

    /// Build ItemId remap covering nodes and refs (`cxx:1273-1346`).
    pub(crate) fn build_item_remap(&self) -> HashMap<ItemId, ItemId> {
        let mut item_remap = HashMap::new();
        let mut bind_node = |old: NodeId, new: NodeId| {
            if old.is_valid() && new.is_valid() {
                item_remap.insert(ItemId::from_node(old), ItemId::from_node(new));
            }
        };
        for (&o, &n) in &self.vertices {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.edges {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.coedges {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.wires {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.faces {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.shells {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.solids {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.compounds {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.compsolids {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.products {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.occurrences {
            bind_node(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.vertex_refs {
            item_remap.insert(ItemId::from_ref(o.to_ref_id()), ItemId::from_ref(n.to_ref_id()));
        }
        for (&o, &n) in &self.wire_refs {
            item_remap.insert(ItemId::from_ref(o.to_ref_id()), ItemId::from_ref(n.to_ref_id()));
        }
        for (&o, &n) in &self.face_refs {
            item_remap.insert(ItemId::from_ref(o.to_ref_id()), ItemId::from_ref(n.to_ref_id()));
        }
        for (&o, &n) in &self.shell_refs {
            item_remap.insert(ItemId::from_ref(o.to_ref_id()), ItemId::from_ref(n.to_ref_id()));
        }
        for (&o, &n) in &self.child_refs {
            item_remap.insert(ItemId::from_ref(o.to_ref_id()), ItemId::from_ref(n.to_ref_id()));
        }
        for (&o, &n) in &self.solid_refs {
            item_remap.insert(ItemId::from_ref(o.to_ref_id()), ItemId::from_ref(n.to_ref_id()));
        }
        for (&o, &n) in &self.occurrence_refs {
            item_remap.insert(ItemId::from_ref(o.to_ref_id()), ItemId::from_ref(n.to_ref_id()));
        }
        item_remap
    }

    /// Unified NodeId remap (`cxx:1375-1422`).
    pub(crate) fn build_node_remap(&self) -> HashMap<NodeId, NodeId> {
        let mut remap = HashMap::new();
        let mut bind = |old: NodeId, new: NodeId| {
            if old.is_valid() && new.is_valid() {
                remap.insert(old, new);
            }
        };
        for (&o, &n) in &self.vertices {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.edges {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.coedges {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.wires {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.faces {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.shells {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.solids {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.compounds {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.compsolids {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.products {
            bind(o.to_node_id(), n.to_node_id());
        }
        for (&o, &n) in &self.occurrences {
            bind(o.to_node_id(), n.to_node_id());
        }
        remap
    }
}

/// `BRepGraph_Compact::Perform` default options (`cxx:171-174`).
pub fn perform(graph: &mut BRepGraph) -> CompactResult {
    perform_with(graph, CompactOptions::default())
}

/// `BRepGraph_Compact::Perform(graph, Options)` (`cxx:178-1477`).
pub fn perform_with(graph: &mut BRepGraph, options: CompactOptions) -> CompactResult {
    let mut result = CompactResult::default();
    if graph.is_empty() {
        return result;
    }

    // Count removed nodes per kind (`cxx:186-202`).
    result.nb_removed_vertices = count_removed(graph.storage(), NodeKind::Vertex);
    result.nb_removed_edges = count_removed(graph.storage(), NodeKind::Edge);
    result.nb_removed_wires = count_removed(graph.storage(), NodeKind::Wire);
    result.nb_removed_faces = count_removed(graph.storage(), NodeKind::Face);
    result.nb_removed_shells = count_removed(graph.storage(), NodeKind::Shell);
    result.nb_removed_solids = count_removed(graph.storage(), NodeKind::Solid);
    result.nb_removed_compounds = count_removed(graph.storage(), NodeKind::Compound);
    result.nb_removed_compsolids = count_removed(graph.storage(), NodeKind::CompSolid);

    let total_removed = result.nb_removed_vertices
        + result.nb_removed_edges
        + result.nb_removed_wires
        + result.nb_removed_faces
        + result.nb_removed_shells
        + result.nb_removed_solids
        + result.nb_removed_compounds
        + result.nb_removed_compsolids;

    result.nb_nodes_before = graph.storage().nb_nodes();

    // Short-circuit: nothing to compact (`cxx:211-216`).
    if total_removed == 0 {
        result.nb_nodes_after = result.nb_nodes_before;
        return result;
    }

    let mut maps = CompactMaps::new();
    let has_root_products = !graph.root_product_ids().is_empty();
    let reachable = if has_root_products {
        Some(collect_reachable_nodes_from_root_products(graph))
    } else {
        None
    };
    let reachable_filter = reachable.as_ref();

    bind_active_index_map(graph, NodeKind::Vertex, &mut maps.vertices, reachable_filter);
    bind_active_index_map(graph, NodeKind::Edge, &mut maps.edges, reachable_filter);
    bind_active_index_map(graph, NodeKind::Wire, &mut maps.wires, reachable_filter);
    bind_active_index_map(graph, NodeKind::Face, &mut maps.faces, reachable_filter);
    bind_active_index_map(graph, NodeKind::Shell, &mut maps.shells, reachable_filter);
    bind_active_index_map(graph, NodeKind::Solid, &mut maps.solids, reachable_filter);
    bind_active_index_map(
        graph,
        NodeKind::Compound,
        &mut maps.compounds,
        reachable_filter,
    );
    bind_active_index_map(
        graph,
        NodeKind::CompSolid,
        &mut maps.compsolids,
        reachable_filter,
    );

    if has_root_products {
        let mapped_nodes = (maps.vertices.len()
            + maps.edges.len()
            + maps.wires.len()
            + maps.faces.len()
            + maps.shells.len()
            + maps.solids.len()
            + maps.compounds.len()
            + maps.compsolids.len()) as u32;
        let active_total = count_active(graph.storage(), NodeKind::Vertex)
            + count_active(graph.storage(), NodeKind::Edge)
            + count_active(graph.storage(), NodeKind::Wire)
            + count_active(graph.storage(), NodeKind::Face)
            + count_active(graph.storage(), NodeKind::Shell)
            + count_active(graph.storage(), NodeKind::Solid)
            + count_active(graph.storage(), NodeKind::Compound)
            + count_active(graph.storage(), NodeKind::CompSolid);
        result.nb_unmapped_active_defs = active_total.saturating_sub(mapped_nodes);
    }

    // History enable for Compact (`cxx:333-335`); restored after swap (`:1473-1476`).
    let was_history_enabled = graph.layer_history().is_enabled();
    graph
        .layer_history_mut()
        .set_enabled(options.history_mode);

    let generation = graph.storage().generation();
    let graph_guid = graph.storage().graph_guid();
    let mut new_graph = BRepGraph::new();
    new_graph.storage_mut().set_generation(generation);
    new_graph.storage_mut().set_graph_guid(graph_guid);

    if !super::compact_rebuild::rebuild_topology(graph, &mut new_graph, &mut maps) {
        result.nb_nodes_after = result.nb_nodes_before;
        return result;
    }

    // Validate rebuilt graph before swap (`cxx:911-926`).
    if !new_graph.editor().validate_mutation_boundary(None) {
        result.nb_nodes_after = result.nb_nodes_before;
        return result;
    }
    let validation = super::validate::validate_perform(&new_graph);
    if !validation.is_valid() {
        result.nb_nodes_after = result.nb_nodes_before;
        return result;
    }

    super::compact_finish::rebuild_products(graph, &mut new_graph, &mut maps, reachable_filter);
    result.nb_nodes_after = new_graph.storage().nb_nodes();
    super::compact_finish::recompute_uid_counters(&mut new_graph);
    new_graph.storage_mut().set_generation(generation);
    new_graph.storage_mut().set_graph_guid(graph_guid);
    new_graph.storage_mut().rebuild_uid_reverse_indexes();

    super::compact_finish::swap_and_restore(
        graph,
        new_graph,
        &maps,
        options,
        was_history_enabled,
    );
    let _ = CopyMode::Compact;
    result
}

fn count_removed(storage: &Storage, kind: NodeKind) -> u32 {
    storage.nb(kind).saturating_sub(count_active(storage, kind))
}

fn count_active(storage: &Storage, kind: NodeKind) -> u32 {
    let mut n = 0u32;
    for i in 0..storage.nb(kind) {
        let id = NodeId::new(kind, i);
        if !storage.is_node_removed(id) {
            n += 1;
        }
    }
    n
}

/// `collectReachableNodesFromRootProducts` (`cxx:46-70`) via ChildExplorer stand-in.
fn collect_reachable_nodes_from_root_products(graph: &BRepGraph) -> HashSet<NodeId> {
    let mut reachable = HashSet::new();
    let storage = graph.storage();
    for &root in graph.root_product_ids() {
        if !root.is_valid_in(storage.nb(NodeKind::Product)) {
            continue;
        }
        let root_node = root.to_node_id();
        reachable.insert(root_node);
        let mut stack = vec![root_node];
        while let Some(node) = stack.pop() {
            for child in child_explorer_defs(storage, node) {
                if child.is_valid() && reachable.insert(child) {
                    stack.push(child);
                }
            }
        }
    }
    reachable
}

/// ChildExplorer DefId children stand-in for Product/Occurrence/topology.
fn child_explorer_defs(storage: &Storage, node: NodeId) -> Vec<NodeId> {
    if !node.is_valid_in(storage.nb(node.kind)) || storage.is_node_removed(node) {
        return Vec::new();
    }
    match node.kind {
        NodeKind::Product => {
            let mut out = Vec::new();
            let product = ProductId::new(node.index);
            for &ref_id in &storage.product_relations(product).occurrence_ref_ids {
                if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let occ = storage.occurrence_ref(ref_id).child_occurrence_id;
                if occ.is_valid_in(storage.nb(NodeKind::Occurrence))
                    && !storage.is_node_removed(occ.to_node_id())
                {
                    out.push(occ.to_node_id());
                    let child = storage.occurrence(occ).child_node_id;
                    if child.is_valid() {
                        out.push(child);
                    }
                }
            }
            out
        }
        NodeKind::Occurrence => {
            let child = storage.occurrence(OccurrenceId::new(node.index)).child_node_id;
            if child.is_valid() {
                vec![child]
            } else {
                Vec::new()
            }
        }
        _ => cascade::direct_children(storage, node),
    }
}

/// `bindActiveIndexMap` (`cxx:147-165`).
fn bind_active_index_map<T>(
    graph: &BRepGraph,
    kind: NodeKind,
    map: &mut HashMap<T, T>,
    reachable: Option<&HashSet<NodeId>>,
) where
    T: Copy + Eq + std::hash::Hash + FromNodeIndex,
{
    let storage = graph.storage();
    let mut next = 0u32;
    for i in 0..storage.nb(kind) {
        let node = NodeId::new(kind, i);
        if storage.is_node_removed(node) {
            continue;
        }
        if let Some(filter) = reachable {
            if !filter.contains(&node) {
                continue;
            }
        }
        let old = T::from_index(i);
        let new = T::from_index(next);
        map.insert(old, new);
        next += 1;
    }
}

trait FromNodeIndex {
    fn from_index(index: u32) -> Self;
}

macro_rules! impl_from_node_index {
    ($($t:ty),+) => {$(
        impl FromNodeIndex for $t {
            fn from_index(index: u32) -> Self {
                Self::new(index)
            }
        }
    )+};
}

impl_from_node_index!(
    VertexId, EdgeId, WireId, FaceId, ShellId, SolidId, CompoundId, CompSolidId
);
