//! `BRepGraph_LayerDeferred` — postponed representation records + LayerLock.
//!
//! Source: `BRepGraph_LayerDeferred.hxx` / `.cxx`. Format-specific loaders
//! (ODE / STEP) register deferred ownership here rather than on topology defs.
//! `EditorView::IsDeferredMode` is Storage.DeferredMode (invalidation batching),
//! not this layer; both are wired from the graph facade.

use std::collections::HashMap;

use super::copy_remap::CopyRemap;
use super::graph::BRepGraph;
use super::item_id::ItemId;
use super::layer::Layer;
use super::layer_lock::OwnerId;
use super::node_id::NodeId;
use super::ref_id::RefId;

/// Layer GUID bytes for `BRepGraph_LayerDeferred::GetID`
/// (`cxx:122-125`: `9b6555f8-4353-414c-a067-c96a5e47fef7`).
pub const LAYER_DEFERRED_ID: OwnerId = [
    0x9b, 0x65, 0x55, 0xf8, 0x43, 0x53, 0x41, 0x4c, 0xa0, 0x67, 0xc9, 0x6a, 0x5e, 0x47, 0xfe, 0xf7,
];

/// `RepresentationKind` (`hxx:41-49`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum DeferredRepresentationKind {
    #[default]
    Unknown,
    Geometry,
    Mesh,
    Topology,
    Assembly,
    Parametric,
}

/// `Representation` (`hxx:52-60`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DeferredRepresentation {
    pub kind: DeferredRepresentationKind,
    pub role: u32,
    pub name: String,
    pub source_index: u32,
}

impl DeferredRepresentation {
    pub const INVALID_SOURCE_INDEX: u32 = u32::MAX;

    pub fn new(
        kind: DeferredRepresentationKind,
        name: impl Into<String>,
        source_index: u32,
    ) -> Self {
        Self {
            kind,
            role: 0,
            name: name.into(),
            source_index,
        }
    }
}

impl Default for DeferredRepresentation {
    fn default() -> Self {
        Self {
            kind: DeferredRepresentationKind::Unknown,
            role: 0,
            name: String::new(),
            source_index: Self::INVALID_SOURCE_INDEX,
        }
    }
}

/// Max representations per item (`hxx:70`).
pub const MAX_DEFERRED_REPRESENTATIONS_PER_ITEM: usize = 8;

/// `Entry` (`hxx:63-135`).
#[derive(Debug, Clone, Default)]
pub struct DeferredEntry {
    pub provider: String,
    pub source_key: String,
    pub representations: Vec<DeferredRepresentation>,
}

impl DeferredEntry {
    pub fn contains_kind(&self, kind: DeferredRepresentationKind) -> bool {
        self.representations.iter().any(|r| r.kind == kind)
    }
}

/// `BRepGraph_LayerDeferred` (`hxx:34`).
#[derive(Clone, Debug, Default)]
pub struct LayerDeferred {
    entries: HashMap<ItemId, DeferredEntry>,
    bulk_registration_depth: u32,
    has_bulk_changes: bool,
}

impl LayerDeferred {
    pub fn new() -> Self {
        Self::default()
    }

    /// `FindDeferred` (`cxx:137-141`).
    pub fn find_deferred(&self, item: ItemId) -> Option<&DeferredEntry> {
        self.entries.get(&item)
    }

    pub fn find_deferred_node(&self, node: NodeId) -> Option<&DeferredEntry> {
        self.find_deferred(ItemId::from_node(node))
    }

    pub fn find_deferred_ref(&self, ref_id: RefId) -> Option<&DeferredEntry> {
        self.find_deferred(ItemId::from_ref(ref_id))
    }

    /// `HasDeferred` (`cxx:145-148`).
    pub fn has_deferred(&self, item: ItemId) -> bool {
        self.entries.contains_key(&item)
    }

    pub fn has_deferred_items(&self) -> bool {
        !self.entries.is_empty()
    }

    /// `FindFirstDeferred` (`cxx:152-169`).
    pub fn find_first_deferred(
        &self,
        kind: DeferredRepresentationKind,
    ) -> Option<(ItemId, &DeferredEntry)> {
        self.entries
            .iter()
            .find(|(_, e)| e.contains_kind(kind))
            .map(|(id, e)| (*id, e))
    }

    /// `RegisterDeferred` single representation (`cxx:174-186`).
    pub fn register_deferred(
        &mut self,
        graph: &mut BRepGraph,
        item: ItemId,
        provider: impl Into<String>,
        source_key: impl Into<String>,
        representation: DeferredRepresentation,
    ) {
        self.register_deferred_representations(
            graph,
            item,
            provider,
            source_key,
            &[representation],
        );
    }

    /// `RegisterDeferredRepresentations` (`cxx:190-261`).
    pub fn register_deferred_representations(
        &mut self,
        graph: &mut BRepGraph,
        item: ItemId,
        provider: impl Into<String>,
        source_key: impl Into<String>,
        representations: &[DeferredRepresentation],
    ) {
        if !item.is_valid() || representations.is_empty() {
            return;
        }
        let provider = provider.into();
        let source_key = source_key.into();
        let mut is_changed = false;
        let entry = self.entries.entry(item).or_default();
        if entry.provider != provider {
            entry.provider = provider;
            is_changed = true;
        }
        if entry.source_key != source_key {
            entry.source_key = source_key;
            is_changed = true;
        }
        for src in representations {
            let known = entry.representations.iter().any(|stored| {
                stored.kind == src.kind
                    && stored.role == src.role
                    && stored.name == src.name
                    && stored.source_index == src.source_index
            });
            if known {
                continue;
            }
            if entry.representations.len() >= MAX_DEFERRED_REPRESENTATIONS_PER_ITEM {
                // OCCT Append asserts on overflow; skip extras rather than panic.
                break;
            }
            entry.representations.push(src.clone());
            is_changed = true;
        }
        if is_changed {
            self.lock_item(graph, item);
        }
    }

    /// `RegisterDeferredRepresentationsDirect` (`cxx:265-300`).
    pub fn register_deferred_representations_direct(
        &mut self,
        graph: &mut BRepGraph,
        item: ItemId,
        provider: impl Into<String>,
        source_key: impl Into<String>,
        representations: &[DeferredRepresentation],
    ) {
        if !item.is_valid() || representations.is_empty() {
            return;
        }
        if self.entries.contains_key(&item) {
            // OCCT asserts; treat as no-op when already bound.
            return;
        }
        let mut entry = DeferredEntry {
            provider: provider.into(),
            source_key: source_key.into(),
            representations: Vec::new(),
        };
        for r in representations
            .iter()
            .take(MAX_DEFERRED_REPRESENTATIONS_PER_ITEM)
        {
            entry.representations.push(r.clone());
        }
        self.entries.insert(item, entry);
        self.lock_item(graph, item);
    }

    /// `UnregisterDeferred` (`cxx:304-316`).
    pub fn unregister_deferred(&mut self, graph: &mut BRepGraph, item: ItemId) {
        if !item.is_valid() {
            return;
        }
        if self.entries.remove(&item).is_some() {
            self.unlock_item(graph, item);
        }
    }

    /// `BeginBulkRegistration` (`cxx:333-340`).
    pub fn begin_bulk_registration(&mut self) {
        if self.bulk_registration_depth == 0 {
            self.has_bulk_changes = false;
        }
        self.bulk_registration_depth = self.bulk_registration_depth.saturating_add(1);
    }

    /// `EndBulkRegistration` (`cxx:344-371`) — TouchOwners omitted (no registry).
    pub fn end_bulk_registration(&mut self) {
        if self.bulk_registration_depth == 0 {
            return;
        }
        self.bulk_registration_depth -= 1;
        if self.bulk_registration_depth != 0 {
            return;
        }
        self.has_bulk_changes = false;
    }

    /// `OnNodeRemoved` (`cxx:383-386`).
    pub fn on_node_removed(&mut self, graph: &mut BRepGraph, node: NodeId) {
        self.remove_item(graph, ItemId::from_node(node));
    }

    /// `OnRefRemoved` (`cxx:457-460`).
    pub fn on_ref_removed(&mut self, graph: &mut BRepGraph, ref_id: RefId) {
        self.remove_item(graph, ItemId::from_ref(ref_id));
    }

    /// `OnNodeReplaced` (`cxx:390-415`).
    pub fn on_node_replaced(&mut self, old_node: NodeId, new_node: NodeId) {
        let old_item = ItemId::from_node(old_node);
        let new_item = ItemId::from_node(new_node);
        let Some(old_entry) = self.entries.remove(&old_item) else {
            return;
        };
        match self.entries.get_mut(&new_item) {
            Some(target) => {
                for r in old_entry.representations {
                    if target.representations.len() < MAX_DEFERRED_REPRESENTATIONS_PER_ITEM {
                        target.representations.push(r);
                    }
                }
            }
            None => {
                self.entries.insert(new_item, old_entry);
            }
        }
    }

    /// `CopyTo` (`cxx:419-453`).
    pub fn copy_to(&self, copy: &mut CopyRemap<'_>, target: &mut LayerDeferred) {
        if self.entries.is_empty() {
            return;
        }
        target.begin_bulk_registration();
        let mut pending: Vec<(ItemId, DeferredEntry)> = Vec::new();
        for (&src_item, entry) in &self.entries {
            let dst_item = copy.target_item(src_item);
            if dst_item.is_valid() {
                pending.push((dst_item, entry.clone()));
            }
        }
        let graph = copy.target_graph();
        for (dst_item, entry) in pending {
            target.register_deferred_representations_direct(
                graph,
                dst_item,
                entry.provider,
                entry.source_key,
                &entry.representations,
            );
        }
        target.end_bulk_registration();
    }

    /// `Clear` (`cxx:471-479`).
    pub fn clear(&mut self, graph: &mut BRepGraph) {
        let items: Vec<ItemId> = self.entries.keys().copied().collect();
        for item in items {
            self.unlock_item(graph, item);
        }
        self.entries.clear();
        self.bulk_registration_depth = 0;
        self.has_bulk_changes = false;
    }

    fn remove_item(&mut self, graph: &mut BRepGraph, item: ItemId) {
        if self.entries.remove(&item).is_some() {
            self.unlock_item(graph, item);
        }
    }

    /// `lockItem` (`cxx:495-505`) via LayerLock::SetOwner with deferred GUID.
    fn lock_item(&mut self, graph: &mut BRepGraph, item: ItemId) {
        let is_bulk = self.bulk_registration_depth != 0;
        let mut lock = std::mem::take(graph.layer_lock_mut());
        let changed = lock.set_owner(graph, item, LAYER_DEFERRED_ID);
        *graph.layer_lock_mut() = lock;
        if is_bulk && changed {
            self.has_bulk_changes = true;
        }
    }

    fn unlock_item(&mut self, graph: &mut BRepGraph, item: ItemId) {
        let mut lock = std::mem::take(graph.layer_lock_mut());
        lock.unset_owner_if(graph, item, LAYER_DEFERRED_ID);
        *graph.layer_lock_mut() = lock;
    }
}

impl Layer for LayerDeferred {
    fn id(&self) -> OwnerId {
        LAYER_DEFERRED_ID
    }

    fn name(&self) -> &str {
        "Deferred"
    }

    fn clear(&mut self) {
        self.entries.clear();
        self.bulk_registration_depth = 0;
        self.has_bulk_changes = false;
    }

    fn invalidate_all(&mut self) {}

    fn copy_to(&self, copy: &mut CopyRemap<'_>) {
        // `LayerDeferred.cxx:419-453` — Ensure on target then typed remap.
        if self.entries.is_empty() {
            return;
        }
        let mut target = LayerDeferred::new();
        LayerDeferred::copy_to(self, copy, &mut target);
        *copy.target_graph().layer_deferred_mut() = target;
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn clone_box(&self) -> Box<dyn Layer> {
        Box::new(self.clone())
    }
}

