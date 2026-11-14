//! `BRepGraph` facade — Clear / Shapes().Add / Topo Nb accessors.
//!
//! Source: `BRepGraph.hxx` and `BRepGraph_ShapesView` / `BRepGraph_TopoView`.

use crate::shape::TopoShape;

use super::cache::{CACHE_DERIVED_STATE_ID, CACHE_MESH_ID};
use super::cache_derived::CacheDerivedState;
use super::cache_mesh::CacheMesh;
use super::cache_registry::CacheRegistry;
use super::derived_state;
use super::layer::{LAYER_HISTORY_GUID, LAYER_LOCK_ID, LAYER_TOPO_SUPPLEMENT_ID};
use super::layer_deferred::{LayerDeferred, LAYER_DEFERRED_ID};
use super::layer_history::LayerHistory;
use super::layer_lock::LayerLock;
use super::layer_registry::LayerRegistry;
use super::layer_topo_supplement::LayerTopoSupplement;
use super::mesh_view::{MeshView, MeshViewMut};
use super::node_id::{NodeId, NodeKind};
use super::populate;
use super::reconstruct;
use super::refs_view::RefsView;
use super::storage::Storage;
use super::topo_view::TopoView;
use super::{EdgeId, FaceId, OccurrenceId, ProductId};

/// Stand-in for OCCT `generateRandomGUID()` used by `BRepGraph::Clear` (`cxx:195`).
fn generate_random_guid() -> [u8; 16] {
    use std::time::{SystemTime, UNIX_EPOCH};
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map(|d| d.as_nanos() as u64)
        .unwrap_or(0);
    let mut guid = [0u8; 16];
    guid[0..8].copy_from_slice(&nanos.to_le_bytes());
    guid[8..16].copy_from_slice(&(nanos.wrapping_mul(0x9E37_79B9_7F4A_7C15)).to_le_bytes());
    guid
}

/// `BRepGraphInc_Populate::BuildStatus` / `ShapesView::AddStatus`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BuildStatus {
    Success,
    SuccessWithWarnings,
    Failed,
}

/// Alias used by the public Add result (`ShapesView::AddStatus`).
pub type AddStatus = BuildStatus;

/// `ShapesView::Result` (`ShapesView.hxx:68-85`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AddResult {
    pub status: AddStatus,
    pub topology_root: NodeId,
    pub product: ProductId,
    pub occurrence: OccurrenceId,
    /// Set by parent `Add` overloads (`hxx:73`).
    pub inserted_ref: super::ref_id::RefId,
    /// Populated when [`ShapesAddOptions::track_added_nodes`] (`hxx:84`).
    pub added_nodes: std::collections::HashMap<crate::topo_tools::ShapeMapKey, NodeId>,
}

impl AddResult {
    pub fn failed() -> Self {
        Self {
            status: AddStatus::Failed,
            topology_root: NodeId::default(),
            product: ProductId::invalid(),
            occurrence: OccurrenceId::invalid(),
            inserted_ref: super::ref_id::RefId::default(),
            added_nodes: std::collections::HashMap::new(),
        }
    }

    pub fn is_ok(&self) -> bool {
        matches!(
            self.status,
            AddStatus::Success | AddStatus::SuccessWithWarnings
        )
    }
}

/// `ShapesView::Options` subset (`BRepGraph_ShapesView.hxx:46-57`).
#[derive(Debug, Clone, Copy)]
pub struct ShapesAddOptions {
    /// OCCT default `true` (`hxx:49`).
    pub create_auto_product: bool,
    pub flatten: bool,
    pub parallel: bool,
    /// `TrackAddedNodes` (`hxx:56`) — default false.
    pub track_added_nodes: bool,
}

impl Default for ShapesAddOptions {
    fn default() -> Self {
        Self {
            create_auto_product: true,
            flatten: false,
            parallel: false,
            track_added_nodes: false,
        }
    }
}

impl ShapesAddOptions {
    pub fn flatten() -> Self {
        Self {
            create_auto_product: false,
            flatten: true,
            parallel: false,
            track_added_nodes: false,
        }
    }

    pub fn without_auto_product() -> Self {
        Self {
            create_auto_product: false,
            flatten: false,
            parallel: false,
            track_added_nodes: false,
        }
    }
}

/// `BRepGraph` (`BRepGraph.hxx`).
#[derive(Clone)]
pub struct BRepGraph {
    pub(crate) storage: Storage,
    /// Root node from the last successful FullHierarchy Populate.
    root: NodeId,
    /// Roots appended by Flattened Adds (`AppendedRoots`).
    flat_roots: Vec<NodeId>,
    /// `LayerRegistry` (`BRepGraph.hxx` / `Data`).
    pub(crate) layer_registry: LayerRegistry,
    /// `CacheRegistry` (`BRepGraph.hxx` / `Data`).
    pub(crate) cache_registry: CacheRegistry,
}

impl Default for BRepGraph {
    fn default() -> Self {
        let mut g = Self {
            storage: Storage::default(),
            root: NodeId::default(),
            flat_roots: Vec::new(),
            layer_registry: LayerRegistry::new(),
            cache_registry: CacheRegistry::new(),
        };
        g.ensure_builtin_services();
        g
    }
}

impl BRepGraph {
    /// `BRepGraph()` empty graph.
    pub fn new() -> Self {
        Self::default()
    }

    /// Ensure built-in layers/caches present (`BRepGraph.cxx` ctor + on-demand).
    fn ensure_builtin_services(&mut self) {
        self.layer_registry.ensure(LAYER_LOCK_ID, LayerLock::new);
        self.layer_registry
            .ensure(LAYER_DEFERRED_ID, LayerDeferred::new);
        self.layer_registry
            .ensure(LAYER_TOPO_SUPPLEMENT_ID, LayerTopoSupplement::new);
        self.layer_registry
            .ensure(LAYER_HISTORY_GUID, LayerHistory::new);
        self.cache_registry.ensure(CACHE_MESH_ID, CacheMesh::new);
        self.cache_registry
            .ensure(CACHE_DERIVED_STATE_ID, CacheDerivedState::new);
    }

    /// `LayerRegistry()` (`BRepGraph.cxx:990-999`).
    pub fn layer_registry(&self) -> &LayerRegistry {
        &self.layer_registry
    }

    pub fn layer_registry_mut(&mut self) -> &mut LayerRegistry {
        &mut self.layer_registry
    }

    /// `CacheRegistry()` (`BRepGraph.cxx:1004-1013`).
    pub fn cache_registry(&self) -> &CacheRegistry {
        &self.cache_registry
    }

    pub fn cache_registry_mut(&mut self) -> &mut CacheRegistry {
        &mut self.cache_registry
    }

    /// `Clear()` (`BRepGraph.cxx:188-198`).
    pub fn clear(&mut self) {
        self.storage.clear();
        self.root = NodeId::default();
        self.flat_roots.clear();
        self.cache_registry.clear_all();
        self.storage.increment_generation();
        self.storage.set_graph_guid(generate_random_guid());
        self.layer_registry.clear_all();
    }
}

impl BRepGraph {
    /// `invalidateSubgraphImpl` (`BRepGraph.cxx:504-655`).
    pub(crate) fn invalidate_subgraph_impl(&mut self, node: NodeId) {
        self.storage.invalidate_subgraph_impl(node);
    }

    /// Mutable supplement editor (`BRepGraph_SupplementEditor`).
    pub fn supplement_editor(&mut self) -> super::supplement_editor::SupplementEditor<'_> {
        super::supplement_editor::SupplementEditor::new(self)
    }

    /// Supplement attachments of `owner` (`BRepGraph_SupplementIterator`).
    pub fn supplement_iterator(
        &self,
        owner: NodeId,
    ) -> super::supplement_iterator::SupplementIterator<'_> {
        super::supplement_iterator::SupplementIterator::new(self, owner)
    }

    /// `LayerRegistry().Find/Ensure<LayerTopoSupplement>()`.
    pub fn layer_topo_supplement(&self) -> &LayerTopoSupplement {
        self.layer_registry
            .find(LAYER_TOPO_SUPPLEMENT_ID)
            .expect("LayerTopoSupplement ensured")
    }

    pub(crate) fn layer_topo_supplement_mut(&mut self) -> &mut LayerTopoSupplement {
        self.layer_registry
            .ensure(LAYER_TOPO_SUPPLEMENT_ID, LayerTopoSupplement::new)
    }

    /// `LayerRegistry().Find/Ensure<BRepGraph_LayerLock>()`.
    pub fn layer_lock(&self) -> &LayerLock {
        self.layer_registry
            .find(LAYER_LOCK_ID)
            .expect("LayerLock ensured")
    }

    pub fn layer_lock_mut(&mut self) -> &mut LayerLock {
        self.layer_registry.ensure(LAYER_LOCK_ID, LayerLock::new)
    }

    /// `CacheRegistry().Find/Ensure<BRepGraph_CacheMesh>()`.
    pub fn cache_mesh(&self) -> &CacheMesh {
        self.cache_registry
            .find(CACHE_MESH_ID)
            .expect("CacheMesh ensured")
    }

    pub fn cache_mesh_mut(&mut self) -> &mut CacheMesh {
        self.cache_registry.ensure(CACHE_MESH_ID, CacheMesh::new)
    }

    /// Disjoint borrow of cache mesh + storage (mesh editor helpers).
    pub(crate) fn cache_mesh_and_storage_mut(&mut self) -> (&mut CacheMesh, &Storage) {
        let Self {
            storage,
            cache_registry,
            ..
        } = self;
        (
            cache_registry.ensure(CACHE_MESH_ID, CacheMesh::new),
            storage,
        )
    }

    /// `CacheRegistry().Find/Ensure<BRepGraph_CacheDerivedState>()`.
    pub fn cache_derived_state(&self) -> &CacheDerivedState {
        self.cache_registry
            .find(CACHE_DERIVED_STATE_ID)
            .expect("CacheDerivedState ensured")
    }

    pub fn cache_derived_state_mut(&mut self) -> &mut CacheDerivedState {
        self.cache_registry
            .ensure(CACHE_DERIVED_STATE_ID, CacheDerivedState::new)
    }

    /// `LayerRegistry().Find/Ensure<BRepGraph_LayerDeferred>()`.
    pub fn layer_deferred(&self) -> &LayerDeferred {
        self.layer_registry
            .find(LAYER_DEFERRED_ID)
            .expect("LayerDeferred ensured")
    }

    pub fn layer_deferred_mut(&mut self) -> &mut LayerDeferred {
        self.layer_registry
            .ensure(LAYER_DEFERRED_ID, LayerDeferred::new)
    }

    /// `LayerRegistry().Find/Ensure<BRepGraph_LayerHistory>()`.
    pub fn layer_history(&self) -> &LayerHistory {
        self.layer_registry
            .find(LAYER_HISTORY_GUID)
            .expect("LayerHistory ensured")
    }

    pub fn layer_history_mut(&mut self) -> &mut LayerHistory {
        self.layer_registry
            .ensure(LAYER_HISTORY_GUID, LayerHistory::new)
    }

    /// `LayerRegistry::CopyLayersTo` Compact (`LayerRegistry.cxx:387-416`).
    ///
    /// Snapshots layer boxes, clears the registry, then calls each old layer's
    /// `CopyTo` with an in-place Compact `CopyRemap` (OCCT const_cast pattern).
    pub fn copy_layers_to_compact(
        &mut self,
        item_remap: &std::collections::HashMap<super::item_id::ItemId, super::item_id::ItemId>,
    ) {
        let old_layers = self.layer_registry.take_detached_layers();
        let mut remap = super::copy_remap::CopyRemap::compact_in_place(self, item_remap);
        for layer in &old_layers {
            layer.copy_to(&mut remap);
        }
    }

    /// `Editor()` const view (`BRepGraph.hxx` EditorView).
    pub fn editor(&self) -> super::editor::EditorView<'_> {
        super::editor::EditorView::new(self)
    }

    /// `Editor().Gen()` mutable ops (`RemoveSubgraph` / `RemoveNode`).
    pub fn editor_gen(&mut self) -> super::editor::EditorGen<'_> {
        super::editor::EditorGen::new(self)
    }

    /// `Topo()` const view (`BRepGraph.hxx:175`).
    pub fn topo(&self) -> TopoView<'_> {
        TopoView::new(self)
    }

    /// `Refs()` const view (`BRepGraph.hxx:178`).
    pub fn refs(&self) -> RefsView<'_> {
        RefsView::new(self)
    }

    /// `Mesh()` const view (`BRepGraph.hxx:194`).
    pub fn mesh(&self) -> MeshView<'_> {
        MeshView::new(self)
    }

    /// Mutable mesh Editor (`Mesh()` non-const / `MeshView::EditorView`).
    pub fn mesh_mut(&mut self) -> MeshViewMut<'_> {
        MeshViewMut::new(self)
    }

    /// `CacheMesh::Ensure(graph, slot)` (`CacheMesh.cxx:438-461`).
    pub fn mesh_ensure(&mut self, slot: super::cache_mesh::SlotId) -> bool {
        let Some(driver) = self.cache_mesh().driver_of(slot) else {
            return false;
        };
        let recipe = driver.recipe_hash();
        self.cache_mesh_mut().prepare_ensure(slot, recipe);
        let dirty = self.cache_mesh().collect_dirty(&self.storage, slot);
        if dirty.is_empty() {
            return true;
        }
        let Self {
            storage,
            cache_registry,
            ..
        } = self;
        let cache_mesh = cache_registry
            .find_mut::<CacheMesh>(CACHE_MESH_ID)
            .expect("CacheMesh ensured");
        driver.fill(storage, cache_mesh, slot, &dirty)
    }

    /// `CacheMesh::Ensure(graph, root, slot)` (`CacheMesh.cxx:465-489`).
    pub fn mesh_ensure_under(
        &mut self,
        root: NodeId,
        slot: super::cache_mesh::SlotId,
    ) -> bool {
        let Some(driver) = self.cache_mesh().driver_of(slot) else {
            return false;
        };
        let recipe = driver.recipe_hash();
        self.cache_mesh_mut().prepare_ensure(slot, recipe);
        let dirty = self
            .cache_mesh()
            .collect_dirty_under(&self.storage, root, slot);
        if dirty.is_empty() {
            return true;
        }
        let Self {
            storage,
            cache_registry,
            ..
        } = self;
        let cache_mesh = cache_registry
            .find_mut::<CacheMesh>(CACHE_MESH_ID)
            .expect("CacheMesh ensured");
        driver.fill(storage, cache_mesh, slot, &dirty)
    }

    pub(crate) fn set_root(&mut self, root: NodeId) {
        self.root = root;
    }

    pub(crate) fn append_flat_roots(&mut self, roots: Vec<NodeId>) {
        for r in roots {
            if r.is_valid() && !self.flat_roots.iter().any(|n| *n == r) {
                self.flat_roots.push(r);
            }
        }
    }

    /// Root entity produced by the last FullHierarchy `Shapes().Add`.
    pub fn root(&self) -> NodeId {
        self.root
    }

    /// Flattened append roots from the last Flatten Add(s).
    pub fn flat_roots(&self) -> &[NodeId] {
        &self.flat_roots
    }

    /// Backend storage (Populate / Reconstruct).
    pub fn storage(&self) -> &Storage {
        &self.storage
    }

    pub fn storage_mut(&mut self) -> &mut Storage {
        &mut self.storage
    }

    /// `BRepGraph::markModified` (`BRepGraph.cxx:659-700`).
    ///
    /// Storage bumps OwnGen/SubtreeGen (and propagates or queues); when not in
    /// deferred mode this also runs `LayerRegistry::DispatchNodeModified`
    /// (`cxx:693-696`). Deferred flush dispatches in `end_deferred_invalidation`.
    pub(crate) fn mark_node_modified(&mut self, node: super::node_id::NodeId) {
        Self::mark_node_modified_parts(&mut self.storage, &mut self.layer_registry, node);
    }

    /// Split-borrow form of [`Self::mark_node_modified`] for editor call sites
    /// that already hold `&mut Storage` via `BRepGraph` destructure.
    pub(crate) fn mark_node_modified_parts(
        storage: &mut Storage,
        layer_registry: &mut LayerRegistry,
        node: super::node_id::NodeId,
    ) {
        let deferred = storage.deferred_mode();
        storage.mark_node_modified(node);
        if !deferred {
            layer_registry.dispatch_node_modified(node);
        }
    }

    /// `BRepGraph::markRefModified` (`BRepGraph.cxx:704-834`).
    ///
    /// Storage queues the ref (deferred) and marks parent nodes; when not
    /// deferred this dispatches `DispatchRefModified` (`cxx:718-721`) and
    /// `DispatchNodeModified` for each parent node Storage marked.
    pub(crate) fn mark_ref_modified(&mut self, ref_id: super::ref_id::RefId) {
        Self::mark_ref_modified_parts(&mut self.storage, &mut self.layer_registry, ref_id);
    }

    /// Split-borrow form of [`Self::mark_ref_modified`].
    pub(crate) fn mark_ref_modified_parts(
        storage: &mut Storage,
        layer_registry: &mut LayerRegistry,
        ref_id: super::ref_id::RefId,
    ) {
        let deferred = storage.deferred_mode();
        let dispatch_ref = ref_id.is_valid() && !storage.is_ref_removed(ref_id);
        let parent_nodes = storage.mark_ref_modified(ref_id);
        if !deferred {
            if dispatch_ref {
                layer_registry.dispatch_ref_modified(ref_id);
            }
            for node in parent_nodes {
                layer_registry.dispatch_node_modified(node);
            }
        }
    }

    pub(crate) fn storage_and_supplement_mut(
        &mut self,
    ) -> (&mut Storage, &mut LayerTopoSupplement) {
        let Self {
            storage,
            layer_registry,
            ..
        } = self;
        let supplement = layer_registry.ensure(LAYER_TOPO_SUPPLEMENT_ID, LayerTopoSupplement::new);
        (storage, supplement)
    }

    /// `IsEmpty()`.
    pub fn is_empty(&self) -> bool {
        self.storage.is_empty()
    }

    /// `Shapes().Add(shape)` → `BRepGraphInc_Populate::Perform` (`cxx:1835-1854`).
    pub fn shapes_add(&mut self, shape: &TopoShape) -> AddResult {
        self.shapes_add_with(shape, ShapesAddOptions::default())
    }

    /// `Shapes().Add(shape, Options)` — Flatten selects `AppendFlattened`
    /// (`BRepGraph_ShapesView.cxx:406-409`); CreateAutoProduct wraps the root
    /// (`ShapesView.cxx:925-940`).
    pub fn shapes_add_with(&mut self, shape: &TopoShape, options: ShapesAddOptions) -> AddResult {
        use super::shapes_view::{
            bind_source_shape_aliases, collect_added_nodes_pub, detect_topology_root,
            shape_without_own_location, should_store_root_location_in_ref, snapshot_count_for_kind,
        };

        let mut result = AddResult::failed();
        if shape.shape_type() == crate::abs::ShapeType::Shape {
            return result;
        }

        let old = SnapshotCounts::capture(&self.storage);
        let old_kind_count = snapshot_count_for_kind(&self.storage, shape.shape_type());
        let store_loc = should_store_root_location_in_ref(&options, None);
        let populate_shape = if store_loc {
            shape_without_own_location(shape)
        } else {
            shape.clone()
        };

        let flat_before = self.flat_roots.len();
        let mut status = if options.flatten {
            populate::populate_append_flattened(self, &populate_shape, options.parallel)
        } else if self.is_empty() {
            // Empty graph: Perform == Append (`cxx:1835` Clear then build).
            populate::populate_perform(self, &populate_shape, options.parallel)
        } else {
            populate::populate_append(self, &populate_shape, options.parallel)
        };

        // `cxx:908-918`: Flatten uses first new flat root; else detect / FindNode.
        let mut topology_root = if options.flatten {
            self.flat_roots
                .get(flat_before)
                .copied()
                .or_else(|| self.flat_roots.first().copied())
                .unwrap_or_default()
        } else {
            detect_topology_root(self, shape.shape_type(), old_kind_count)
        };
        if !topology_root.is_valid() {
            topology_root = self.shapes_find_node(&populate_shape);
        }
        if !topology_root.is_valid() && !options.flatten {
            topology_root = self.root;
        }

        if store_loc && topology_root.is_valid() {
            bind_source_shape_aliases(self, shape, &populate_shape);
        }

        let mut product = ProductId::invalid();
        let mut occurrence = OccurrenceId::invalid();
        if options.create_auto_product && topology_root.is_valid() {
            let placement = shape.location().clone();
            product = self
                .storage
                .add_product_for_shape_root(topology_root, placement);
            if product.is_valid() {
                self.storage.append_document_root(product);
                // `cxx:931-938`: first occurrence under the new product.
                let refs = &self.storage.product_relations(product).occurrence_ref_ids;
                if let Some(&occ_ref) = refs.first() {
                    if occ_ref.is_valid_in(self.storage.nb_occurrence_refs()) {
                        occurrence = self.storage.occurrence_ref(occ_ref).child_occurrence_id;
                    }
                }
            }
        }

        // `cxx:943-947`.
        if !topology_root.is_valid()
            && !(options.create_auto_product && product.is_valid())
        {
            status = AddStatus::Failed;
        }

        // `appendImpl` clears reconstructed Shape() cache (`ShapesView.cxx:443`).
        self.storage.clear_current_shapes();

        // `populateUIDsIncremental` (`ShapesView.cxx:257-378`, called `:445`).
        populate_uids_incremental(self, &old);

        result.status = status;
        result.topology_root = topology_root;
        result.product = product;
        result.occurrence = occurrence;
        if options.track_added_nodes && topology_root.is_valid() {
            collect_added_nodes_pub(self, shape, &mut result.added_nodes);
        }
        result
    }

    /// `UIDs()` const view.
    pub fn uids(&self) -> super::uids_view::UidsView<'_> {
        super::uids_view::UidsView::new(self)
    }

    /// `BRepGraph_Copy::Perform` into `target` (`copy.rs`).
    pub fn copy_to(
        &self,
        target: &mut BRepGraph,
        geom_policy: super::copy::GeomPolicy,
        mesh_policy: super::copy::MeshPolicy,
        cache_policy: super::copy::CachePolicy,
    ) -> bool {
        super::copy::perform(self, target, geom_policy, mesh_policy, cache_policy)
    }

    /// `RootProductIds()`.
    pub fn root_product_ids(&self) -> &[ProductId] {
        &self.storage.root_product_ids
    }

    /// `Topo().Products().Nb()`.
    pub fn nb_products(&self) -> u32 {
        self.storage.nb(NodeKind::Product)
    }

    /// `Topo().Products().ShapeRoot(product)`.
    pub fn product_shape_root(&self, product_id: ProductId) -> NodeId {
        self.storage.product_shape_root(product_id)
    }

    /// Convenience: Flatten Add without clearing prior content.
    pub fn shapes_add_flatten(&mut self, shape: &TopoShape) -> AddResult {
        self.shapes_add_with(shape, ShapesAddOptions::flatten())
    }

    /// `Topo().Solids().Nb()` etc.
    pub fn nb_solids(&self) -> u32 {
        self.storage.nb(NodeKind::Solid)
    }
    pub fn nb_shells(&self) -> u32 {
        self.storage.nb(NodeKind::Shell)
    }
    pub fn nb_faces(&self) -> u32 {
        self.storage.nb(NodeKind::Face)
    }
    pub fn nb_wires(&self) -> u32 {
        self.storage.nb(NodeKind::Wire)
    }
    pub fn nb_edges(&self) -> u32 {
        self.storage.nb(NodeKind::Edge)
    }
    pub fn nb_vertices(&self) -> u32 {
        self.storage.nb(NodeKind::Vertex)
    }
    pub fn nb_coedges(&self) -> u32 {
        self.storage.nb(NodeKind::CoEdge)
    }

    /// `Shapes().HasOriginal` (`ShapesView.cxx:1239`).
    pub fn shapes_has_original(&self, node: NodeId) -> bool {
        self.storage.has_original(node)
    }

    /// `Shapes().Original` / `FindOriginal` (`ShapesView.cxx:1258`).
    pub fn shapes_original(&self, node: NodeId) -> Option<&TopoShape> {
        self.storage.find_original(node)
    }

    /// `Shapes().Reconstruct(node)` — `BRepGraphInc_Reconstruct::Node`.
    pub fn shapes_reconstruct(&self, node: NodeId) -> TopoShape {
        reconstruct::reconstruct_node(self, node)
    }

    /// Reconstruct the Populate root (or first Solid / Face fallback).
    pub fn shapes_reconstruct_root(&self) -> TopoShape {
        reconstruct::reconstruct_root(self)
    }

    /// `BRepGraph_Tool::Edge::Degenerated`.
    pub fn edge_is_degenerated(&self, edge_id: EdgeId) -> bool {
        derived_state::edge_is_degenerated(self, edge_id)
    }

    /// Count edges with `DegenerateOnSurface` status (`Sphere_HasDegenerateEdges`).
    pub fn nb_degenerated_edges(&self) -> u32 {
        let n = self.nb_edges();
        let mut count = 0u32;
        for i in 0..n {
            if self.edge_is_degenerated(EdgeId::new(i)) {
                count += 1;
            }
        }
        count
    }

    /// Face surface from FaceSurfaceRep, if present (`Sphere_SurfaceType`).
    pub fn face_surface(
        &self,
        face_id: FaceId,
    ) -> Option<std::sync::Arc<dyn occt_geom::Surface>> {
        let storage = self.storage();
        if !face_id.is_valid_in(storage.nb(NodeKind::Face)) {
            return None;
        }
        let rep_id = storage.faces[face_id.index as usize].surface_rep_id;
        if !rep_id.is_valid_in(storage.nb_face_surfaces()) {
            return None;
        }
        storage.face_surface_rep(rep_id).surface.clone()
    }

    /// `BRepGraph_Tool::Face::NbWires` (`NaturalBound_*_HasWiresAndEdges`).
    pub fn face_nb_wires(&self, face_id: FaceId) -> u32 {
        let storage = self.storage();
        if !face_id.is_valid_in(storage.nb(NodeKind::Face)) {
            return 0;
        }
        storage.face_relations(face_id).wire_ref_ids.len() as u32
    }

    /// `BRepGraph_Tool::CoEdge::HasPCurve`.
    pub fn coedge_has_pcurve(&self, coedge_index: u32) -> bool {
        self.storage
            .coedge_has_pcurve(super::CoEdgeId::new(coedge_index))
    }

    pub fn nb_coedge_pcurves(&self) -> u32 {
        let n = self.nb_coedges();
        let mut count = 0u32;
        for i in 0..n {
            if self.coedge_has_pcurve(i) {
                count += 1;
            }
        }
        count
    }
}

pub(crate) struct SnapshotCounts {
    vertex: u32,
    edge: u32,
    coedge: u32,
    wire: u32,
    face: u32,
    shell: u32,
    solid: u32,
    compound: u32,
    compsolid: u32,
    product: u32,
    occurrence: u32,
    shell_ref: u32,
    face_ref: u32,
    wire_ref: u32,
    vertex_ref: u32,
    solid_ref: u32,
    child_ref: u32,
    occurrence_ref: u32,
}

impl SnapshotCounts {
    pub(crate) fn capture(storage: &Storage) -> Self {
        Self {
            vertex: storage.nb(NodeKind::Vertex),
            edge: storage.nb(NodeKind::Edge),
            coedge: storage.nb(NodeKind::CoEdge),
            wire: storage.nb(NodeKind::Wire),
            face: storage.nb(NodeKind::Face),
            shell: storage.nb(NodeKind::Shell),
            solid: storage.nb(NodeKind::Solid),
            compound: storage.nb(NodeKind::Compound),
            compsolid: storage.nb(NodeKind::CompSolid),
            product: storage.nb(NodeKind::Product),
            occurrence: storage.nb(NodeKind::Occurrence),
            shell_ref: storage.shell_refs.len() as u32,
            face_ref: storage.face_refs.len() as u32,
            wire_ref: storage.wire_refs.len() as u32,
            vertex_ref: storage.vertex_refs.len() as u32,
            solid_ref: storage.solid_refs.len() as u32,
            child_ref: storage.child_refs.len() as u32,
            occurrence_ref: storage.occurrence_refs.len() as u32,
        }
    }
}

/// `ShapesView::populateUIDsIncremental` (`cxx:257-378`).
pub(crate) fn populate_uids_incremental(graph: &mut BRepGraph, old: &SnapshotCounts) {
    let storage = &mut graph.storage;
    for i in old.vertex..storage.nb(NodeKind::Vertex) {
        let _ = storage.allocate_node_uid(super::VertexId::new(i).to_node_id());
    }
    for i in old.edge..storage.nb(NodeKind::Edge) {
        let _ = storage.allocate_node_uid(super::EdgeId::new(i).to_node_id());
    }
    for i in old.coedge..storage.nb(NodeKind::CoEdge) {
        let _ = storage.allocate_node_uid(super::CoEdgeId::new(i).to_node_id());
    }
    for i in old.wire..storage.nb(NodeKind::Wire) {
        let _ = storage.allocate_node_uid(super::WireId::new(i).to_node_id());
    }
    for i in old.face..storage.nb(NodeKind::Face) {
        let _ = storage.allocate_node_uid(FaceId::new(i).to_node_id());
    }
    for i in old.shell..storage.nb(NodeKind::Shell) {
        let _ = storage.allocate_node_uid(super::ShellId::new(i).to_node_id());
    }
    for i in old.solid..storage.nb(NodeKind::Solid) {
        let _ = storage.allocate_node_uid(super::SolidId::new(i).to_node_id());
    }
    for i in old.compound..storage.nb(NodeKind::Compound) {
        let _ = storage.allocate_node_uid(super::CompoundId::new(i).to_node_id());
    }
    for i in old.compsolid..storage.nb(NodeKind::CompSolid) {
        let _ = storage.allocate_node_uid(super::CompSolidId::new(i).to_node_id());
    }
    for i in old.product..storage.nb(NodeKind::Product) {
        let _ = storage.allocate_node_uid(ProductId::new(i).to_node_id());
    }
    for i in old.occurrence..storage.nb(NodeKind::Occurrence) {
        let _ = storage.allocate_node_uid(super::OccurrenceId::new(i).to_node_id());
    }

    use super::ref_id::RefKind;
    for i in old.shell_ref..storage.shell_refs.len() as u32 {
        let _ = storage.allocate_ref_uid(RefKind::Shell, i);
    }
    for i in old.face_ref..storage.face_refs.len() as u32 {
        let _ = storage.allocate_ref_uid(RefKind::Face, i);
    }
    for i in old.wire_ref..storage.wire_refs.len() as u32 {
        let _ = storage.allocate_ref_uid(RefKind::Wire, i);
    }
    for i in old.vertex_ref..storage.vertex_refs.len() as u32 {
        let _ = storage.allocate_ref_uid(RefKind::Vertex, i);
    }
    for i in old.solid_ref..storage.solid_refs.len() as u32 {
        let _ = storage.allocate_ref_uid(RefKind::Solid, i);
    }
    for i in old.child_ref..storage.child_refs.len() as u32 {
        let _ = storage.allocate_ref_uid(RefKind::Child, i);
    }
    for i in old.occurrence_ref..storage.occurrence_refs.len() as u32 {
        let _ = storage.allocate_ref_uid(RefKind::Occurrence, i);
    }
}
