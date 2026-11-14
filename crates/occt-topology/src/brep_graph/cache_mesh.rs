//! `BRepGraph_CacheMesh` — runtime mesh cache.
//!
//! Source: `BRepGraph_CacheMesh.hxx` / `.cxx`. Multi-slot registry, Driver
//! register/Ensure, DirtySet, and CopyFreshTo are ported. OwnGen/SubtreeGen
//! freshness is wired to `BaseDef` counters when BindFresh is used.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};

use super::cache::{Cache, CACHE_MESH_ID};
use super::copy_remap::CopyRemap;
use super::graph::BRepGraph;
use super::layer_lock::OwnerId;
use super::node_id::{NodeId, NodeKind};
use super::storage::Storage;
use super::{CoEdgeId, EdgeId, FaceId};

// Re-export so `cache_mesh::NodeEntry` public API stays stable.
pub use super::cache::NodeEntry;

/// `BRepGraph_CacheMesh::SlotId` (`hxx:41`).
pub type SlotId = u32;

/// `DefaultDisplaySlot` (`hxx:43`).
pub const DEFAULT_DISPLAY_SLOT: SlotId = 0;

/// `EntryStamp` (`hxx:46-56`).
#[derive(Debug, Clone, Copy, Default)]
pub struct EntryStamp {
    pub recipe_hash: u64,
    pub slot_generation: u32,
}

impl EntryStamp {
    pub fn reset(&mut self) {
        *self = Self::default();
    }
}

/// `FaceMeshEntry` (`hxx:59-78`).
#[derive(Clone, Default)]
pub struct FaceMeshEntry {
    pub node: NodeEntry,
    pub triangulation: Option<Arc<Triangulation>>,
    pub stamp: EntryStamp,
    pub mesh_generation: u32,
}

impl FaceMeshEntry {
    pub fn is_present(&self) -> bool {
        self.triangulation.is_some()
    }

    pub fn clear_representation(&mut self) {
        self.triangulation = None;
    }

    pub fn reset(&mut self) {
        self.node.reset();
        self.triangulation = None;
        self.stamp.reset();
        self.mesh_generation = 0;
    }
}

/// `EdgeMeshEntry` (`hxx:121-134`).
#[derive(Clone, Default)]
pub struct EdgeMeshEntry {
    pub node: NodeEntry,
    pub polygon3d: Option<Arc<Polygon3D>>,
    pub stamp: EntryStamp,
}

impl EdgeMeshEntry {
    pub fn is_present(&self) -> bool {
        self.polygon3d.is_some()
    }

    pub fn reset(&mut self) {
        self.node.reset();
        self.polygon3d = None;
        self.stamp.reset();
    }
}

/// `CoEdgeMeshEntry` (`hxx:85-118`).
#[derive(Clone, Default)]
pub struct CoEdgeMeshEntry {
    pub coedge_stamp: NodeEntry,
    pub face_topology_stamp: NodeEntry,
    pub face_mesh_generation: u32,
    pub bound_face_id: FaceId,
    pub slot_stamp: EntryStamp,
    pub polygon2d: Option<Arc<Polygon2D>>,
    pub polygons_on_tri: Vec<Arc<PolyPolygonOnTriangulation>>,
}

impl CoEdgeMeshEntry {
    pub fn is_present(&self) -> bool {
        self.polygon2d.is_some() || !self.polygons_on_tri.is_empty()
    }

    pub fn reset(&mut self) {
        self.coedge_stamp.reset();
        self.face_topology_stamp.reset();
        self.face_mesh_generation = 0;
        self.bound_face_id = FaceId::invalid();
        self.slot_stamp.reset();
        self.polygon2d = None;
        self.polygons_on_tri.clear();
    }
}

/// `DirtySet` (`hxx:138-149`).
#[derive(Clone, Debug, Default)]
pub struct DirtySet {
    pub faces: Vec<FaceId>,
    pub free_edges: Vec<EdgeId>,
}

impl DirtySet {
    pub fn is_empty(&self) -> bool {
        self.faces.is_empty() && self.free_edges.is_empty()
    }
}

/// `SlotState` (`hxx:152-157`).
#[derive(Clone, Copy, Debug)]
pub struct SlotState {
    pub slot: SlotId,
    pub recipe_hash: u64,
    pub generation: u32,
    pub has_driver: bool,
}

impl Default for SlotState {
    fn default() -> Self {
        Self {
            slot: DEFAULT_DISPLAY_SLOT,
            recipe_hash: 0,
            generation: 1,
            has_driver: false,
        }
    }
}

/// `BRepGraph_CacheMesh::Driver` (`hxx:161-172`).
///
/// `Fill` receives storage + cache so drivers can write mesh entries without
/// needing a full graph borrow cycle.
pub trait MeshDriver: Send + Sync {
    fn recipe_hash(&self) -> u64;
    fn fill(
        &self,
        storage: &Storage,
        cache: &mut CacheMesh,
        slot: SlotId,
        dirty: &DirtySet,
    ) -> bool;
}

struct Slot {
    recipe_hash: u64,
    generation: u32,
    face_meshes: Vec<FaceMeshEntry>,
    edge_meshes: Vec<EdgeMeshEntry>,
    coedge_meshes: Vec<CoEdgeMeshEntry>,
    driver: Option<Arc<dyn MeshDriver>>,
}

impl Default for Slot {
    fn default() -> Self {
        Self {
            recipe_hash: 0,
            generation: 1,
            face_meshes: Vec::new(),
            edge_meshes: Vec::new(),
            coedge_meshes: Vec::new(),
            driver: None,
        }
    }
}

impl Clone for Slot {
    fn clone(&self) -> Self {
        Self {
            recipe_hash: self.recipe_hash,
            generation: self.generation,
            face_meshes: self.face_meshes.clone(),
            edge_meshes: self.edge_meshes.clone(),
            coedge_meshes: self.coedge_meshes.clone(),
            driver: self.driver.clone(),
        }
    }
}

impl Slot {
    fn clear_meshes(&mut self) {
        self.face_meshes.clear();
        self.edge_meshes.clear();
        self.coedge_meshes.clear();
        self.generation = self.generation.wrapping_add(1);
    }
}

/// `BRepGraph_CacheMesh` multi-slot registry (`hxx:38`).
#[derive(Clone)]
pub struct CacheMesh {
    slots: HashMap<SlotId, Slot>,
    active_slot: SlotId,
}

impl Default for CacheMesh {
    fn default() -> Self {
        let mut slots = HashMap::new();
        slots.insert(DEFAULT_DISPLAY_SLOT, Slot::default());
        Self {
            slots,
            active_slot: DEFAULT_DISPLAY_SLOT,
        }
    }
}

impl CacheMesh {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Clear` (`cxx:151`) — wipe slots and drivers.
    pub fn clear(&mut self) {
        *self = Self::default();
    }

    pub fn active_display_slot(&self) -> SlotId {
        self.active_slot
    }

    pub fn set_active_display_slot(&mut self, slot: SlotId) {
        self.active_slot = slot;
    }

    fn change_slot(&mut self, slot: SlotId) -> &mut Slot {
        self.slots.entry(slot).or_default()
    }

    fn find_slot(&self, slot: SlotId) -> Option<&Slot> {
        self.slots.get(&slot)
    }

    fn default_slot(&self) -> &Slot {
        self.slots
            .get(&DEFAULT_DISPLAY_SLOT)
            .expect("default display slot always present")
    }

    fn default_slot_mut(&mut self) -> &mut Slot {
        self.change_slot(DEFAULT_DISPLAY_SLOT)
    }

    fn is_slot_actual_of(slot: &Slot, stamp: EntryStamp) -> bool {
        stamp.recipe_hash == slot.recipe_hash && stamp.slot_generation == slot.generation
    }

    /// `RegisterDriver` (`cxx:294-306`).
    pub fn register_driver(&mut self, slot: SlotId, driver: Option<Arc<dyn MeshDriver>>) {
        let entry = self.change_slot(slot);
        let same = match (&entry.driver, &driver) {
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            (None, None) => true,
            _ => false,
        };
        if same {
            entry.driver = driver;
            return;
        }
        entry.recipe_hash = driver.as_ref().map(|d| d.recipe_hash()).unwrap_or(0);
        entry.driver = driver;
        entry.clear_meshes();
    }

    /// `UnregisterDriver` (`cxx:310-320`).
    pub fn unregister_driver(&mut self, slot: SlotId) {
        let Some(entry) = self.slots.get_mut(&slot) else {
            return;
        };
        entry.driver = None;
        entry.recipe_hash = 0;
        entry.clear_meshes();
    }

    /// `DriverOf` (`cxx:324-330`).
    pub fn driver_of(&self, slot: SlotId) -> Option<Arc<dyn MeshDriver>> {
        self.find_slot(slot).and_then(|s| s.driver.clone())
    }

    /// `State` (`cxx:334-346`).
    pub fn state(&self, slot: SlotId) -> SlotState {
        let mut state = SlotState {
            slot,
            ..SlotState::default()
        };
        if let Some(entry) = self.find_slot(slot) {
            state.recipe_hash = entry.recipe_hash;
            state.generation = entry.generation;
            state.has_driver = entry.driver.is_some();
        }
        state
    }

    /// Sync recipe hash before Ensure Fill (`cxx:446-453`).
    pub fn prepare_ensure(&mut self, slot: SlotId, recipe_hash: u64) {
        let entry = self.change_slot(slot);
        if entry.recipe_hash != recipe_hash {
            entry.recipe_hash = recipe_hash;
            entry.clear_meshes();
        }
    }

    /// `collectDirty(graph, slot)` (`cxx:910-992`) — faces + free edges +
    /// coedge PolygonOnTri staleness.
    pub fn collect_dirty(&self, storage: &Storage, slot: SlotId) -> DirtySet {
        let Some(slot_data) = self.find_slot(slot) else {
            return DirtySet::default();
        };
        let mut dirty = DirtySet::default();

        for i in 0..storage.nb(NodeKind::Face) {
            let face_id = FaceId::new(i);
            if storage.is_node_removed(face_id.to_node_id()) {
                continue;
            }
            let entry = slot_data.face_meshes.get(i as usize);
            let stale = match entry {
                Some(e) => {
                    !e.is_present()
                        || !Self::is_slot_actual_of(slot_data, e.stamp)
                        || !e.node.is_fresh(storage)
                }
                None => true,
            };
            if stale {
                dirty.faces.push(face_id);
            }
        }

        for i in 0..storage.nb(NodeKind::Edge) {
            let edge_id = EdgeId::new(i);
            if storage.is_node_removed(edge_id.to_node_id()) || edge_has_faces(storage, edge_id)
            {
                continue;
            }
            let entry = slot_data.edge_meshes.get(i as usize);
            let stale = match entry {
                Some(e) => {
                    !e.is_present()
                        || !Self::is_slot_actual_of(slot_data, e.stamp)
                        || !e.node.is_fresh(storage)
                }
                None => true,
            };
            if stale {
                dirty.free_edges.push(edge_id);
            }
        }

        for i in 0..storage.nb(NodeKind::Face) {
            let face_id = FaceId::new(i);
            if storage.is_node_removed(face_id.to_node_id()) {
                continue;
            }
            if dirty.faces.iter().any(|f| *f == face_id) {
                continue;
            }
            if face_has_stale_coedge_polygon_on_tri(storage, slot_data, face_id) {
                dirty.faces.push(face_id);
            }
        }

        dirty
    }

    /// `Needs` (`cxx:520-534`) without invoking Fill.
    pub fn needs(&self, storage: &Storage, root: NodeId, slot: SlotId) -> bool {
        let Some(slot_data) = self.find_slot(slot) else {
            return true;
        };
        if let Some(driver) = &slot_data.driver {
            if slot_data.recipe_hash != driver.recipe_hash() {
                return true;
            }
        }
        !self.collect_dirty_under(storage, root, slot).is_empty()
    }

    /// Root-scoped dirty collection (`cxx:997-1003` via nodes array).
    pub fn collect_dirty_under(&self, storage: &Storage, root: NodeId, slot: SlotId) -> DirtySet {
        if !root.is_valid() {
            return DirtySet::default();
        }
        // Subset: when root is Face/Edge use that node; otherwise full-slot dirty.
        match root.kind {
            NodeKind::Face => {
                let mut all = self.collect_dirty(storage, slot);
                let face = FaceId::from_node_id(root);
                all.faces.retain(|f| *f == face);
                all.free_edges.clear();
                all
            }
            NodeKind::Edge => {
                let mut all = self.collect_dirty(storage, slot);
                let edge = EdgeId::from_node_id(root);
                all.free_edges.retain(|e| *e == edge);
                all.faces.clear();
                all
            }
            _ => self.collect_dirty(storage, slot),
        }
    }

    fn ensure_face_in(slot: &mut Slot, face: FaceId) -> &mut FaceMeshEntry {
        let idx = face.index as usize;
        if slot.face_meshes.len() <= idx {
            slot.face_meshes.resize(idx + 1, FaceMeshEntry::default());
        }
        &mut slot.face_meshes[idx]
    }

    fn ensure_edge_in(slot: &mut Slot, edge: EdgeId) -> &mut EdgeMeshEntry {
        let idx = edge.index as usize;
        if slot.edge_meshes.len() <= idx {
            slot.edge_meshes.resize(idx + 1, EdgeMeshEntry::default());
        }
        &mut slot.edge_meshes[idx]
    }

    fn ensure_coedge_in(slot: &mut Slot, coedge: CoEdgeId) -> &mut CoEdgeMeshEntry {
        let idx = coedge.index as usize;
        if slot.coedge_meshes.len() <= idx {
            slot.coedge_meshes
                .resize(idx + 1, CoEdgeMeshEntry::default());
        }
        &mut slot.coedge_meshes[idx]
    }

    fn ensure_face(&mut self, face: FaceId) -> &mut FaceMeshEntry {
        let slot = self.default_slot_mut();
        Self::ensure_face_in(slot, face)
    }

    fn ensure_edge(&mut self, edge: EdgeId) -> &mut EdgeMeshEntry {
        let slot = self.default_slot_mut();
        Self::ensure_edge_in(slot, edge)
    }

    fn ensure_coedge(&mut self, coedge: CoEdgeId) -> &mut CoEdgeMeshEntry {
        let slot = self.default_slot_mut();
        Self::ensure_coedge_in(slot, coedge)
    }

    /// `FindFaceMesh` default slot (`cxx:546-646`).
    pub fn find_face_mesh<'a>(
        &'a self,
        storage: &Storage,
        face: FaceId,
    ) -> Option<&'a FaceMeshEntry> {
        self.find_face_mesh_in(storage, DEFAULT_DISPLAY_SLOT, face)
    }

    pub fn find_face_mesh_in<'a>(
        &'a self,
        storage: &Storage,
        slot: SlotId,
        face: FaceId,
    ) -> Option<&'a FaceMeshEntry> {
        let slot_data = self.find_slot(slot)?;
        let entry = slot_data.face_meshes.get(face.index as usize)?;
        if !entry.is_present()
            || !Self::is_slot_actual_of(slot_data, entry.stamp)
            || !entry.node.is_fresh(storage)
        {
            return None;
        }
        Some(entry)
    }

    /// Raw face entry (no freshness) — Validate / BindFresh support.
    pub fn find_face_entry_raw(&self, face: FaceId) -> Option<&FaceMeshEntry> {
        self.default_slot().face_meshes.get(face.index as usize)
    }

    /// `ChangeFaceMesh` (`cxx:554-657`).
    pub fn change_face_mesh(&mut self, face: FaceId) -> &mut FaceMeshEntry {
        self.ensure_face(face)
    }

    pub fn change_face_mesh_in(&mut self, slot: SlotId, face: FaceId) -> &mut FaceMeshEntry {
        let slot_data = self.change_slot(slot);
        Self::ensure_face_in(slot_data, face)
    }

    pub fn clear_face_mesh(&mut self, face: FaceId) {
        if let Some(entry) = self
            .default_slot_mut()
            .face_meshes
            .get_mut(face.index as usize)
        {
            entry.reset();
        }
    }

    pub fn has_face_mesh(&self, storage: &Storage, face: FaceId) -> bool {
        self.find_face_mesh(storage, face).is_some()
    }

    pub fn find_edge_mesh<'a>(
        &'a self,
        storage: &Storage,
        edge: EdgeId,
    ) -> Option<&'a EdgeMeshEntry> {
        let slot_data = self.default_slot();
        let entry = slot_data.edge_meshes.get(edge.index as usize)?;
        if !entry.is_present()
            || !Self::is_slot_actual_of(slot_data, entry.stamp)
            || !entry.node.is_fresh(storage)
        {
            return None;
        }
        Some(entry)
    }

    pub fn change_edge_mesh(&mut self, edge: EdgeId) -> &mut EdgeMeshEntry {
        self.ensure_edge(edge)
    }

    pub fn change_edge_mesh_in(&mut self, slot: SlotId, edge: EdgeId) -> &mut EdgeMeshEntry {
        let slot_data = self.change_slot(slot);
        Self::ensure_edge_in(slot_data, edge)
    }

    pub fn clear_edge_mesh(&mut self, edge: EdgeId) {
        if let Some(entry) = self
            .default_slot_mut()
            .edge_meshes
            .get_mut(edge.index as usize)
        {
            entry.reset();
        }
    }

    pub fn change_coedge_mesh(&mut self, coedge: CoEdgeId) -> &mut CoEdgeMeshEntry {
        self.ensure_coedge(coedge)
    }

    pub fn clear_coedge_mesh(&mut self, coedge: CoEdgeId) {
        if let Some(entry) = self
            .default_slot_mut()
            .coedge_meshes
            .get_mut(coedge.index as usize)
        {
            entry.reset();
        }
    }

    pub fn find_coedge_entry_raw(&self, coedge: CoEdgeId) -> Option<&CoEdgeMeshEntry> {
        let entry = self.default_slot().coedge_meshes.get(coedge.index as usize)?;
        entry.is_present().then_some(entry)
    }

    /// `HasCoEdgeMesh` (`CacheMesh.cxx:569-572` / `:672-676`).
    pub fn has_coedge_mesh(&self, storage: &Storage, coedge: CoEdgeId) -> bool {
        self.find_coedge_mesh(storage, coedge).is_some()
    }

    /// `findCoEdgeMesh` (`CacheMesh.cxx:842-859`).
    pub fn find_coedge_mesh<'a>(
        &'a self,
        storage: &Storage,
        coedge: CoEdgeId,
    ) -> Option<&'a CoEdgeMeshEntry> {
        let slot_data = self.default_slot();
        let entry = slot_data.coedge_meshes.get(coedge.index as usize)?;
        if !entry.is_present()
            || !Self::is_slot_actual_of(slot_data, entry.slot_stamp)
            || !entry.coedge_stamp.is_fresh(storage)
        {
            return None;
        }
        Some(entry)
    }

    /// `FindCoEdgePolygon2D` (`CacheMesh.cxx:739-754` / `:777-781`).
    pub fn find_coedge_polygon2d_entry<'a>(
        &'a self,
        storage: &Storage,
        coedge: CoEdgeId,
    ) -> Option<&'a CoEdgeMeshEntry> {
        let slot_data = self.default_slot();
        let entry = slot_data.coedge_meshes.get(coedge.index as usize)?;
        if !entry.is_present()
            || !Self::is_slot_actual_of(slot_data, entry.slot_stamp)
            || !entry.coedge_stamp.is_fresh(storage)
        {
            return None;
        }
        Some(entry)
    }

    /// `FindCoEdgePolygonOnTri` (`CacheMesh.cxx:758-773` / `:785-789`).
    pub fn find_coedge_polygon_on_tri_entry<'a>(
        &'a self,
        storage: &Storage,
        coedge: CoEdgeId,
    ) -> Option<&'a CoEdgeMeshEntry> {
        let slot_data = self.default_slot();
        let entry = slot_data.coedge_meshes.get(coedge.index as usize)?;
        if !entry.is_present()
            || !Self::is_slot_actual_of(slot_data, entry.slot_stamp)
            || !entry.coedge_stamp.is_fresh(storage)
            || !is_coedge_polygon_on_tri_fresh(slot_data, entry)
        {
            return None;
        }
        Some(entry)
    }

    /// `BindFresh(FaceMeshEntry)` (`cxx:404-410`).
    pub fn bind_fresh_face(&self, storage: &Storage, entry: &mut FaceMeshEntry, face: FaceId) {
        self.bind_fresh_face_in(storage, DEFAULT_DISPLAY_SLOT, entry, face);
    }

    pub fn bind_fresh_face_in(
        &self,
        storage: &Storage,
        slot: SlotId,
        entry: &mut FaceMeshEntry,
        face: FaceId,
    ) {
        let _ = entry.node.bind_subtree_gen(storage, face.to_node_id());
        if let Some(slot_data) = self.find_slot(slot) {
            entry.stamp.recipe_hash = slot_data.recipe_hash;
            entry.stamp.slot_generation = slot_data.generation;
        }
    }

    /// `BindFresh(EdgeMeshEntry)` (`cxx:427-431`).
    pub fn bind_fresh_edge(&self, storage: &Storage, entry: &mut EdgeMeshEntry, edge: EdgeId) {
        self.bind_fresh_edge_in(storage, DEFAULT_DISPLAY_SLOT, entry, edge);
    }

    pub fn bind_fresh_edge_in(
        &self,
        storage: &Storage,
        slot: SlotId,
        entry: &mut EdgeMeshEntry,
        edge: EdgeId,
    ) {
        let _ = entry.node.bind_subtree_gen(storage, edge.to_node_id());
        if let Some(slot_data) = self.find_slot(slot) {
            entry.stamp.recipe_hash = slot_data.recipe_hash;
            entry.stamp.slot_generation = slot_data.generation;
        }
    }

    /// `BindFresh(CoEdgeMeshEntry)` (`cxx:415-422`).
    pub fn bind_fresh_coedge(
        &self,
        storage: &Storage,
        entry: &mut CoEdgeMeshEntry,
        coedge: CoEdgeId,
    ) {
        let _ = entry
            .coedge_stamp
            .bind_subtree_gen(storage, coedge.to_node_id());
        if coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            let face_id = storage.coedge(coedge).face_id;
            if face_id.is_valid() {
                let _ = entry
                    .face_topology_stamp
                    .bind_subtree_gen(storage, face_id.to_node_id());
                entry.bound_face_id = face_id;
                entry.face_mesh_generation = self
                    .find_face_entry_raw(face_id)
                    .map(|e| e.mesh_generation)
                    .unwrap_or(0);
            }
        }
        let slot_data = self.default_slot();
        entry.slot_stamp.recipe_hash = slot_data.recipe_hash;
        entry.slot_stamp.slot_generation = slot_data.generation;
    }

    /// `BumpFaceMeshGeneration` (`hxx:281`).
    pub fn bump_face_mesh_generation(&mut self, face: FaceId) {
        let entry = self.ensure_face(face);
        entry.mesh_generation = entry.mesh_generation.wrapping_add(1);
    }

    /// Mesh Editor `SetCachedTriangulation` body (`MeshView.cxx:501-505`).
    pub fn set_cached_face_triangulation(
        &mut self,
        storage: &Storage,
        face: FaceId,
        triangulation: Option<Arc<Triangulation>>,
    ) {
        let (recipe, gen) = {
            let slot = self.default_slot();
            (slot.recipe_hash, slot.generation)
        };
        let entry = self.change_face_mesh(face);
        entry.triangulation = triangulation;
        let _ = entry.node.bind_subtree_gen(storage, face.to_node_id());
        entry.stamp.recipe_hash = recipe;
        entry.stamp.slot_generation = gen;
    }

    /// Mesh Editor Face `Clear` representation (`cxx:514-516`).
    pub fn clear_cached_face_representation(&mut self, storage: &Storage, face: FaceId) {
        let (recipe, gen) = {
            let slot = self.default_slot();
            (slot.recipe_hash, slot.generation)
        };
        let entry = self.change_face_mesh(face);
        entry.clear_representation();
        let _ = entry.node.bind_subtree_gen(storage, face.to_node_id());
        entry.stamp.recipe_hash = recipe;
        entry.stamp.slot_generation = gen;
    }

    /// Mesh Editor `SetCachedPolygon3D` (`cxx:536-539`).
    pub fn set_cached_edge_polygon3d(
        &mut self,
        storage: &Storage,
        edge: EdgeId,
        polygon: Option<Arc<Polygon3D>>,
    ) {
        let (recipe, gen) = {
            let slot = self.default_slot();
            (slot.recipe_hash, slot.generation)
        };
        let entry = self.change_edge_mesh(edge);
        entry.polygon3d = polygon;
        let _ = entry.node.bind_subtree_gen(storage, edge.to_node_id());
        entry.stamp.recipe_hash = recipe;
        entry.stamp.slot_generation = gen;
    }

    fn refresh_coedge_mesh_stamps(&mut self, storage: &Storage, coedge: CoEdgeId) {
        let (recipe, gen, face_mesh_gen, face_id) = {
            let slot = self.default_slot();
            let face_id = if coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
                storage.coedge(coedge).face_id
            } else {
                FaceId::invalid()
            };
            let face_mesh_gen = if face_id.is_valid() {
                self.find_face_entry_raw(face_id)
                    .map(|e| e.mesh_generation)
                    .unwrap_or(0)
            } else {
                0
            };
            (slot.recipe_hash, slot.generation, face_mesh_gen, face_id)
        };
        let entry = self.change_coedge_mesh(coedge);
        let _ = entry
            .coedge_stamp
            .bind_subtree_gen(storage, coedge.to_node_id());
        if face_id.is_valid() {
            let _ = entry
                .face_topology_stamp
                .bind_subtree_gen(storage, face_id.to_node_id());
            entry.bound_face_id = face_id;
            entry.face_mesh_generation = face_mesh_gen;
        }
        entry.slot_stamp.recipe_hash = recipe;
        entry.slot_stamp.slot_generation = gen;
    }

    /// Mesh Editor `SetCachedPolygon2D` (`cxx:579-582`).
    pub fn set_cached_coedge_polygon2d(
        &mut self,
        storage: &Storage,
        coedge: CoEdgeId,
        polygon: Option<Arc<Polygon2D>>,
    ) {
        self.change_coedge_mesh(coedge).polygon2d = polygon;
        self.refresh_coedge_mesh_stamps(storage, coedge);
    }

    /// Mesh Editor `AppendCachedPolygonOnTri` (`cxx:562-565`).
    pub fn append_cached_coedge_polygon_on_tri(
        &mut self,
        storage: &Storage,
        coedge: CoEdgeId,
        polygon: Arc<PolyPolygonOnTriangulation>,
    ) {
        self.change_coedge_mesh(coedge)
            .polygons_on_tri
            .push(polygon);
        self.refresh_coedge_mesh_stamps(storage, coedge);
    }

    pub fn find_edge_mesh_in<'a>(
        &'a self,
        storage: &Storage,
        slot: SlotId,
        edge: EdgeId,
    ) -> Option<&'a EdgeMeshEntry> {
        let slot_data = self.find_slot(slot)?;
        let entry = slot_data.edge_meshes.get(edge.index as usize)?;
        if !entry.is_present()
            || !Self::is_slot_actual_of(slot_data, entry.stamp)
            || !entry.node.is_fresh(storage)
        {
            return None;
        }
        Some(entry)
    }

    pub fn find_coedge_polygon2d_in<'a>(
        &'a self,
        storage: &Storage,
        slot: SlotId,
        coedge: CoEdgeId,
    ) -> Option<&'a Arc<Polygon2D>> {
        let slot_data = self.find_slot(slot)?;
        let entry = slot_data.coedge_meshes.get(coedge.index as usize)?;
        if entry.polygon2d.is_none()
            || !Self::is_slot_actual_of(slot_data, entry.slot_stamp)
            || !entry.coedge_stamp.is_fresh(storage)
        {
            return None;
        }
        entry.polygon2d.as_ref()
    }

    pub fn find_coedge_polygon_on_tri_in<'a>(
        &'a self,
        storage: &Storage,
        slot: SlotId,
        coedge: CoEdgeId,
    ) -> Option<&'a [Arc<PolyPolygonOnTriangulation>]> {
        let slot_data = self.find_slot(slot)?;
        let entry = slot_data.coedge_meshes.get(coedge.index as usize)?;
        if entry.polygons_on_tri.is_empty()
            || !Self::is_slot_actual_of(slot_data, entry.slot_stamp)
            || !entry.coedge_stamp.is_fresh(storage)
            || !is_coedge_polygon_on_tri_fresh(slot_data, entry)
        {
            return None;
        }
        Some(entry.polygons_on_tri.as_slice())
    }

    /// `CopyFreshTo` (`cxx:161-266`) — copy fresh mesh entries into target cache.
    pub fn copy_fresh_to(&self, copy: &mut CopyRemap<'_>) {
        let active = self.active_slot;
        let source_storage = copy.source_graph().storage();
        let mut slot_ids: Vec<SlotId> = self.slots.keys().copied().collect();
        slot_ids.sort_unstable();

        #[derive(Clone)]
        struct FaceCopy {
            slot: SlotId,
            src: FaceId,
            entry: FaceMeshEntry,
        }
        #[derive(Clone)]
        struct EdgeCopy {
            slot: SlotId,
            src: EdgeId,
            entry: EdgeMeshEntry,
        }
        #[derive(Clone)]
        struct CoEdgeCopy {
            slot: SlotId,
            src: CoEdgeId,
            entry: CoEdgeMeshEntry,
            has_poly2d: bool,
            has_on_tri: bool,
        }

        let mut faces = Vec::new();
        let mut edges = Vec::new();
        let mut coedges = Vec::new();
        let mut slot_meta: Vec<(SlotId, Option<Arc<dyn MeshDriver>>, u64)> = Vec::new();

        for &slot_id in &slot_ids {
            let Some(src_slot) = self.find_slot(slot_id) else {
                continue;
            };
            slot_meta.push((slot_id, src_slot.driver.clone(), src_slot.recipe_hash));
            for i in 0..src_slot.face_meshes.len() {
                let face = FaceId::new(i as u32);
                if let Some(entry) = self.find_face_mesh_in(source_storage, slot_id, face) {
                    faces.push(FaceCopy {
                        slot: slot_id,
                        src: face,
                        entry: entry.clone(),
                    });
                }
            }
            for i in 0..src_slot.edge_meshes.len() {
                let edge = EdgeId::new(i as u32);
                if let Some(entry) = self.find_edge_mesh_in(source_storage, slot_id, edge) {
                    edges.push(EdgeCopy {
                        slot: slot_id,
                        src: edge,
                        entry: entry.clone(),
                    });
                }
            }
            for i in 0..src_slot.coedge_meshes.len() {
                let coedge = CoEdgeId::new(i as u32);
                let has_poly2d = self
                    .find_coedge_polygon2d_in(source_storage, slot_id, coedge)
                    .is_some();
                let has_on_tri = self
                    .find_coedge_polygon_on_tri_in(source_storage, slot_id, coedge)
                    .is_some();
                if !has_poly2d && !has_on_tri {
                    continue;
                }
                let Some(raw) = src_slot.coedge_meshes.get(i) else {
                    continue;
                };
                coedges.push(CoEdgeCopy {
                    slot: slot_id,
                    src: coedge,
                    entry: raw.clone(),
                    has_poly2d,
                    has_on_tri,
                });
            }
        }

        // Remap ids using source remap table before mutably borrowing target.
        let face_plan: Vec<(SlotId, FaceId, FaceMeshEntry)> = faces
            .into_iter()
            .filter_map(|f| {
                let dst = copy.target_node(f.src.to_node_id());
                (dst.is_valid() && dst.kind == NodeKind::Face)
                    .then_some((f.slot, FaceId::new(dst.index), f.entry))
            })
            .collect();
        let edge_plan: Vec<(SlotId, EdgeId, EdgeMeshEntry)> = edges
            .into_iter()
            .filter_map(|e| {
                let dst = copy.target_node(e.src.to_node_id());
                (dst.is_valid() && dst.kind == NodeKind::Edge)
                    .then_some((e.slot, EdgeId::new(dst.index), e.entry))
            })
            .collect();
        let coedge_plan: Vec<(SlotId, CoEdgeId, CoEdgeMeshEntry, bool, bool)> = coedges
            .into_iter()
            .filter_map(|c| {
                let dst = copy.target_node(c.src.to_node_id());
                (dst.is_valid() && dst.kind == NodeKind::CoEdge).then_some((
                    c.slot,
                    CoEdgeId::new(dst.index),
                    c.entry,
                    c.has_poly2d,
                    c.has_on_tri,
                ))
            })
            .collect();

        let target = copy.target_graph();
        let BRepGraph {
            storage: target_storage,
            cache_registry,
            ..
        } = target;
        let target_cache = cache_registry
            .find_mut::<CacheMesh>(CACHE_MESH_ID)
            .expect("CacheMesh ensured");
        target_cache.set_active_display_slot(active);
        for (slot_id, driver, recipe) in slot_meta {
            let dst_slot = target_cache.change_slot(slot_id);
            dst_slot.driver = driver;
            dst_slot.recipe_hash = recipe;
            dst_slot.clear_meshes();
        }

        for (slot_id, dst_face, src_entry) in face_plan {
            if !dst_face.is_valid_in(target_storage.nb(NodeKind::Face)) {
                continue;
            }
            let (recipe, gen) = target_cache
                .find_slot(slot_id)
                .map(|s| (s.recipe_hash, s.generation))
                .unwrap_or((0, 1));
            let entry = target_cache.change_face_mesh_in(slot_id, dst_face);
            entry.triangulation = src_entry.triangulation;
            let _ = entry.node.bind_subtree_gen(target_storage, dst_face.to_node_id());
            entry.stamp.recipe_hash = recipe;
            entry.stamp.slot_generation = gen;
            entry.mesh_generation = entry.mesh_generation.wrapping_add(1);
        }

        for (slot_id, dst_edge, src_entry) in edge_plan {
            if !dst_edge.is_valid_in(target_storage.nb(NodeKind::Edge)) {
                continue;
            }
            let (recipe, gen) = target_cache
                .find_slot(slot_id)
                .map(|s| (s.recipe_hash, s.generation))
                .unwrap_or((0, 1));
            let entry = target_cache.change_edge_mesh_in(slot_id, dst_edge);
            entry.polygon3d = src_entry.polygon3d;
            let _ = entry.node.bind_subtree_gen(target_storage, dst_edge.to_node_id());
            entry.stamp.recipe_hash = recipe;
            entry.stamp.slot_generation = gen;
        }

        for (slot_id, dst_coedge, src_entry, has_poly2d, mut has_on_tri) in coedge_plan {
            if !dst_coedge.is_valid_in(target_storage.nb(NodeKind::CoEdge)) {
                continue;
            }
            if has_on_tri {
                let face_id = target_storage.coedge(dst_coedge).face_id;
                has_on_tri = face_id.is_valid()
                    && target_cache.find_slot(slot_id).is_some_and(|s| {
                        (face_id.index as usize) < s.face_meshes.len()
                            && s.face_meshes[face_id.index as usize].is_present()
                    });
            }
            let face_id = target_storage.coedge(dst_coedge).face_id;
            let face_mesh_gen = if face_id.is_valid() {
                target_cache
                    .find_slot(slot_id)
                    .and_then(|s| s.face_meshes.get(face_id.index as usize))
                    .map(|e| e.mesh_generation)
                    .unwrap_or(0)
            } else {
                0
            };
            let (recipe, gen) = target_cache
                .find_slot(slot_id)
                .map(|s| (s.recipe_hash, s.generation))
                .unwrap_or((0, 1));
            let entry = target_cache.change_coedge_mesh_in(slot_id, dst_coedge);
            if has_poly2d {
                entry.polygon2d = src_entry.polygon2d.clone();
            }
            if has_on_tri {
                for poly in &src_entry.polygons_on_tri {
                    entry.polygons_on_tri.push(poly.clone());
                }
            }
            if !entry.is_present() {
                entry.reset();
                continue;
            }
            let _ = entry
                .coedge_stamp
                .bind_subtree_gen(target_storage, dst_coedge.to_node_id());
            if face_id.is_valid() {
                let _ = entry
                    .face_topology_stamp
                    .bind_subtree_gen(target_storage, face_id.to_node_id());
                entry.bound_face_id = face_id;
                entry.face_mesh_generation = face_mesh_gen;
            }
            entry.slot_stamp.recipe_hash = recipe;
            entry.slot_stamp.slot_generation = gen;
        }
    }

    fn change_coedge_mesh_in(&mut self, slot: SlotId, coedge: CoEdgeId) -> &mut CoEdgeMeshEntry {
        let slot_data = self.change_slot(slot);
        Self::ensure_coedge_in(slot_data, coedge)
    }

    pub fn bind_fresh_coedge_in(
        &self,
        storage: &Storage,
        slot: SlotId,
        entry: &mut CoEdgeMeshEntry,
        coedge: CoEdgeId,
    ) {
        let _ = entry
            .coedge_stamp
            .bind_subtree_gen(storage, coedge.to_node_id());
        if coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            let face_id = storage.coedge(coedge).face_id;
            if face_id.is_valid() {
                let _ = entry
                    .face_topology_stamp
                    .bind_subtree_gen(storage, face_id.to_node_id());
                entry.bound_face_id = face_id;
                entry.face_mesh_generation = self
                    .find_slot(slot)
                    .and_then(|s| s.face_meshes.get(face_id.index as usize))
                    .map(|e| e.mesh_generation)
                    .unwrap_or(0);
            }
        }
        if let Some(slot_data) = self.find_slot(slot) {
            entry.slot_stamp.recipe_hash = slot_data.recipe_hash;
            entry.slot_stamp.slot_generation = slot_data.generation;
        }
    }
}

fn edge_has_faces(storage: &Storage, edge: EdgeId) -> bool {
    storage.edge_relations(edge).coedge_ids.iter().any(|c| {
        c.is_valid_in(storage.nb(NodeKind::CoEdge)) && storage.coedge(*c).face_id.is_valid()
    })
}

fn is_coedge_polygon_on_tri_fresh(slot: &Slot, entry: &CoEdgeMeshEntry) -> bool {
    if !entry.bound_face_id.is_valid() {
        return true;
    }
    let Some(face_entry) = slot.face_meshes.get(entry.bound_face_id.index as usize) else {
        return false;
    };
    face_entry.mesh_generation == entry.face_mesh_generation
}

fn face_has_stale_coedge_polygon_on_tri(
    storage: &Storage,
    slot: &Slot,
    face_id: FaceId,
) -> bool {
    for &wire_ref_id in &storage.face_relations(face_id).wire_ref_ids {
        if !wire_ref_id.is_valid() || wire_ref_id.index as usize >= storage.wire_refs.len() {
            continue;
        }
        let wire_id = storage.wire_ref(wire_ref_id).child_wire_id;
        if !wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
            continue;
        }
        for &coedge_id in &storage.wire_relations(wire_id).coedge_ids {
            if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
                continue;
            }
            if storage.coedge(coedge_id).face_id != face_id {
                continue;
            }
            let Some(raw) = slot.coedge_meshes.get(coedge_id.index as usize) else {
                continue;
            };
            if raw.is_present() && !is_coedge_polygon_on_tri_fresh(slot, raw) {
                return true;
            }
        }
    }
    false
}

impl Cache for CacheMesh {
    fn id(&self) -> OwnerId {
        CACHE_MESH_ID
    }

    fn name(&self) -> &str {
        "BRepGraph_CacheMesh"
    }

    fn clear(&mut self) {
        CacheMesh::clear(self);
    }

    fn copy_fresh_to(&self, copy: &mut CopyRemap<'_>) {
        CacheMesh::copy_fresh_to(self, copy);
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn clone_box(&self) -> Box<dyn Cache> {
        Box::new(self.clone())
    }
}
