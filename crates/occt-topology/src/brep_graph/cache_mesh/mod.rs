//! `BRepGraph_CacheMesh` — runtime mesh cache.
//!
//! Source: `BRepGraph_CacheMesh.hxx` / `.cxx`. Multi-slot registry, Driver
//! register/Ensure, DirtySet, and CopyFreshTo are ported. OwnGen/SubtreeGen
//! freshness is wired to `BaseDef` counters when BindFresh is used.
//! Dirty collection lives in `dirty.rs`; mesh entry access in
//! `mesh_access.rs`; CopyFreshTo in `copy_fresh.rs`.

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};

use super::cache::{Cache, CACHE_MESH_ID};
use super::copy_remap::CopyRemap;
use super::layer_lock::OwnerId;
use super::storage::Storage;
use super::{EdgeId, FaceId};

// Re-export so `cache_mesh::NodeEntry` public API stays stable.
pub use super::cache::NodeEntry;


mod copy_fresh;
mod dirty;
mod mesh_access;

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

pub(crate) struct Slot {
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

pub(crate) fn is_coedge_polygon_on_tri_fresh(slot: &Slot, entry: &CoEdgeMeshEntry) -> bool {
    if !entry.bound_face_id.is_valid() {
        return true;
    }
    let Some(face_entry) = slot.face_meshes.get(entry.bound_face_id.index as usize) else {
        return false;
    };
    face_entry.mesh_generation == entry.face_mesh_generation
}
