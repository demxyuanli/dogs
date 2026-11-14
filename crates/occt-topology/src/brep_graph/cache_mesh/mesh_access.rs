//! Face / edge / coedge mesh entry access and BindFresh helpers.

use std::sync::Arc;

use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};

use super::super::node_id::NodeKind;
use super::super::storage::Storage;
use super::super::{CoEdgeId, EdgeId, FaceId};
use super::{
    is_coedge_polygon_on_tri_fresh, CacheMesh, CoEdgeMeshEntry, EdgeMeshEntry, FaceMeshEntry,
    Slot, SlotId, DEFAULT_DISPLAY_SLOT,
};

impl CacheMesh {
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

    pub(crate) fn change_coedge_mesh_in(
        &mut self,
        slot: SlotId,
        coedge: CoEdgeId,
    ) -> &mut CoEdgeMeshEntry {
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
