//! CacheMesh::CopyFreshTo — copy fresh mesh entries into a remap target.

use std::sync::Arc;

use super::super::cache::CACHE_MESH_ID;
use super::super::copy_remap::CopyRemap;
use super::super::graph::BRepGraph;
use super::super::node_id::NodeKind;
use super::super::{CoEdgeId, EdgeId, FaceId};
use super::{
    CacheMesh, CoEdgeMeshEntry, EdgeMeshEntry, FaceMeshEntry, MeshDriver, SlotId,
};

impl CacheMesh {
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
}
