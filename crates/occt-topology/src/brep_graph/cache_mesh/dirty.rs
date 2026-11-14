//! Dirty-set collection for BRepGraph_CacheMesh Ensure paths.

use super::super::node_id::{NodeId, NodeKind};
use super::super::storage::Storage;
use super::super::{EdgeId, FaceId};
use super::{is_coedge_polygon_on_tri_fresh, CacheMesh, DirtySet, Slot, SlotId};

impl CacheMesh {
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
}

fn edge_has_faces(storage: &Storage, edge: EdgeId) -> bool {
    storage.edge_relations(edge).coedge_ids.iter().any(|c| {
        c.is_valid_in(storage.nb(NodeKind::CoEdge)) && storage.coedge(*c).face_id.is_valid()
    })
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
