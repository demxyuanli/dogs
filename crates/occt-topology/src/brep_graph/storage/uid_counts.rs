//! UID, active counts, and soft-remove helpers for BRepGraphInc_Storage.

use super::super::node_id::{NodeId, NodeKind};
use super::super::ref_id::{RefId, RefKind};
use super::super::rep_id::RepKind;
use super::super::uid::Uid;
use super::super::ProductId;
use super::Storage;

impl Storage {
    pub fn nb_nodes(&self) -> u32 {
        self.nb(NodeKind::Vertex)
            + self.nb(NodeKind::Edge)
            + self.nb(NodeKind::CoEdge)
            + self.nb(NodeKind::Wire)
            + self.nb(NodeKind::Face)
            + self.nb(NodeKind::Shell)
            + self.nb(NodeKind::Solid)
            + self.nb(NodeKind::Compound)
            + self.nb(NodeKind::CompSolid)
            + self.nb(NodeKind::Product)
            + self.nb(NodeKind::Occurrence)
    }

    /// `SetNextNodeUIDCounter` (`Storage.hxx`).
    pub fn set_next_node_uid_counter(&mut self, kind: NodeKind, counter: u32) {
        let idx = kind as usize;
        if idx < self.next_node_uid.len() {
            self.next_node_uid[idx] = counter;
        }
    }

    /// `SetNextRefUIDCounter` (`Storage.hxx`).
    pub fn set_next_ref_uid_counter(&mut self, kind: RefKind, counter: u32) {
        let idx = kind as usize;
        if idx < self.next_ref_uid.len() {
            self.next_ref_uid[idx] = counter;
        }
    }

    /// `RebuildUIDReverseIndexes` (`Storage.cxx`) — rebuild `UID -> NodeId`
    /// and `RefUID -> RefId`.
    pub fn rebuild_uid_reverse_indexes(&mut self) {
        self.uid_to_node.clear();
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
            let nb = self.nb(kind);
            for i in 0..nb {
                let node = NodeId::new(kind, i);
                if self.is_node_removed(node) {
                    continue;
                }
                if let Some(base) = self.base_def(node) {
                    if base.uid > 0 {
                        self.uid_to_node.insert(Uid::new(kind, base.uid), node);
                    }
                }
            }
        }

        self.ref_uid_to_ref.clear();
        for kind in [
            RefKind::Shell,
            RefKind::Face,
            RefKind::Wire,
            RefKind::Vertex,
            RefKind::Solid,
            RefKind::Child,
            RefKind::Occurrence,
        ] {
            let nb = self.nb_refs(kind);
            for i in 0..nb {
                let ref_id = RefId::new(kind, i);
                if self.is_ref_removed(ref_id) {
                    continue;
                }
                let uid = self.ref_uid(ref_id);
                if uid.is_valid() {
                    self.ref_uid_to_ref.insert(uid, ref_id);
                }
            }
        }
    }

    /// `UIDsView::RefIdFrom` via reverse index.
    pub fn ref_id_from_uid(&self, uid: super::super::uid::RefUid) -> RefId {
        if !uid.is_valid() {
            return RefId::default();
        }
        let Some(&ref_id) = self.ref_uid_to_ref.get(&uid) else {
            return RefId::default();
        };
        if !self.ref_in_range(ref_id) || self.is_ref_removed(ref_id) {
            return RefId::default();
        }
        let current = self.ref_uid(ref_id);
        if current != uid {
            return RefId::default();
        }
        ref_id
    }

    /// Active count for a topology kind (matches `TopoView::*.Nb()`).
    pub fn nb(&self, kind: NodeKind) -> u32 {
        match kind {
            NodeKind::Vertex => self.vertices.len() as u32,
            NodeKind::Edge => self.edges.len() as u32,
            NodeKind::CoEdge => self.coedges.len() as u32,
            NodeKind::Wire => self.wires.len() as u32,
            NodeKind::Face => self.faces.len() as u32,
            NodeKind::Shell => self.shells.len() as u32,
            NodeKind::Solid => self.solids.len() as u32,
            NodeKind::Compound => self.compounds.len() as u32,
            NodeKind::CompSolid => self.compsolids.len() as u32,
            NodeKind::Product => self.products.len() as u32,
            NodeKind::Occurrence => self.occurrences.len() as u32,
        }
    }

    /// `NbActive*()` — allocated slots minus soft-removed (`hxx:250-280`).
    pub fn nb_active(&self, kind: NodeKind) -> u32 {
        self.nb(kind)
            .saturating_sub(self.soft_remove.nb_removed_nodes(kind))
    }

    /// `NbActiveFaceSurfaces` (`Storage.cxx:3663-3666`).
    pub fn nb_active_face_surfaces(&self) -> u32 {
        self.nb_face_surfaces().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::super::rep_id::RepKind::FaceSurface),
        )
    }

    /// `NbActiveEdgeCurves3D` (`Storage.cxx:3649-3652`).
    pub fn nb_active_edge_curves3d(&self) -> u32 {
        self.nb_edge_curves3d().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::super::rep_id::RepKind::EdgeCurve3D),
        )
    }

    /// `NbActiveCoEdgeCurves2D` (`Storage.cxx:3655-3658`).
    pub fn nb_active_coedge_curves2d(&self) -> u32 {
        self.nb_coedge_curves2d().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::super::rep_id::RepKind::CoEdgeCurve2D),
        )
    }

    /// `NbActiveFaceTriangulations` (`Storage.cxx:3670-3673`).
    pub fn nb_active_face_triangulations(&self) -> u32 {
        self.nb_face_triangulations().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::super::rep_id::RepKind::FaceTriangulation),
        )
    }

    /// `NbActiveEdgePolygons3D` (`Storage.cxx:3677-3680`).
    pub fn nb_active_edge_polygons3d(&self) -> u32 {
        self.nb_edge_polygons3d().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::super::rep_id::RepKind::EdgePolygon3D),
        )
    }

    /// `NbActiveCoEdgePolygons2D` (`Storage.cxx:3684-3687`).
    pub fn nb_active_coedge_polygons2d(&self) -> u32 {
        self.nb_coedge_polygons2d().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::super::rep_id::RepKind::CoEdgePolygon2D),
        )
    }

    /// `NbActiveCoEdgePolygonsOnTri` (`Storage.cxx:3691-3694`).
    pub fn nb_active_coedge_polygons_on_tri(&self) -> u32 {
        self.nb_coedge_polygons_on_tri().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::super::rep_id::RepKind::CoEdgePolygonOnTri),
        )
    }

    /// `AllocateNodeUID` (`cxx:562-620`).
    pub fn allocate_node_uid(&mut self, node: NodeId) -> Uid {
        if !node.is_valid_in(self.nb(node.kind)) {
            return Uid::invalid();
        }
        let kind_idx = node.kind as usize;
        let counter = self.next_node_uid[kind_idx];
        self.next_node_uid[kind_idx] = counter.wrapping_add(1);
        if let Some(base) = self.base_def_mut(node) {
            base.uid = counter;
        }
        let uid = Uid::new(node.kind, counter);
        self.uid_to_node.insert(uid, node);
        uid
    }

    /// `UIDsView::Of(NodeId)` via BaseDef.UID.
    pub fn node_uid(&self, node: NodeId) -> Uid {
        if !node.is_valid_in(self.nb(node.kind)) || self.is_node_removed(node) {
            return Uid::invalid();
        }
        let Some(base) = self.base_def(node) else {
            return Uid::invalid();
        };
        Uid::new(node.kind, base.uid)
    }

    pub fn has_uid(&self, uid: Uid) -> bool {
        uid.is_valid() && self.uid_to_node.contains_key(&uid)
    }

    /// `UIDsView::NodeIdFrom` (`cxx:164-191`).
    pub fn node_id_from_uid(&self, uid: Uid) -> NodeId {
        if !uid.is_valid() {
            return NodeId::default();
        }
        let Some(&node) = self.uid_to_node.get(&uid) else {
            return NodeId::default();
        };
        if !node.is_valid_in(self.nb(node.kind)) || self.is_node_removed(node) {
            return NodeId::default();
        }
        let Some(base) = self.base_def(node) else {
            return NodeId::default();
        };
        if base.uid != uid.counter {
            return NodeId::default();
        }
        node
    }

    /// `UIDsView::Of(RefId)` via BaseRef.UID.
    pub fn ref_uid(&self, ref_id: RefId) -> super::super::uid::RefUid {
        use super::super::uid::RefUid;
        if !ref_id.is_valid() || !self.ref_in_range(ref_id) || self.is_ref_removed(ref_id) {
            return RefUid::invalid();
        }
        let counter = match ref_id.kind {
            RefKind::Shell => self.shell_refs[ref_id.index as usize].base.uid,
            RefKind::Face => self.face_refs[ref_id.index as usize].base.uid,
            RefKind::Wire => self.wire_refs[ref_id.index as usize].base.uid,
            RefKind::Vertex => self.vertex_refs[ref_id.index as usize].base.uid,
            RefKind::Solid => self.solid_refs[ref_id.index as usize].base.uid,
            RefKind::Child => self.child_refs[ref_id.index as usize].base.uid,
            RefKind::Occurrence => self.occurrence_refs[ref_id.index as usize].base.uid,
        };
        RefUid::new(ref_id.kind, counter)
    }

    /// `AllocateRefUID` (`cxx:624+`) — writes BaseRef.UID.
    pub fn allocate_ref_uid(&mut self, kind: RefKind, index: u32) -> u32 {
        let kind_idx = kind as usize;
        if kind_idx >= self.next_ref_uid.len() {
            return 0;
        }
        let counter = self.next_ref_uid[kind_idx];
        self.next_ref_uid[kind_idx] = counter.wrapping_add(1);
        match kind {
            RefKind::Shell if (index as usize) < self.shell_refs.len() => {
                self.shell_refs[index as usize].base.uid = counter;
            }
            RefKind::Face if (index as usize) < self.face_refs.len() => {
                self.face_refs[index as usize].base.uid = counter;
            }
            RefKind::Wire if (index as usize) < self.wire_refs.len() => {
                self.wire_refs[index as usize].base.uid = counter;
            }
            RefKind::Vertex if (index as usize) < self.vertex_refs.len() => {
                self.vertex_refs[index as usize].base.uid = counter;
            }
            RefKind::Solid if (index as usize) < self.solid_refs.len() => {
                self.solid_refs[index as usize].base.uid = counter;
            }
            RefKind::Child if (index as usize) < self.child_refs.len() => {
                self.child_refs[index as usize].base.uid = counter;
            }
            RefKind::Occurrence if (index as usize) < self.occurrence_refs.len() => {
                self.occurrence_refs[index as usize].base.uid = counter;
            }
            _ => return 0,
        }
        let ref_id = RefId::new(kind, index);
        let uid = super::super::uid::RefUid::new(kind, counter);
        if uid.is_valid() {
            self.ref_uid_to_ref.insert(uid, ref_id);
        }
        counter
    }

    pub(crate) fn base_def(&self, node: NodeId) -> Option<&super::super::definition::BaseDef> {
        if !node.is_valid_in(self.nb(node.kind)) {
            return None;
        }
        Some(match node.kind {
            NodeKind::Vertex => &self.vertices[node.index as usize].base,
            NodeKind::Edge => &self.edges[node.index as usize].base,
            NodeKind::CoEdge => &self.coedges[node.index as usize].base,
            NodeKind::Wire => &self.wires[node.index as usize].base,
            NodeKind::Face => &self.faces[node.index as usize].base,
            NodeKind::Shell => &self.shells[node.index as usize].base,
            NodeKind::Solid => &self.solids[node.index as usize].base,
            NodeKind::Compound => &self.compounds[node.index as usize].base,
            NodeKind::CompSolid => &self.compsolids[node.index as usize].base,
            NodeKind::Product => &self.products[node.index as usize].base,
            NodeKind::Occurrence => &self.occurrences[node.index as usize].base,
        })
    }

    pub(crate) fn base_def_mut(&mut self, node: NodeId) -> Option<&mut super::super::definition::BaseDef> {
        if !node.is_valid_in(self.nb(node.kind)) {
            return None;
        }
        Some(match node.kind {
            NodeKind::Vertex => &mut self.vertices[node.index as usize].base,
            NodeKind::Edge => &mut self.edges[node.index as usize].base,
            NodeKind::CoEdge => &mut self.coedges[node.index as usize].base,
            NodeKind::Wire => &mut self.wires[node.index as usize].base,
            NodeKind::Face => &mut self.faces[node.index as usize].base,
            NodeKind::Shell => &mut self.shells[node.index as usize].base,
            NodeKind::Solid => &mut self.solids[node.index as usize].base,
            NodeKind::Compound => &mut self.compounds[node.index as usize].base,
            NodeKind::CompSolid => &mut self.compsolids[node.index as usize].base,
            NodeKind::Product => &mut self.products[node.index as usize].base,
            NodeKind::Occurrence => &mut self.occurrences[node.index as usize].base,
        })
    }

    /// `IsRemoved(NodeId)` (`hxx:1922` TypedStorePlanes dispatch).
    pub fn is_node_removed(&self, node: NodeId) -> bool {
        node.is_valid_in(self.nb(node.kind)) && self.soft_remove.is_node_removed(node)
    }

    /// `MarkRemoved(NodeId)` (`cxx:3170-3242`).
    pub fn mark_node_removed(&mut self, node: NodeId) -> bool {
        if !node.is_valid_in(self.nb(node.kind)) {
            return false;
        }
        let removed = self.soft_remove.mark_node_removed(node);
        if removed {
            self.unbind_original_on_remove(node);
        }
        removed
    }

    /// `IsRemoved(RepId)` / `RepStore::IsRemoved` (`hxx:1843-1846`).
    pub fn is_rep_removed(&self, kind: RepKind, index: u32) -> bool {
        let in_range = match kind {
            RepKind::EdgeCurve3D => index < self.nb_edge_curves3d(),
            RepKind::EdgePolygon3D => index < self.nb_edge_polygons3d(),
            RepKind::CoEdgeCurve2D => index < self.nb_coedge_curves2d(),
            RepKind::CoEdgePolygon2D => index < self.nb_coedge_polygons2d(),
            RepKind::CoEdgePolygonOnTri => index < self.nb_coedge_polygons_on_tri(),
            RepKind::FaceSurface => index < self.nb_face_surfaces(),
            RepKind::FaceTriangulation => index < self.nb_face_triangulations(),
        };
        in_range && self.soft_remove.is_rep_removed(kind, index)
    }

    /// `MarkRemoved(RepId)` (`cxx:3246+`).
    pub fn mark_rep_removed(&mut self, kind: RepKind, index: u32) -> bool {
        if !self.rep_in_range(kind, index) {
            return false;
        }
        self.soft_remove.mark_rep_removed(kind, index)
    }

    /// `SetRemoved(RepId, false)` — reactivate use-record (`Setters.cxx` update path).
    pub fn clear_rep_removed(&mut self, kind: RepKind, index: u32) -> bool {
        if !self.rep_in_range(kind, index) {
            return false;
        }
        self.soft_remove.clear_rep_removed(kind, index)
    }

    fn rep_in_range(&self, kind: RepKind, index: u32) -> bool {
        match kind {
            RepKind::EdgeCurve3D => index < self.nb_edge_curves3d(),
            RepKind::EdgePolygon3D => index < self.nb_edge_polygons3d(),
            RepKind::CoEdgeCurve2D => index < self.nb_coedge_curves2d(),
            RepKind::CoEdgePolygon2D => index < self.nb_coedge_polygons2d(),
            RepKind::CoEdgePolygonOnTri => index < self.nb_coedge_polygons_on_tri(),
            RepKind::FaceSurface => index < self.nb_face_surfaces(),
            RepKind::FaceTriangulation => index < self.nb_face_triangulations(),
        }
    }

    /// `IsRemoved(RefId)`.
    pub fn is_ref_removed(&self, ref_id: RefId) -> bool {
        ref_id.is_valid()
            && self.ref_in_range(ref_id)
            && self.soft_remove.is_ref_removed(ref_id)
    }

    /// `MarkRemovedRef` (`cxx:3311-3350`).
    pub fn mark_removed_ref(&mut self, ref_id: RefId) -> bool {
        if !ref_id.is_valid() || !self.ref_in_range(ref_id) {
            return false;
        }
        self.soft_remove.mark_ref_removed(ref_id)
    }

    pub(crate) fn ref_in_range(&self, ref_id: RefId) -> bool {
        match ref_id.kind {
            RefKind::Shell => (ref_id.index as usize) < self.shell_refs.len(),
            RefKind::Face => (ref_id.index as usize) < self.face_refs.len(),
            RefKind::Wire => (ref_id.index as usize) < self.wire_refs.len(),
            RefKind::Vertex => (ref_id.index as usize) < self.vertex_refs.len(),
            RefKind::Solid => (ref_id.index as usize) < self.solid_refs.len(),
            RefKind::Child => (ref_id.index as usize) < self.child_refs.len(),
            RefKind::Occurrence => (ref_id.index as usize) < self.occurrence_refs.len(),
        }
    }

    pub fn remove_subgraph_depth(&self) -> u32 {
        self.remove_subgraph_depth
    }

    pub fn increment_remove_subgraph_depth(&mut self) {
        self.remove_subgraph_depth = self.remove_subgraph_depth.saturating_add(1);
    }

    pub fn decrement_remove_subgraph_depth(&mut self) {
        self.remove_subgraph_depth = self.remove_subgraph_depth.saturating_sub(1);
    }

    pub fn unbind_node_uid(&mut self, node: NodeId) {
        if let Some(base) = self.base_def(node) {
            let uid = Uid::new(node.kind, base.uid);
            self.uid_to_node.remove(&uid);
        }
    }

    pub fn remove_from_root_products(&mut self, product_id: ProductId) {
        self.root_product_ids.retain(|p| *p != product_id);
    }

    pub fn nb_wire_refs(&self) -> u32 {
        self.wire_refs.len() as u32
    }

    pub fn nb_face_refs(&self) -> u32 {
        self.face_refs.len() as u32
    }

    pub fn nb_shell_refs(&self) -> u32 {
        self.shell_refs.len() as u32
    }

    pub fn nb_vertex_refs(&self) -> u32 {
        self.vertex_refs.len() as u32
    }

    pub fn nb_solid_refs(&self) -> u32 {
        self.solid_refs.len() as u32
    }

    pub fn nb_child_refs(&self) -> u32 {
        self.child_refs.len() as u32
    }

    pub fn nb_occurrence_refs(&self) -> u32 {
        self.occurrence_refs.len() as u32
    }

    /// `Nb*Refs` by kind (`RefsView::GenOps::Nb`, `RefsView.cxx:257-279`).
    pub fn nb_refs(&self, kind: RefKind) -> u32 {
        match kind {
            RefKind::Shell => self.nb_shell_refs(),
            RefKind::Face => self.nb_face_refs(),
            RefKind::Wire => self.nb_wire_refs(),
            RefKind::Vertex => self.nb_vertex_refs(),
            RefKind::Solid => self.nb_solid_refs(),
            RefKind::Child => self.nb_child_refs(),
            RefKind::Occurrence => self.nb_occurrence_refs(),
        }
    }

    /// `NbActive*Refs` (`Storage` active-ref counts).
    pub fn nb_active_refs(&self, kind: RefKind) -> u32 {
        self.nb_refs(kind)
            .saturating_sub(self.soft_remove.nb_removed_refs(kind))
    }
}
