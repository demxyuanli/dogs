//! `BRepGraph::UIDsView` — node / ref / ItemId UID lookup and version stamps.
//!
//! Source: `BRepGraph_UIDsView.cxx` (`Of` `:96-159`, `NodeIdFrom` `:164-191`,
//! `RefIdFrom` `:191-213`, `ItemIdFrom` `:217-236`, `Has` `:240-257`,
//! `Generation` / `GraphGUID` `:261-271`, `StampOf` `:275-445`,
//! `IsStale` `:449-504`).

use super::graph::BRepGraph;
use super::item_id::{ItemDomain, ItemId};
use super::node_id::NodeId;
use super::ref_id::RefId;
use super::rep_id::{RepId, RepKind};
use super::uid::{ItemUid, ItemUidDomain, RefUid, Uid};
use super::version_stamp::VersionStamp;

/// `BRepGraph::UIDsView` (`hxx`).
pub struct UidsView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> UidsView<'a> {
    pub(crate) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    /// `Of(NodeId)` (`cxx:96-110`).
    pub fn of_node(&self, node: NodeId) -> Uid {
        self.graph.storage().node_uid(node)
    }

    /// `Of(RefId)` (`cxx:114-133`).
    pub fn of_ref(&self, ref_id: RefId) -> RefUid {
        self.graph.storage().ref_uid(ref_id)
    }

    /// `Of(ItemId)` (`cxx:137-159`).
    pub fn of_item(&self, item: ItemId) -> ItemUid {
        if !item.is_valid() {
            return ItemUid::invalid();
        }
        match item.domain() {
            ItemDomain::Node => {
                let uid = self.of_node(item.node_id());
                if uid.is_valid() {
                    ItemUid::node(uid.kind, uid.counter)
                } else {
                    ItemUid::invalid()
                }
            }
            ItemDomain::Reference => {
                let uid = self.of_ref(item.ref_id());
                if uid.is_valid() {
                    ItemUid::reference(uid.kind, uid.counter)
                } else {
                    ItemUid::invalid()
                }
            }
            ItemDomain::None => ItemUid::invalid(),
        }
    }

    /// `Has(UID)` (`cxx:240-245`).
    pub fn has(&self, uid: Uid) -> bool {
        self.node_id_from(uid).is_valid()
    }

    /// `Has(RefUID)` (`cxx:247-250`).
    pub fn has_ref(&self, uid: RefUid) -> bool {
        self.ref_id_from(uid).is_valid()
    }

    /// `Has(ItemUID)` (`cxx:254-257`).
    pub fn has_item(&self, uid: ItemUid) -> bool {
        self.item_id_from(uid).is_valid()
    }

    /// `NodeIdFrom(UID)` (`cxx:164-191`).
    pub fn node_id_from(&self, uid: Uid) -> NodeId {
        self.graph.storage().node_id_from_uid(uid)
    }

    /// `RefIdFrom(RefUID)` (`cxx:191-213`).
    pub fn ref_id_from(&self, uid: RefUid) -> RefId {
        self.graph.storage().ref_id_from_uid(uid)
    }

    /// `ItemIdFrom(ItemUID)` (`cxx:217-236`).
    pub fn item_id_from(&self, uid: ItemUid) -> ItemId {
        if !uid.is_valid() {
            return ItemId::invalid();
        }
        match uid.domain() {
            ItemUidDomain::Node => {
                let Some(kind) = uid.node_kind() else {
                    return ItemId::invalid();
                };
                ItemId::from_node(self.node_id_from(Uid::new(kind, uid.counter())))
            }
            ItemUidDomain::Reference => {
                let Some(kind) = uid.ref_kind() else {
                    return ItemId::invalid();
                };
                ItemId::from_ref(self.ref_id_from(RefUid::new(kind, uid.counter())))
            }
            ItemUidDomain::None => ItemId::invalid(),
        }
    }

    /// `Generation()` (`cxx:261-264`).
    pub fn generation(&self) -> u32 {
        self.graph.storage().generation()
    }

    /// `GraphGUID()` (`cxx:268-271`).
    pub fn graph_guid(&self) -> [u8; 16] {
        self.graph.storage().graph_guid()
    }

    /// `StampOf(NodeId)` (`cxx:275-295`).
    pub fn stamp_of_node(&self, node: NodeId) -> VersionStamp {
        if !node.is_valid() {
            return VersionStamp::default();
        }
        let storage = self.graph.storage();
        let Some(base) = storage.base_def(node) else {
            return VersionStamp::default();
        };
        if storage.is_node_removed(node) {
            return VersionStamp::default();
        }
        let uid = Uid::new(node.kind, base.uid);
        if !uid.is_valid() {
            return VersionStamp::default();
        }
        VersionStamp::from_node(uid, base.own_gen, storage.generation())
    }

    /// `StampOf(RefId)` (`cxx:299-333`).
    pub fn stamp_of_ref(&self, ref_id: RefId) -> VersionStamp {
        if !ref_id.is_valid() {
            return VersionStamp::default();
        }
        let storage = self.graph.storage();
        let parent = storage.resolve_ref_parent_node_id(ref_id);
        if !parent.is_valid() || storage.is_ref_removed(ref_id) {
            return VersionStamp::default();
        }
        let Some(parent_def) = storage.base_def(parent) else {
            return VersionStamp::default();
        };
        if storage.is_node_removed(parent) {
            return VersionStamp::default();
        }
        let ref_uid = storage.ref_uid(ref_id);
        if !ref_uid.is_valid() {
            return VersionStamp::default();
        }
        VersionStamp::from_ref(ref_uid, parent_def.own_gen, storage.generation())
    }

    /// `StampOf(RepId)` (`cxx:337-424`) — stamp uses owning definition OwnGen.
    pub fn stamp_of_rep(&self, rep_id: RepId) -> VersionStamp {
        if !rep_id.is_valid() {
            return VersionStamp::default();
        }
        let storage = self.graph.storage();
        let parent = match rep_id.kind {
            RepKind::EdgeCurve3D => {
                if (rep_id.index as usize) >= storage.edge_curves3d.len()
                    || storage.is_rep_removed(RepKind::EdgeCurve3D, rep_id.index)
                {
                    return VersionStamp::default();
                }
                storage.edge_curves3d[rep_id.index as usize]
                    .parent_edge_id
                    .to_node_id()
            }
            RepKind::EdgePolygon3D => {
                if (rep_id.index as usize) >= storage.edge_polygons3d.len()
                    || storage.is_rep_removed(RepKind::EdgePolygon3D, rep_id.index)
                {
                    return VersionStamp::default();
                }
                storage.edge_polygons3d[rep_id.index as usize]
                    .parent_edge_id
                    .to_node_id()
            }
            RepKind::CoEdgeCurve2D => {
                if (rep_id.index as usize) >= storage.coedge_curves2d.len()
                    || storage.is_rep_removed(RepKind::CoEdgeCurve2D, rep_id.index)
                {
                    return VersionStamp::default();
                }
                storage.coedge_curves2d[rep_id.index as usize]
                    .parent_coedge_id
                    .to_node_id()
            }
            RepKind::CoEdgePolygon2D => {
                if (rep_id.index as usize) >= storage.coedge_polygons2d.len()
                    || storage.is_rep_removed(RepKind::CoEdgePolygon2D, rep_id.index)
                {
                    return VersionStamp::default();
                }
                storage.coedge_polygons2d[rep_id.index as usize]
                    .parent_coedge_id
                    .to_node_id()
            }
            RepKind::CoEdgePolygonOnTri => {
                if (rep_id.index as usize) >= storage.coedge_polygons_on_tri.len()
                    || storage.is_rep_removed(RepKind::CoEdgePolygonOnTri, rep_id.index)
                {
                    return VersionStamp::default();
                }
                storage.coedge_polygons_on_tri[rep_id.index as usize]
                    .parent_coedge_id
                    .to_node_id()
            }
            RepKind::FaceSurface => {
                if (rep_id.index as usize) >= storage.face_surfaces.len()
                    || storage.is_rep_removed(RepKind::FaceSurface, rep_id.index)
                {
                    return VersionStamp::default();
                }
                storage.face_surfaces[rep_id.index as usize]
                    .parent_face_id
                    .to_node_id()
            }
            RepKind::FaceTriangulation => {
                if (rep_id.index as usize) >= storage.face_triangulations.len()
                    || storage.is_rep_removed(RepKind::FaceTriangulation, rep_id.index)
                {
                    return VersionStamp::default();
                }
                storage.face_triangulations[rep_id.index as usize]
                    .parent_face_id
                    .to_node_id()
            }
        };
        let Some(base) = storage.base_def(parent) else {
            return VersionStamp::default();
        };
        if storage.is_node_removed(parent) {
            return VersionStamp::default();
        }
        VersionStamp::from_node(self.of_node(parent), base.own_gen, storage.generation())
    }

    /// `StampOf(ItemId)` (`cxx:428-445`).
    pub fn stamp_of_item(&self, item: ItemId) -> VersionStamp {
        if !item.is_valid() {
            return VersionStamp::default();
        }
        match item.domain() {
            ItemDomain::Node => self.stamp_of_node(item.node_id()),
            ItemDomain::Reference => self.stamp_of_ref(item.ref_id()),
            ItemDomain::None => VersionStamp::default(),
        }
    }

    /// `IsStale` (`cxx:449-504`).
    pub fn is_stale(&self, stamp: VersionStamp) -> bool {
        if !stamp.is_valid() {
            return true;
        }
        if stamp.generation != self.graph.storage().generation() {
            return true;
        }
        if stamp.is_node_stamp() {
            let node = self.node_id_from(stamp.node_uid);
            if !node.is_valid() {
                return true;
            }
            let storage = self.graph.storage();
            let Some(base) = storage.base_def(node) else {
                return true;
            };
            if storage.is_node_removed(node) {
                return true;
            }
            return base.own_gen != stamp.mutation_gen;
        }
        if stamp.is_ref_stamp() {
            let ref_id = self.ref_id_from(stamp.ref_uid);
            if !ref_id.is_valid() {
                return true;
            }
            let storage = self.graph.storage();
            let parent = storage.resolve_ref_parent_node_id(ref_id);
            if !parent.is_valid() || storage.is_ref_removed(ref_id) {
                return true;
            }
            let Some(parent_def) = storage.base_def(parent) else {
                return true;
            };
            if storage.is_node_removed(parent) {
                return true;
            }
            return parent_def.own_gen != stamp.mutation_gen;
        }
        true
    }
}
