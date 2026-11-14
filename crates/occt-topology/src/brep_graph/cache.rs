//! `BRepGraph_Cache` — lightweight owner-bound base for transient cache services.
//!
//! Source: `BRepGraph_Cache.hxx` / `.cxx`.

use std::any::Any;

use super::copy_remap::CopyRemap;
use super::item_id::{ItemDomain, ItemId};
use super::layer_lock::OwnerId;
use super::node_id::{FaceId, NodeId, NodeKind};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, RefId, RefKind, ShellRefId, SolidRefId, VertexRefId,
    WireRefId,
};
use super::storage::Storage;

/// `BRepGraph_Cache` service identity GUID stand-in (`hxx:41`).
pub type CacheId = OwnerId;

/// Parse `xxxxxxxx-xxxx-xxxx-xxxx-xxxxxxxxxxxx` into 16 raw bytes.
pub fn guid_from_str(s: &str) -> CacheId {
    let hex: String = s.chars().filter(|c| *c != '-').collect();
    debug_assert_eq!(hex.len(), 32, "GUID hex length");
    let mut out = [0u8; 16];
    for i in 0..16 {
        out[i] = u8::from_str_radix(&hex[i * 2..i * 2 + 2], 16).expect("GUID hex");
    }
    out
}

/// `BRepGraph_CacheMesh::GetID` (`CacheMesh.cxx:31-34`).
pub const CACHE_MESH_ID: CacheId = [
    0xd7, 0x06, 0xee, 0x7b, 0x3c, 0x3a, 0x49, 0x94, 0x8f, 0xdc, 0xc6, 0x90, 0x2b, 0xd8, 0x14, 0x50,
];

/// `BRepGraph_CacheDerivedState::GetID` (`CacheDerivedState.cxx:41-44`).
pub const CACHE_DERIVED_STATE_ID: CacheId = [
    0xa1, 0xc2, 0xe3, 0xf4, 0x56, 0x78, 0x4a, 0xbc, 0x9d, 0xef, 0x01, 0x23, 0x45, 0x67, 0x89, 0xab,
];

/// `BRepGraph_Cache` (`hxx:37`) — registry-owned cache service.
pub trait Cache: Any + Send + Sync {
    /// `ID()` (`hxx:41`).
    fn id(&self) -> CacheId;

    /// `Name()` (`hxx:44`).
    fn name(&self) -> &str;

    /// `Clear()` (`hxx:47` / `cxx:215`).
    fn clear(&mut self);

    /// `CopyFreshTo` (`hxx:51` / `cxx:219`) — default copies nothing.
    fn copy_fresh_to(&self, _copy: &mut CopyRemap<'_>) {}

    /// `IsAttached()` (`hxx:181`).
    fn is_attached(&self) -> bool {
        false
    }

    /// `OnAttached` (`cxx:234`).
    fn on_attached(&mut self) {}

    /// `OnDetached` (`cxx:238`).
    fn on_detached(&mut self) {}

    fn as_any(&self) -> &dyn Any;
    fn as_any_mut(&mut self) -> &mut dyn Any;
    fn clone_box(&self) -> Box<dyn Cache>;
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
enum GenKind {
    #[default]
    None,
    Own,
    Subtree,
}

/// `BRepGraph_Cache::NodeEntry` (`hxx:61-114` / `cxx:31-115`).
#[derive(Debug, Clone, Copy, Default)]
pub struct NodeEntry {
    node: NodeId,
    generation: u32,
    kind: GenKind,
}

impl NodeEntry {
    /// `Reset` (`cxx:31-36`).
    pub fn reset(&mut self) {
        *self = Self::default();
    }

    /// `IsBound` (`hxx:90`).
    pub fn is_bound(self) -> bool {
        self.kind != GenKind::None
    }

    /// `Node` (`hxx:93`).
    pub fn node(self) -> NodeId {
        self.node
    }

    /// `BindOwnGen` via storage (`cxx:40-44`) — CacheMesh / CacheDerivedState path.
    ///
    /// Storage stand-in for attached-graph `NodeOwnGen` when the cache is not
    /// registry-attached (common for existing mesh/derived call sites).
    pub fn bind_own_gen(&mut self, storage: &Storage, node: NodeId) -> bool {
        self.bind_storage(storage, node, GenKind::Own)
    }

    /// `BindSubtreeGen` via storage (`cxx:48-52`).
    pub fn bind_subtree_gen(&mut self, storage: &Storage, node: NodeId) -> bool {
        self.bind_storage(storage, node, GenKind::Subtree)
    }

    /// `IsFreshOwn` via storage (`cxx:56-60`).
    pub fn is_fresh_own(self, storage: &Storage, node: NodeId) -> bool {
        self.is_fresh_storage(storage, node, GenKind::Own)
    }

    /// `IsFreshSubtree` via storage (`cxx:64-68`).
    pub fn is_fresh_subtree(self, storage: &Storage, node: NodeId) -> bool {
        self.is_fresh_storage(storage, node, GenKind::Subtree)
    }

    /// `IsFresh` against bind-time kind (`cxx:72-75`).
    pub fn is_fresh(self, storage: &Storage) -> bool {
        if self.kind == GenKind::None || !self.node.is_valid() {
            return false;
        }
        self.is_fresh_storage(storage, self.node, self.kind)
    }

    fn bind_storage(&mut self, storage: &Storage, node: NodeId, kind: GenKind) -> bool {
        let Some(gen) = node_gen(storage, node, kind) else {
            self.reset();
            return false;
        };
        self.node = node;
        self.generation = gen;
        self.kind = kind;
        true
    }

    fn is_fresh_storage(self, storage: &Storage, node: NodeId, kind: GenKind) -> bool {
        if self.kind != kind || self.node != node {
            return false;
        }
        match node_gen(storage, node, kind) {
            Some(gen) => gen == self.generation,
            None => false,
        }
    }
}

/// `BRepGraph_Cache::RefEntry` (`hxx:117-145` / `cxx:119-163`).
#[derive(Debug, Clone, Copy, Default)]
pub struct RefEntry {
    ref_id: RefId,
    generation: u32,
    is_bound: bool,
}

impl RefEntry {
    /// `Reset` (`cxx:119-124`).
    pub fn reset(&mut self) {
        *self = Self::default();
    }

    /// `IsBound` (`hxx:136`).
    pub fn is_bound(self) -> bool {
        self.is_bound
    }

    /// `Ref` (`hxx:139`).
    pub fn ref_id(self) -> RefId {
        self.ref_id
    }

    /// `BindOwnGen` (`cxx:128-142`).
    pub fn bind_own_gen(&mut self, storage: &Storage, ref_id: RefId) -> bool {
        let Some(gen) = ref_own_gen(storage, ref_id) else {
            self.reset();
            return false;
        };
        self.ref_id = ref_id;
        self.generation = gen;
        self.is_bound = true;
        true
    }

    /// `IsFreshOwn` (`cxx:146-156`).
    pub fn is_fresh_own(self, storage: &Storage, ref_id: RefId) -> bool {
        if !self.is_bound || self.ref_id != ref_id {
            return false;
        }
        match ref_own_gen(storage, ref_id) {
            Some(gen) => gen == self.generation,
            None => false,
        }
    }

    /// `IsFresh` (`cxx:160-163`).
    pub fn is_fresh(self, storage: &Storage) -> bool {
        self.is_fresh_own(storage, self.ref_id)
    }
}

/// `BRepGraph_Cache::ItemEntry` (`hxx:148-176` / `cxx:167-211`).
#[derive(Debug, Clone, Copy, Default)]
pub struct ItemEntry {
    item: ItemId,
    generation: u32,
    is_bound: bool,
}

impl ItemEntry {
    /// `Reset` (`cxx:167-172`).
    pub fn reset(&mut self) {
        *self = Self::default();
    }

    /// `IsBound` (`hxx:167`).
    pub fn is_bound(self) -> bool {
        self.is_bound
    }

    /// `Item` (`hxx:170`).
    pub fn item(self) -> ItemId {
        self.item
    }

    /// `BindOwnGen` (`cxx:176-190`).
    pub fn bind_own_gen(&mut self, storage: &Storage, item: ItemId) -> bool {
        let Some(gen) = item_own_gen(storage, item) else {
            self.reset();
            return false;
        };
        self.item = item;
        self.generation = gen;
        self.is_bound = true;
        true
    }

    /// `IsFreshOwn` (`cxx:194-204`).
    pub fn is_fresh_own(self, storage: &Storage, item: ItemId) -> bool {
        if !self.is_bound || self.item != item {
            return false;
        }
        match item_own_gen(storage, item) {
            Some(gen) => gen == self.generation,
            None => false,
        }
    }

    /// `IsFresh` (`cxx:208-211`).
    pub fn is_fresh(self, storage: &Storage) -> bool {
        self.is_fresh_own(storage, self.item)
    }
}

/// `NodeOwnGen` / `NodeSubtreeGen` (`cxx:242-273`).
fn node_gen(storage: &Storage, node: NodeId, kind: GenKind) -> Option<u32> {
    if !node.is_valid_in(storage.nb(node.kind)) || storage.is_node_removed(node) {
        return None;
    }
    let base = storage.base_def(node)?;
    match kind {
        GenKind::Own => Some(base.own_gen),
        GenKind::Subtree => Some(base.subtree_gen),
        GenKind::None => None,
    }
}

/// `RefOwnGen` (`cxx:277-386`) — parent node's OwnGen.
pub fn ref_own_gen(storage: &Storage, ref_id: RefId) -> Option<u32> {
    if storage.is_ref_removed(ref_id) {
        return None;
    }
    let parent = parent_node_of_ref(storage, ref_id)?;
    if !parent.is_valid() {
        return None;
    }
    let base = storage.base_def(parent)?;
    Some(base.own_gen)
}

/// `ItemOwnGen` (`cxx:390-407`).
pub fn item_own_gen(storage: &Storage, item: ItemId) -> Option<u32> {
    if !item.is_valid() {
        return None;
    }
    match item.domain() {
        ItemDomain::Node => node_gen(storage, item.node_id(), GenKind::Own),
        ItemDomain::Reference => ref_own_gen(storage, item.ref_id()),
        ItemDomain::None => None,
    }
}

/// Parent node used by `RefOwnGen` (`cxx:288-374`).
fn parent_node_of_ref(storage: &Storage, ref_id: RefId) -> Option<NodeId> {
    if !ref_id.is_valid() {
        return None;
    }
    match ref_id.kind {
        RefKind::Vertex => {
            // Cache.cxx:292-316 walks VertexRelations; use parent_edge_id when set,
            // else fall back to the relations scan.
            let id = VertexRefId::new(ref_id.index);
            if !id.is_valid_in(storage.nb_vertex_refs()) {
                return None;
            }
            let vref = storage.vertex_ref(id);
            let parent_edge = vref.parent_edge_id;
            if parent_edge.is_valid_in(storage.nb(NodeKind::Edge)) {
                return Some(parent_edge.to_node_id());
            }
            let vtx = vref.child_vertex_id;
            if !vtx.is_valid_in(storage.nb(NodeKind::Vertex)) {
                return None;
            }
            for &edge_id in &storage.vertex_relations(vtx).edge_ids {
                if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
                    continue;
                }
                let edge = storage.edge(edge_id);
                if edge.start_vertex_ref_id == id || edge.end_vertex_ref_id == id {
                    return Some(edge_id.to_node_id());
                }
            }
            None
        }
        RefKind::Wire => {
            let id = WireRefId::new(ref_id.index);
            if !id.is_valid_in(storage.nb_wire_refs()) {
                return None;
            }
            Some(storage.wire_ref(id).parent_face_id.to_node_id())
        }
        RefKind::Face => {
            let id = FaceRefId::new(ref_id.index);
            if !id.is_valid_in(storage.nb_face_refs()) {
                return None;
            }
            Some(storage.face_ref(id).parent_shell_id.to_node_id())
        }
        RefKind::Shell => {
            let id = ShellRefId::new(ref_id.index);
            if !id.is_valid_in(storage.nb_shell_refs()) {
                return None;
            }
            Some(storage.shell_ref(id).parent_solid_id.to_node_id())
        }
        RefKind::Solid => {
            let id = SolidRefId::new(ref_id.index);
            if !id.is_valid_in(storage.nb_solid_refs()) {
                return None;
            }
            Some(storage.solid_ref(id).parent_compsolid_id.to_node_id())
        }
        RefKind::Child => {
            let id = ChildRefId::new(ref_id.index);
            if !id.is_valid_in(storage.nb_child_refs()) {
                return None;
            }
            Some(storage.child_ref(id).parent_compound_id.to_node_id())
        }
        RefKind::Occurrence => {
            let id = OccurrenceRefId::new(ref_id.index);
            if !id.is_valid_in(storage.nb_occurrence_refs()) {
                return None;
            }
            Some(storage.occurrence_ref(id).parent_product_id.to_node_id())
        }
    }
}

/// `ResolveActiveFaceRef` helper shape (`cxx:439-452`).
#[allow(dead_code)]
pub(crate) fn resolve_active_face_ref(storage: &Storage, face_ref: FaceRefId) -> Option<FaceId> {
    let ref_id = face_ref.to_ref_id();
    if storage.is_ref_removed(ref_id) {
        return None;
    }
    if !face_ref.is_valid_in(storage.nb_face_refs()) {
        return None;
    }
    let face = storage.face_ref(face_ref).child_face_id;
    if !face.is_valid_in(storage.nb(NodeKind::Face)) || storage.is_node_removed(face.to_node_id())
    {
        return None;
    }
    Some(face)
}
