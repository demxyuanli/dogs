//! `BRepGraph_MutGuard` — RAII mutation scope + guarded ItemId bit-plane.
//!
//! Source: `BRepGraph_MutGuard.hxx`, `BRepGraph_EditorView_Mut.cxx` (`Mut`
//! factories `:257+`), `requireNoActiveGuard` (`EditorView.cxx:3477-3483`).
//! OwnedFlags / `requireUnlocked` are live via Storage + LayerLock.

use super::graph::BRepGraph;
use super::item_id::ItemId;
use super::node_id::NodeId;
use super::ref_id::RefId;
use super::storage::Storage;

impl Storage {
    /// `IsGuarded(ItemId)` (`Storage.hxx:1968`).
    pub fn is_guarded(&self, item: ItemId) -> bool {
        item.is_valid() && self.guarded.contains(&item)
    }

    /// `SetGuarded(ItemId)` (`Storage.hxx:1972`).
    pub fn set_guarded(&mut self, item: ItemId) {
        if item.is_valid() {
            self.guarded.insert(item);
        }
    }

    /// `ClearGuarded(ItemId)` (`Storage.hxx:1976`).
    pub fn clear_guarded(&mut self, item: ItemId) {
        self.guarded.remove(&item);
    }

    /// `IsOwned(ItemId)` (`Storage.lxx:254-257` / ItemId dispatch).
    pub fn is_owned(&self, item: ItemId) -> bool {
        item.is_valid() && self.owned.contains(&item)
    }

    /// `SetOwned(ItemId, bool)` (`Storage.lxx:262-269`).
    pub fn set_owned(&mut self, item: ItemId, owned: bool) {
        if !item.is_valid() {
            return;
        }
        if owned {
            self.owned.insert(item);
        } else {
            self.owned.remove(&item);
        }
    }
}

/// Node-scoped `BRepGraph_MutGuard` (`hxx`) — registers guarded bit on
/// construct; clears and optionally `markModified` on drop.
pub struct NodeMutGuard<'a> {
    graph: &'a mut BRepGraph,
    item: ItemId,
    node: NodeId,
    dirty: bool,
    active: bool,
}

impl<'a> NodeMutGuard<'a> {
    /// `EditorView::*Ops::Mut` factory core (`Mut.cxx:257-283`).
    pub fn acquire(graph: &'a mut BRepGraph, node: NodeId) -> Option<Self> {
        if !node.is_valid() || !node.is_valid_in(graph.storage().nb(node.kind)) {
            return None;
        }
        if graph.storage().is_node_removed(node) {
            return None;
        }
        let item = ItemId::from_node(node);
        if graph.storage().is_guarded(item) {
            // OCCT raises ProgramError; Rust returns None for double-acquire.
            return None;
        }
        graph.storage_mut().set_guarded(item);
        Some(Self {
            graph,
            item,
            node,
            dirty: false,
            active: true,
        })
    }

    pub fn id(&self) -> NodeId {
        self.node
    }

    pub fn item_id(&self) -> ItemId {
        self.item
    }

    /// `MarkDirty` (`hxx:193`).
    pub fn mark_dirty(&mut self) {
        self.dirty = true;
    }

    pub fn is_dirty(&self) -> bool {
        self.dirty
    }

    pub fn graph_mut(&mut self) -> &mut BRepGraph {
        self.dirty = true;
        self.graph
    }
}

impl Drop for NodeMutGuard<'_> {
    fn drop(&mut self) {
        if !self.active {
            return;
        }
        self.active = false;
        self.graph.storage_mut().clear_guarded(self.item);
        if self.dirty {
            self.graph.mark_node_modified(self.node);
        }
    }
}

/// Reference-scoped MutGuard subset.
pub struct RefMutGuard<'a> {
    graph: &'a mut BRepGraph,
    item: ItemId,
    ref_id: RefId,
    dirty: bool,
    active: bool,
}

impl<'a> RefMutGuard<'a> {
    pub fn acquire(graph: &'a mut BRepGraph, ref_id: RefId) -> Option<Self> {
        if !ref_id.is_valid() {
            return None;
        }
        let item = ItemId::from_ref(ref_id);
        if graph.storage().is_guarded(item) {
            return None;
        }
        graph.storage_mut().set_guarded(item);
        Some(Self {
            graph,
            item,
            ref_id,
            dirty: false,
            active: true,
        })
    }

    pub fn id(&self) -> RefId {
        self.ref_id
    }

    pub fn mark_dirty(&mut self) {
        self.dirty = true;
    }

    pub fn graph_mut(&mut self) -> &mut BRepGraph {
        self.dirty = true;
        self.graph
    }
}

impl Drop for RefMutGuard<'_> {
    fn drop(&mut self) {
        if !self.active {
            return;
        }
        self.active = false;
        self.graph.storage_mut().clear_guarded(self.item);
        if self.dirty {
            self.graph.mark_ref_modified(self.ref_id);
        }
    }
}

impl super::editor::EditorGen<'_> {
    /// `requireNoActiveGuard` (`cxx:3477-3483`) — returns false when guarded.
    pub fn require_no_active_guard(&self, item: ItemId) -> bool {
        !self.graph.storage().is_guarded(item)
    }

    /// `requireUnlocked` (`cxx:3466-3473`).
    pub fn require_unlocked(&self, item: ItemId) -> bool {
        !self.graph.storage().is_owned(item)
    }
}
