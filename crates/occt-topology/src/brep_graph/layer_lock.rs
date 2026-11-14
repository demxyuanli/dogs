//! `BRepGraph_LayerLock` — root-based ownership over OwnedFlags.
//!
//! Source: `BRepGraph_LayerLock.hxx` / `.cxx`. Owner GUID is stored as a
//! 16-byte id. LayerRegistry attach / TouchOwners remain stand-ins.

use std::collections::{HashMap, HashSet, VecDeque};

use super::cascade;
use super::copy_remap::CopyRemap;
use super::graph::BRepGraph;
use super::item_id::{ItemDomain, ItemId};
use super::layer::{Layer, LAYER_LOCK_ID};
use super::node_id::NodeId;
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, RefId, RefKind, ShellRefId, SolidRefId, VertexRefId,
    WireRefId,
};

/// Owner identifier stand-in for `Standard_GUID` (16 bytes).
pub type OwnerId = [u8; 16];

/// `BRepGraph_LayerLock` (`hxx`).
#[derive(Clone, Debug, Default)]
pub struct LayerLock {
    node_owners: HashMap<ItemId, OwnerId>,
    ref_owners: HashMap<ItemId, OwnerId>,
}

impl LayerLock {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn has_owners(&self) -> bool {
        !self.node_owners.is_empty() || !self.ref_owners.is_empty()
    }

    /// `HasOwner` (`cxx:175`) — O(1) OwnedFlags check.
    pub fn has_owner(graph: &BRepGraph, item: ItemId) -> bool {
        graph.storage().is_owned(item)
    }

    /// `FindOwnerId` (`cxx:116-170`) — direct root, then upward ancestor walk.
    pub fn find_owner_id(&self, graph: &BRepGraph, item: ItemId) -> Option<OwnerId> {
        if !item.is_valid() {
            return None;
        }
        match item.domain() {
            ItemDomain::Reference => {
                if let Some(owner) = self.ref_owners.get(&item) {
                    return Some(*owner);
                }
                let parent = parent_node_of_ref(graph, item.ref_id())?;
                self.find_owner_id(graph, ItemId::from_node(parent))
            }
            ItemDomain::Node => {
                if let Some(owner) = self.node_owners.get(&item) {
                    return Some(*owner);
                }
                self.is_covered_by_ancestor(graph, item)
            }
            ItemDomain::None => None,
        }
    }

    /// `SetOwner` (`cxx:219-326`) — direct root + descendant OwnedFlags.
    pub fn set_owner(
        &mut self,
        graph: &mut BRepGraph,
        item: ItemId,
        owner: OwnerId,
    ) -> bool {
        if !item.is_valid() {
            return false;
        }
        let existing = match item.domain() {
            ItemDomain::Node => self.node_owners.get(&item).copied(),
            ItemDomain::Reference => self.ref_owners.get(&item).copied(),
            ItemDomain::None => return false,
        };
        if let Some(existing) = existing {
            if existing == owner {
                set_item_owned(graph, item, true);
                return false;
            }
            return false;
        }
        if let Some(ancestor_owner) = self.is_covered_by_ancestor(graph, item) {
            if ancestor_owner == owner {
                set_item_owned(graph, item, true);
            }
            return false;
        }

        // Absorb same-owner descendant roots; reject conflicting ones
        // (`cxx:264-309`).
        let mut absorb = Vec::new();
        if item.is_node() {
            let mut seen = HashSet::new();
            let mut queue = VecDeque::new();
            queue.push_back(item.node_id());
            while let Some(node) = queue.pop_front() {
                if !seen.insert(node) {
                    continue;
                }
                for (child, rel_ref) in child_edges(graph.storage(), node) {
                    let child_item = ItemId::from_node(child);
                    if let Some(child_owner) = self.node_owners.get(&child_item) {
                        if *child_owner != owner {
                            return false;
                        }
                        absorb.push(child_item);
                    }
                    if let Some(ref_id) = rel_ref {
                        let ref_item = ItemId::from_ref(ref_id);
                        if let Some(ref_owner) = self.ref_owners.get(&ref_item) {
                            if *ref_owner != owner {
                                return false;
                            }
                            absorb.push(ref_item);
                        }
                    }
                    queue.push_back(child);
                }
            }
        }
        for abs in absorb {
            match abs.domain() {
                ItemDomain::Node => {
                    self.node_owners.remove(&abs);
                }
                ItemDomain::Reference => {
                    self.ref_owners.remove(&abs);
                }
                ItemDomain::None => {}
            }
        }

        match item.domain() {
            ItemDomain::Node => {
                self.node_owners.insert(item, owner);
            }
            ItemDomain::Reference => {
                self.ref_owners.insert(item, owner);
            }
            ItemDomain::None => return false,
        }
        set_item_owned(graph, item, true);
        if item.is_node() {
            expand_ownership(graph, item.node_id(), true);
        }
        true
    }

    /// `isCoveredByAncestor` (`cxx:777-821`).
    fn is_covered_by_ancestor(&self, graph: &BRepGraph, item: ItemId) -> Option<OwnerId> {
        match item.domain() {
            ItemDomain::Node => {
                let mut seen = HashSet::new();
                let mut queue = VecDeque::new();
                queue.push_back(item.node_id());
                while let Some(node) = queue.pop_front() {
                    if !seen.insert(node) {
                        continue;
                    }
                    for parent in cascade::direct_parents(graph.storage(), node) {
                        let parent_item = ItemId::from_node(parent);
                        if let Some(owner) = self.node_owners.get(&parent_item) {
                            return Some(*owner);
                        }
                        queue.push_back(parent);
                    }
                }
                None
            }
            ItemDomain::Reference => {
                let parent = parent_node_of_ref(graph, item.ref_id())?;
                let parent_item = ItemId::from_node(parent);
                if let Some(owner) = self.node_owners.get(&parent_item) {
                    return Some(*owner);
                }
                self.is_covered_by_ancestor(graph, parent_item)
            }
            ItemDomain::None => None,
        }
    }

    /// Unset when the direct owner matches `owner` (`LayerDeferred::unlockItem`).
    pub(crate) fn unset_owner_if(&mut self, graph: &mut BRepGraph, item: ItemId, owner: OwnerId) {
        let map = match item.domain() {
            ItemDomain::Node => &mut self.node_owners,
            ItemDomain::Reference => &mut self.ref_owners,
            ItemDomain::None => return,
        };
        if map.get(&item).copied() == Some(owner) {
            map.remove(&item);
            set_item_owned(graph, item, false);
        }
    }

    /// `UnsetOwner` (`cxx:337-372`) — clears root + descendants.
    pub fn unset_owner(&mut self, graph: &mut BRepGraph, item: ItemId) {
        if !item.is_valid() {
            return;
        }
        let removed = match item.domain() {
            ItemDomain::Node => self.node_owners.remove(&item).is_some(),
            ItemDomain::Reference => self.ref_owners.remove(&item).is_some(),
            ItemDomain::None => false,
        };
        if !removed {
            return;
        }
        set_item_owned(graph, item, false);
        if item.is_node() {
            expand_ownership(graph, item.node_id(), false);
        }
    }

    /// `Clear` (`cxx:505-523`).
    pub fn clear(&mut self, graph: &mut BRepGraph) {
        let nodes: Vec<ItemId> = self.node_owners.keys().copied().collect();
        for item in nodes {
            set_item_owned(graph, item, false);
            expand_ownership(graph, item.node_id(), false);
        }
        self.node_owners.clear();
        let refs: Vec<ItemId> = self.ref_owners.keys().copied().collect();
        for item in refs {
            set_item_owned(graph, item, false);
        }
        self.ref_owners.clear();
    }

    /// `OnNodeReplaced` (`cxx:423-440`).
    pub fn on_node_replaced(
        &mut self,
        storage: &mut super::storage::Storage,
        old_node: NodeId,
        new_node: NodeId,
    ) {
        let old_item = ItemId::from_node(old_node);
        let new_item = ItemId::from_node(new_node);
        let Some(owner) = self.node_owners.remove(&old_item) else {
            return;
        };
        self.node_owners.insert(new_item, owner);
        storage.set_owned(old_item, false);
        storage.set_owned(new_item, true);
    }

    /// `OnRefRemoved` (`cxx:486-494`).
    pub fn on_ref_removed(
        &mut self,
        storage: &mut super::storage::Storage,
        ref_id: RefId,
    ) {
        let item = ItemId::from_ref(ref_id);
        if self.ref_owners.remove(&item).is_some() {
            storage.set_owned(item, false);
        }
    }

    /// `CopyTo` (`cxx:444-482`) — remaps owner roots into `target` via `copy`.
    pub fn copy_to(&self, copy: &mut CopyRemap<'_>, target: &mut LayerLock) {
        if self.node_owners.is_empty() && self.ref_owners.is_empty() {
            return;
        }
        let mut pending: Vec<(ItemId, OwnerId)> = Vec::new();
        for (&src_item, &owner) in &self.node_owners {
            let dst_item = copy.target_item(src_item);
            if dst_item.is_valid() {
                pending.push((dst_item, owner));
            }
        }
        for (&src_item, &owner) in &self.ref_owners {
            let dst_item = copy.target_item(src_item);
            if dst_item.is_valid() {
                pending.push((dst_item, owner));
            }
        }
        let graph = copy.target_graph();
        for (dst_item, owner) in pending {
            let _ = target.set_owner(graph, dst_item, owner);
        }
    }

    /// `ScopedOwnerEdit` — temporarily clear OwnedFlags on one item.
    pub fn scoped_owner_edit<'a>(
        &'a mut self,
        graph: &'a mut BRepGraph,
        item: ItemId,
        owner: OwnerId,
    ) -> Option<ScopedOwnerEdit<'a>> {
        let found = self.find_owner_id(graph, item)?;
        if found != owner {
            return None;
        }
        set_item_owned(graph, item, false);
        Some(ScopedOwnerEdit {
            graph,
            item,
            active: true,
        })
    }
}

/// `BRepGraph_LayerLock::ScopedOwnerEdit` (`hxx:42-60`).
pub struct ScopedOwnerEdit<'a> {
    graph: &'a mut BRepGraph,
    item: ItemId,
    active: bool,
}

impl Drop for ScopedOwnerEdit<'_> {
    fn drop(&mut self) {
        if self.active {
            set_item_owned(self.graph, self.item, true);
            self.active = false;
        }
    }
}

/// `setItemOwned` (`cxx:527-554`).
fn set_item_owned(graph: &mut BRepGraph, item: ItemId, owned: bool) {
    graph.storage_mut().set_owned(item, owned);
}

/// `expandOwnership` (`cxx:558-576`) via recursive DirectChildren.
fn expand_ownership(graph: &mut BRepGraph, root: NodeId, owned: bool) {
    let mut seen = HashSet::new();
    let mut queue = VecDeque::new();
    queue.push_back(root);
    while let Some(node) = queue.pop_front() {
        if !seen.insert(node) {
            continue;
        }
        for (child, rel_ref) in child_edges(graph.storage(), node) {
            set_item_owned(graph, ItemId::from_node(child), owned);
            if let Some(ref_id) = rel_ref {
                set_item_owned(graph, ItemId::from_ref(ref_id), owned);
            }
            queue.push_back(child);
        }
    }
}

/// Parent node of a reference (`parentNodeId` used by `isCoveredByAncestor`).
fn parent_node_of_ref(graph: &BRepGraph, ref_id: RefId) -> Option<NodeId> {
    let storage = graph.storage();
    if !ref_id.is_valid() {
        return None;
    }
    match ref_id.kind {
        RefKind::Vertex => {
            let id = VertexRefId::new(ref_id.index);
            if !id.is_valid_in(storage.nb_vertex_refs()) {
                return None;
            }
            Some(storage.vertex_ref(id).parent_edge_id.to_node_id())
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

/// Direct child nodes plus the relation RefId used to reach them.
fn child_edges(
    storage: &super::storage::Storage,
    node: NodeId,
) -> Vec<(NodeId, Option<RefId>)> {
    use super::node_id::NodeKind;
    use super::{
        CompSolidId, CompoundId, FaceId, ProductId, ShellId, SolidId, WireId,
    };
    let mut out = Vec::new();
    if !node.is_valid_in(storage.nb(node.kind)) || storage.is_node_removed(node) {
        return out;
    }
    match node.kind {
        NodeKind::Compound => {
            let id = CompoundId::new(node.index);
            for &ref_id in &storage.compound_relations(id).child_ref_ids {
                if !ref_id.is_valid_in(storage.nb_child_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let child = storage.child_ref(ref_id).child_node_id;
                if child.is_valid() {
                    out.push((child, Some(ref_id.to_ref_id())));
                }
            }
        }
        NodeKind::CompSolid => {
            let id = CompSolidId::new(node.index);
            for &ref_id in &storage.compsolid_relations(id).solid_ref_ids {
                if !ref_id.is_valid_in(storage.nb_solid_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let child = storage.solid_ref(ref_id).child_solid_id.to_node_id();
                out.push((child, Some(ref_id.to_ref_id())));
            }
        }
        NodeKind::Solid => {
            let id = SolidId::new(node.index);
            for &ref_id in &storage.solid_relations(id).shell_ref_ids {
                if !ref_id.is_valid_in(storage.nb_shell_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let child = storage.shell_ref(ref_id).child_shell_id.to_node_id();
                out.push((child, Some(ref_id.to_ref_id())));
            }
        }
        NodeKind::Shell => {
            let id = ShellId::new(node.index);
            for &ref_id in &storage.shell_relations(id).face_ref_ids {
                if !ref_id.is_valid_in(storage.nb_face_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let child = storage.face_ref(ref_id).child_face_id.to_node_id();
                out.push((child, Some(ref_id.to_ref_id())));
            }
        }
        NodeKind::Face => {
            let id = FaceId::new(node.index);
            for &ref_id in &storage.face_relations(id).wire_ref_ids {
                if !ref_id.is_valid_in(storage.nb_wire_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let child = storage.wire_ref(ref_id).child_wire_id.to_node_id();
                out.push((child, Some(ref_id.to_ref_id())));
            }
        }
        NodeKind::Wire => {
            let id = WireId::new(node.index);
            for &coedge in &storage.wire_relations(id).coedge_ids {
                if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge))
                    || storage.is_node_removed(coedge.to_node_id())
                {
                    continue;
                }
                out.push((coedge.to_node_id(), None));
            }
        }
        NodeKind::Product => {
            let id = ProductId::new(node.index);
            for &ref_id in &storage.product_relations(id).occurrence_ref_ids {
                if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                    || storage.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let occ = storage.occurrence_ref(ref_id).child_occurrence_id;
                if occ.is_valid_in(storage.nb(NodeKind::Occurrence)) {
                    out.push((occ.to_node_id(), Some(ref_id.to_ref_id())));
                }
            }
        }
        _ => {
            for child in cascade::direct_children(storage, node) {
                out.push((child, None));
            }
        }
    }
    out
}

impl Layer for LayerLock {
    fn id(&self) -> OwnerId {
        LAYER_LOCK_ID
    }

    fn name(&self) -> &str {
        "Lock"
    }

    fn clear(&mut self) {
        self.node_owners.clear();
        self.ref_owners.clear();
    }

    fn invalidate_all(&mut self) {
        // LayerLock has no cached derived values beyond owner maps.
    }

    fn copy_to(&self, copy: &mut CopyRemap<'_>) {
        // `LayerLock.cxx:444-482` — Ensure on target then typed remap.
        if self.node_owners.is_empty() && self.ref_owners.is_empty() {
            return;
        }
        let mut target = LayerLock::new();
        LayerLock::copy_to(self, copy, &mut target);
        *copy.target_graph().layer_lock_mut() = target;
    }

    fn on_node_replaced(&mut self, old_node: NodeId, new_node: NodeId) {
        // Full path needs graph; compact/replace callers use typed method.
        let _ = (old_node, new_node);
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn clone_box(&self) -> Box<dyn Layer> {
        Box::new(self.clone())
    }
}
