//! `BRepGraph_Layer` — abstract base for named attribute layers.
//!
//! Source: `BRepGraph_Layer.hxx` / `.cxx`.

use std::any::Any;

use super::copy_remap::CopyRemap;
use super::item_id::{ItemDomain, ItemId};
use super::layer_lock::OwnerId;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::{RefId, RefKind};

/// Layer GUID stand-in for `Standard_GUID`.
pub type LayerId = OwnerId;

/// `BRepGraph_LayerLock::GetID` (`LayerLock.cxx:101-104`).
pub const LAYER_LOCK_ID: LayerId = [
    0x6f, 0x4f, 0x4d, 0x72, 0x2e, 0x64, 0x4a, 0xd9, 0x8d, 0x02, 0xd3, 0x83, 0x3f, 0xe4, 0xb9, 0xd3,
];

/// `BRepGraph_LayerTopoSupplement::GetID` (`LayerTopoSupplement.cxx:79-82`).
pub const LAYER_TOPO_SUPPLEMENT_ID: LayerId = [
    0xbd, 0x76, 0xa3, 0x39, 0x99, 0x58, 0x4d, 0x92, 0xa3, 0xde, 0x12, 0x96, 0xbd, 0x67, 0xa9, 0x92,
];

/// `BRepGraph_LayerHistory::GetID` (`LayerHistory.cxx:222-225`).
pub const LAYER_HISTORY_GUID: LayerId = [
    0x7b, 0x67, 0x56, 0xa1, 0x0f, 0x98, 0x48, 0xb0, 0x99, 0x85, 0xc0, 0xab, 0x41, 0xe3, 0x80, 0x12,
];

/// `KindBit` (`hxx:144-147`).
pub fn kind_bit(kind: NodeKind) -> i32 {
    1 << (kind as i32)
}

/// `RefKindBit` (`hxx:178-181`).
pub fn ref_kind_bit(kind: RefKind) -> i32 {
    1 << (kind as i32)
}

/// `BRepGraph_Layer` (`hxx:65`) — registry-owned attribute layer.
pub trait Layer: Any + Send + Sync {
    /// `ID()` (`hxx:69`).
    fn id(&self) -> LayerId;

    /// `Name()` (`hxx:72`).
    fn name(&self) -> &str;

    /// `OnNodeRemoved` (`cxx:80`).
    fn on_node_removed(&mut self, _node: NodeId) {}

    /// `OnItemRemoved` (`cxx:84-102`).
    fn on_item_removed(&mut self, item: ItemId) {
        if !item.is_valid() {
            return;
        }
        match item.domain() {
            ItemDomain::Node => self.on_node_removed(item.node_id()),
            ItemDomain::Reference => self.on_ref_removed(item.ref_id()),
            ItemDomain::None => {}
        }
    }

    /// `OnNodeReplaced` (`cxx:132-135`).
    fn on_node_replaced(&mut self, _old_node: NodeId, _new_node: NodeId) {}

    /// `CopyTo` (`hxx:107`).
    ///
    /// Takes `&mut CopyRemap` so Ensure on the target graph can mutate the
    /// registry (OCCT `TargetGraph()` is non-const).
    fn copy_to(&self, _copy: &mut CopyRemap<'_>) {}

    /// `InvalidateAll` (`hxx:110`).
    fn invalidate_all(&mut self);

    /// `Clear` (`hxx:113`).
    fn clear(&mut self);

    /// `SubscribedKinds` (`cxx:73-76`).
    fn subscribed_kinds(&self) -> i32 {
        0
    }

    /// `OnNodeModified` (`cxx:106`).
    fn on_node_modified(&mut self, _node: NodeId) {}

    /// `OnItemModified` (`cxx:110-128`).
    fn on_item_modified(&mut self, item: ItemId) {
        if !item.is_valid() {
            return;
        }
        match item.domain() {
            ItemDomain::Node => self.on_node_modified(item.node_id()),
            ItemDomain::Reference => self.on_ref_modified(item.ref_id()),
            ItemDomain::None => {}
        }
    }

    /// `OnNodesModified` (`cxx:139-142`).
    fn on_nodes_modified(&mut self, _modified: &[NodeId]) {}

    /// `SubscribedRefKinds` (`cxx:146-149`).
    fn subscribed_ref_kinds(&self) -> i32 {
        0
    }

    /// `OnRefRemoved` (`cxx:153`).
    fn on_ref_removed(&mut self, _ref_id: RefId) {}

    /// `OnRefModified` (`cxx:157`).
    fn on_ref_modified(&mut self, _ref_id: RefId) {}

    /// `OnRefsModified` (`cxx:161-164`).
    fn on_refs_modified(&mut self, _modified: &[RefId]) {}

    /// `Revision` (`hxx:186`).
    fn revision(&self) -> u64 {
        0
    }

    /// `IsAttached` (`hxx:195`).
    fn is_attached(&self) -> bool {
        false
    }

    /// `OnAttached` (`cxx:38`).
    fn on_attached(&mut self) {}

    /// `OnDetached` (`cxx:42`).
    fn on_detached(&mut self) {}

    fn as_any(&self) -> &dyn Any;
    fn as_any_mut(&mut self) -> &mut dyn Any;
    fn clone_box(&self) -> Box<dyn Layer>;
}

/// Shared revision counter helper for concrete layers (`hxx:183-192`).
#[derive(Clone, Debug, Default)]
pub struct LayerRevision {
    revision: u64,
}

impl LayerRevision {
    pub fn get(&self) -> u64 {
        self.revision
    }

    /// `touch()` (`hxx:192`).
    pub fn touch(&mut self) {
        self.revision = self.revision.wrapping_add(1);
    }
}
