//! `BRepGraph_ItemId` — transient Node/Reference address.
//!
//! Source: `BRepGraph_ItemId.hxx`. Use-records are not included.

use super::node_id::{NodeId, NodeKind, INVALID_INDEX};
use super::ref_id::{RefId, RefKind};

/// `BRepGraph_ItemId::Domain` (`hxx:33-38`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum ItemDomain {
    #[default]
    None = 0,
    Node = 1,
    Reference = 2,
}

/// `BRepGraph_ItemId` (`hxx:29-156`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ItemId {
    domain: ItemDomain,
    kind: u8,
    index: u32,
}

impl Default for ItemId {
    fn default() -> Self {
        Self::invalid()
    }
}

impl ItemId {
    pub fn invalid() -> Self {
        Self {
            domain: ItemDomain::None,
            kind: 0,
            index: INVALID_INDEX,
        }
    }

    pub fn from_node(node: NodeId) -> Self {
        if !node.is_valid() {
            return Self::invalid();
        }
        Self {
            domain: ItemDomain::Node,
            kind: node.kind as u8,
            index: node.index,
        }
    }

    pub fn from_ref(ref_id: RefId) -> Self {
        if !ref_id.is_valid() {
            return Self::invalid();
        }
        Self {
            domain: ItemDomain::Reference,
            kind: ref_id.kind as u8,
            index: ref_id.index,
        }
    }

    pub fn is_valid(self) -> bool {
        if self.index == INVALID_INDEX {
            return false;
        }
        match self.domain {
            ItemDomain::Node => NodeKind::from_u8(self.kind).is_some_and(|k| k.is_valid()),
            ItemDomain::Reference => RefKind::from_u8(self.kind).is_some_and(|k| k.is_valid()),
            ItemDomain::None => false,
        }
    }

    pub fn domain(self) -> ItemDomain {
        self.domain
    }

    pub fn is_node(self) -> bool {
        self.domain == ItemDomain::Node
    }

    pub fn is_reference(self) -> bool {
        self.domain == ItemDomain::Reference
    }

    pub fn index(self) -> u32 {
        self.index
    }

    pub fn raw_kind(self) -> u8 {
        self.kind
    }

    pub fn node_id(self) -> NodeId {
        if !self.is_node() {
            return NodeId::default();
        }
        match NodeKind::from_u8(self.kind) {
            Some(kind) if kind.is_valid() => NodeId::new(kind, self.index),
            _ => NodeId::default(),
        }
    }

    pub fn ref_id(self) -> RefId {
        if !self.is_reference() {
            return RefId::default();
        }
        match RefKind::from_u8(self.kind) {
            Some(kind) if kind.is_valid() => RefId::new(kind, self.index),
            _ => RefId::default(),
        }
    }
}

impl From<NodeId> for ItemId {
    fn from(node: NodeId) -> Self {
        Self::from_node(node)
    }
}

impl From<RefId> for ItemId {
    fn from(ref_id: RefId) -> Self {
        Self::from_ref(ref_id)
    }
}
