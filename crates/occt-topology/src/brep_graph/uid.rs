//! Persistent UID types for nodes, refs, and ItemId.
//!
//! Source: `BRepGraph_UID.hxx`, `BRepGraph_RefUID` / `BRepGraph_ItemUID.hxx`.

use super::node_id::NodeKind;
use super::ref_id::RefKind;

/// `BRepGraph_UID` (`hxx:33-100`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Uid {
    pub kind: NodeKind,
    pub counter: u32,
}

/// `BRepGraph_RefUID`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RefUid {
    pub kind: RefKind,
    pub counter: u32,
}

impl Default for RefUid {
    fn default() -> Self {
        Self::invalid()
    }
}

impl RefUid {
    pub fn new(kind: RefKind, counter: u32) -> Self {
        Self { kind, counter }
    }

    pub fn invalid() -> Self {
        Self {
            kind: RefKind::Shell,
            counter: 0,
        }
    }

    pub fn is_valid(self) -> bool {
        self.counter > 0 && self.kind.is_valid()
    }
}

/// `BRepGraph_ItemUID` (`hxx:32+`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct ItemUid {
    domain: ItemUidDomain,
    kind: u8,
    counter: u32,
}

/// `BRepGraph_ItemUID::Domain`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum ItemUidDomain {
    #[default]
    None = 0,
    Node = 1,
    Reference = 2,
}

impl Default for ItemUid {
    fn default() -> Self {
        Self::invalid()
    }
}

impl ItemUid {
    pub fn invalid() -> Self {
        Self {
            domain: ItemUidDomain::None,
            kind: 0,
            counter: 0,
        }
    }

    pub fn node(kind: NodeKind, counter: u32) -> Self {
        Self {
            domain: ItemUidDomain::Node,
            kind: kind as u8,
            counter,
        }
    }

    pub fn reference(kind: RefKind, counter: u32) -> Self {
        Self {
            domain: ItemUidDomain::Reference,
            kind: kind as u8,
            counter,
        }
    }

    pub fn is_valid(self) -> bool {
        if self.counter == 0 {
            return false;
        }
        match self.domain {
            ItemUidDomain::Node => NodeKind::from_u8(self.kind).is_some_and(|k| k.is_valid()),
            ItemUidDomain::Reference => RefKind::from_u8(self.kind).is_some_and(|k| k.is_valid()),
            ItemUidDomain::None => false,
        }
    }

    pub fn domain(self) -> ItemUidDomain {
        self.domain
    }

    pub fn counter(self) -> u32 {
        self.counter
    }

    /// Raw kind discriminant byte (`NodeKind` / `RefKind` as u8).
    pub fn kind_byte(self) -> u8 {
        self.kind
    }

    /// `NodeKind()` when domain is Node.
    pub fn node_kind(self) -> Option<NodeKind> {
        if self.domain != ItemUidDomain::Node {
            return None;
        }
        NodeKind::from_u8(self.kind).filter(|k| k.is_valid())
    }

    /// `RefKind()` when domain is Reference.
    pub fn ref_kind(self) -> Option<RefKind> {
        if self.domain != ItemUidDomain::Reference {
            return None;
        }
        RefKind::from_u8(self.kind).filter(|k| k.is_valid())
    }
}

impl Default for Uid {
    fn default() -> Self {
        Self::invalid()
    }
}

impl Uid {
    /// Construct a valid UID (`hxx:43-47`); counter 0 is the invalid sentinel.
    pub fn new(kind: NodeKind, counter: u32) -> Self {
        Self { kind, counter }
    }

    /// `Invalid()` (`hxx:50`).
    pub fn invalid() -> Self {
        Self {
            kind: NodeKind::Solid,
            counter: 0,
        }
    }

    /// `IsValid()` (`hxx:53`).
    pub fn is_valid(self) -> bool {
        self.counter > 0 && self.kind.is_valid()
    }

    /// `IsTopology()` (`hxx:55-58`).
    pub fn is_topology(self) -> bool {
        self.is_valid() && self.kind.is_topology()
    }

    /// `IsAssembly()` (`hxx:60-63`).
    pub fn is_assembly(self) -> bool {
        self.is_valid() && self.kind.is_assembly()
    }
}
