//! `BRepGraph_RefId` — typed reference-table address.
//!
//! Source: `BRepGraph_RefId.hxx`.

use super::node_id::INVALID_INDEX;

/// `BRepGraph_RefId::Kind` (`hxx:35-44`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum RefKind {
    Shell = 0,
    Face = 1,
    Wire = 2,
    Vertex = 3,
    Solid = 4,
    Child = 5,
    Occurrence = 6,
}

impl RefKind {
    pub fn is_valid(self) -> bool {
        matches!(
            self,
            Self::Shell
                | Self::Face
                | Self::Wire
                | Self::Vertex
                | Self::Solid
                | Self::Child
                | Self::Occurrence
        )
    }

    pub(crate) fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(Self::Shell),
            1 => Some(Self::Face),
            2 => Some(Self::Wire),
            3 => Some(Self::Vertex),
            4 => Some(Self::Solid),
            5 => Some(Self::Child),
            6 => Some(Self::Occurrence),
            _ => None,
        }
    }
}

/// `BRepGraph_RefId` (`hxx:32`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RefId {
    pub kind: RefKind,
    pub index: u32,
}

impl Default for RefId {
    fn default() -> Self {
        Self::invalid(RefKind::Shell)
    }
}

impl RefId {
    pub const fn new(kind: RefKind, index: u32) -> Self {
        Self { kind, index }
    }

    pub const fn invalid(kind: RefKind) -> Self {
        Self::new(kind, INVALID_INDEX)
    }

    pub fn is_valid(self) -> bool {
        self.kind.is_valid() && self.index != INVALID_INDEX
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TypedRefId<const K: u8> {
    pub index: u32,
}

impl<const K: u8> Default for TypedRefId<K> {
    fn default() -> Self {
        Self::invalid()
    }
}

impl<const K: u8> TypedRefId<K> {
    pub const fn new(index: u32) -> Self {
        Self { index }
    }

    /// `Start()` (`hxx` typed RefId).
    pub const fn start() -> Self {
        Self::new(0)
    }

    pub const fn invalid() -> Self {
        Self::new(INVALID_INDEX)
    }

    /// `FromRefId` — kind must match `K`.
    pub fn from_ref_id(id: RefId) -> Self {
        debug_assert_eq!(id.kind as u8, K, "RefId kind mismatch");
        if !id.is_valid() {
            return Self::invalid();
        }
        Self::new(id.index)
    }

    pub fn is_valid(self) -> bool {
        self.index != INVALID_INDEX
    }

    pub fn is_valid_in(self, max_count: u32) -> bool {
        self.is_valid() && self.index < max_count
    }

    pub fn kind() -> RefKind {
        match K {
            0 => RefKind::Shell,
            1 => RefKind::Face,
            2 => RefKind::Wire,
            3 => RefKind::Vertex,
            4 => RefKind::Solid,
            5 => RefKind::Child,
            6 => RefKind::Occurrence,
            _ => RefKind::Shell,
        }
    }

    pub fn to_ref_id(self) -> RefId {
        RefId::new(Self::kind(), self.index)
    }
}

pub type ShellRefId = TypedRefId<{ RefKind::Shell as u8 }>;
pub type FaceRefId = TypedRefId<{ RefKind::Face as u8 }>;
pub type WireRefId = TypedRefId<{ RefKind::Wire as u8 }>;
pub type VertexRefId = TypedRefId<{ RefKind::Vertex as u8 }>;
pub type SolidRefId = TypedRefId<{ RefKind::Solid as u8 }>;
pub type ChildRefId = TypedRefId<{ RefKind::Child as u8 }>;
pub type OccurrenceRefId = TypedRefId<{ RefKind::Occurrence as u8 }>;
