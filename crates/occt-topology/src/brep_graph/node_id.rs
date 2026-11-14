//! `BRepGraph_NodeId` — typed (Kind, Index) address into per-kind vectors.
//!
//! Source: `BRepGraph_NodeId.hxx`.

use std::hash::{Hash, Hasher};

/// `BRepGraph_NodeId::Kind` (`hxx:43-57`). Ordering does NOT match `TopAbs_ShapeEnum`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum NodeKind {
    Solid = 0,
    Shell = 1,
    Face = 2,
    Wire = 3,
    Edge = 4,
    Vertex = 5,
    Compound = 6,
    CompSolid = 7,
    CoEdge = 8,
    // 9 reserved
    Product = 10,
    Occurrence = 11,
}

impl NodeKind {
    /// `IsValidKind` (`hxx:60-78`).
    pub fn is_valid(self) -> bool {
        matches!(
            self,
            Self::Solid
                | Self::Shell
                | Self::Face
                | Self::Wire
                | Self::Edge
                | Self::Vertex
                | Self::Compound
                | Self::CompSolid
                | Self::CoEdge
                | Self::Product
                | Self::Occurrence
        )
    }

    /// `IsTopologyKind` (`hxx:243-246`).
    pub fn is_topology(self) -> bool {
        self.is_valid() && (self as u8) <= (Self::CoEdge as u8)
    }

    /// `IsAssemblyKind` (`hxx:249-252`).
    pub fn is_assembly(self) -> bool {
        matches!(self, Self::Product | Self::Occurrence)
    }

    pub(crate) fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(Self::Solid),
            1 => Some(Self::Shell),
            2 => Some(Self::Face),
            3 => Some(Self::Wire),
            4 => Some(Self::Edge),
            5 => Some(Self::Vertex),
            6 => Some(Self::Compound),
            7 => Some(Self::CompSolid),
            8 => Some(Self::CoEdge),
            10 => Some(Self::Product),
            11 => Some(Self::Occurrence),
            _ => None,
        }
    }
}

/// `BRepGraph_NodeId::THE_KIND_COUNT` (`hxx:256`).
pub const NODE_KIND_COUNT: usize = (NodeKind::Occurrence as usize) + 1;

/// `BRepGraph_NodeId::THE_INVALID_INDEX` (`hxx:258`).
pub const INVALID_INDEX: u32 = u32::MAX;

/// `BRepGraph_NodeId` (`hxx:36-402`).
#[derive(Debug, Clone, Copy)]
pub struct NodeId {
    pub kind: NodeKind,
    pub index: u32,
}

impl Default for NodeId {
    /// Default: invalid (`hxx:265-269`).
    fn default() -> Self {
        Self::invalid(NodeKind::Solid)
    }
}

impl PartialEq for NodeId {
    fn eq(&self, other: &Self) -> bool {
        self.kind == other.kind && self.index == other.index
    }
}

impl Eq for NodeId {}

impl Hash for NodeId {
    fn hash<H: Hasher>(&self, state: &mut H) {
        (self.kind as u8).hash(state);
        self.index.hash(state);
    }
}

impl NodeId {
    /// `BRepGraph_NodeId(Kind, Index)` (`hxx:271-275`).
    pub const fn new(kind: NodeKind, index: u32) -> Self {
        Self { kind, index }
    }

    /// `Start(Kind)` (`hxx:278-281`).
    pub const fn start(kind: NodeKind) -> Self {
        Self::new(kind, 0)
    }

    /// `Invalid(Kind)` (`hxx:284-288`).
    pub const fn invalid(kind: NodeKind) -> Self {
        Self::new(kind, INVALID_INDEX)
    }

    /// `IsValid()` (`hxx:290`).
    pub fn is_valid(self) -> bool {
        self.kind.is_valid() && self.index != INVALID_INDEX
    }

    /// `IsValid(theMaxCount)` (`hxx:294-297`).
    pub fn is_valid_in(self, max_count: u32) -> bool {
        self.is_valid() && self.index < max_count
    }
}

/// Compile-time typed wrapper (`hxx:87-240`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TypedId<const K: u8> {
    pub index: u32,
}

impl<const K: u8> Default for TypedId<K> {
    fn default() -> Self {
        Self::invalid()
    }
}

impl<const K: u8> TypedId<K> {
    pub const fn new(index: u32) -> Self {
        Self { index }
    }

    pub const fn start() -> Self {
        Self::new(0)
    }

    pub const fn invalid() -> Self {
        Self::new(INVALID_INDEX)
    }

    pub fn is_valid(self) -> bool {
        self.index != INVALID_INDEX
    }

    pub fn is_valid_in(self, max_count: u32) -> bool {
        self.is_valid() && self.index < max_count
    }

    pub fn kind() -> NodeKind {
        // Safety: TypedId is only constructed for known NodeKind discriminants.
        match K {
            0 => NodeKind::Solid,
            1 => NodeKind::Shell,
            2 => NodeKind::Face,
            3 => NodeKind::Wire,
            4 => NodeKind::Edge,
            5 => NodeKind::Vertex,
            6 => NodeKind::Compound,
            7 => NodeKind::CompSolid,
            8 => NodeKind::CoEdge,
            10 => NodeKind::Product,
            11 => NodeKind::Occurrence,
            _ => NodeKind::Solid,
        }
    }

    pub fn to_node_id(self) -> NodeId {
        NodeId::new(Self::kind(), self.index)
    }

    pub fn from_node_id(id: NodeId) -> Self {
        debug_assert_eq!(id.kind as u8, K, "NodeId kind mismatch");
        if !id.is_valid() {
            return Self::invalid();
        }
        Self::new(id.index)
    }
}

pub type SolidId = TypedId<{ NodeKind::Solid as u8 }>;
pub type ShellId = TypedId<{ NodeKind::Shell as u8 }>;
pub type FaceId = TypedId<{ NodeKind::Face as u8 }>;
pub type WireId = TypedId<{ NodeKind::Wire as u8 }>;
pub type EdgeId = TypedId<{ NodeKind::Edge as u8 }>;
pub type VertexId = TypedId<{ NodeKind::Vertex as u8 }>;
pub type CompoundId = TypedId<{ NodeKind::Compound as u8 }>;
pub type CompSolidId = TypedId<{ NodeKind::CompSolid as u8 }>;
pub type CoEdgeId = TypedId<{ NodeKind::CoEdge as u8 }>;
pub type ProductId = TypedId<{ NodeKind::Product as u8 }>;
pub type OccurrenceId = TypedId<{ NodeKind::Occurrence as u8 }>;
