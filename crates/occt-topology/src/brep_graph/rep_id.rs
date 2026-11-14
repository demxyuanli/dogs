//! `BRepGraph_RepId` / `BRepGraphInc_RepId` — session-local use-record address.
//!
//! Source: `BRepGraphInc_RepId.hxx`.

use super::node_id::INVALID_INDEX;

/// `BRepGraph_RepId::Kind` (`hxx:37-46`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum RepKind {
    EdgeCurve3D = 0,
    EdgePolygon3D = 1,
    CoEdgeCurve2D = 2,
    CoEdgePolygon2D = 3,
    CoEdgePolygonOnTri = 4,
    FaceSurface = 5,
    FaceTriangulation = 6,
}

impl RepKind {
    pub fn is_valid(self) -> bool {
        matches!(
            self,
            Self::EdgeCurve3D
                | Self::EdgePolygon3D
                | Self::CoEdgeCurve2D
                | Self::CoEdgePolygon2D
                | Self::CoEdgePolygonOnTri
                | Self::FaceSurface
                | Self::FaceTriangulation
        )
    }
}

/// `BRepGraph_RepId` (`hxx:34`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RepId {
    pub kind: RepKind,
    pub index: u32,
}

impl Default for RepId {
    fn default() -> Self {
        Self::invalid(RepKind::EdgeCurve3D)
    }
}

impl RepId {
    pub const fn new(kind: RepKind, index: u32) -> Self {
        Self { kind, index }
    }

    pub const fn invalid(kind: RepKind) -> Self {
        Self::new(kind, INVALID_INDEX)
    }

    pub fn is_valid(self) -> bool {
        self.kind.is_valid() && self.index != INVALID_INDEX
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct TypedRepId<const K: u8> {
    pub index: u32,
}

impl<const K: u8> Default for TypedRepId<K> {
    /// Invalid sentinel — must NOT derive Default (u32::default() == 0 is a
    /// valid first-slot index and would falsely attach EdgeCurve3DRep 0).
    fn default() -> Self {
        Self::invalid()
    }
}

impl<const K: u8> TypedRepId<K> {
    pub const fn new(index: u32) -> Self {
        Self { index }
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
}

pub type EdgeCurve3DRepId = TypedRepId<{ RepKind::EdgeCurve3D as u8 }>;
pub type EdgePolygon3DRepId = TypedRepId<{ RepKind::EdgePolygon3D as u8 }>;
pub type CoEdgeCurve2DRepId = TypedRepId<{ RepKind::CoEdgeCurve2D as u8 }>;
pub type CoEdgePolygon2DRepId = TypedRepId<{ RepKind::CoEdgePolygon2D as u8 }>;
pub type CoEdgePolygonOnTriRepId = TypedRepId<{ RepKind::CoEdgePolygonOnTri as u8 }>;
pub type FaceSurfaceRepId = TypedRepId<{ RepKind::FaceSurface as u8 }>;
pub type FaceTriangulationRepId = TypedRepId<{ RepKind::FaceTriangulation as u8 }>;
