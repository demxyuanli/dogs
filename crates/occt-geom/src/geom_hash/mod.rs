//! OCCT `GeomHash` (TKG3d) — geometric hashers for curve / surface / mesh
//! deduplication.
//!
//! Sources under `ModelingData/TKG3d/GeomHash/`.

mod curve_hasher;
mod hash_utils;
mod mesh_hasher;
mod primitives;
mod surface_hasher;

pub use curve_hasher::CurveHasher;
pub use mesh_hasher::{
    Polygon2DHasher, Polygon3DHasher, PolygonOnTriHashKey, PolygonOnTriHasher, TriangulationHasher,
};
pub use primitives::{AxisPlacementHasher, DirectionHasher, PointHasher, VectorHasher};
pub use surface_hasher::SurfaceHasher;
