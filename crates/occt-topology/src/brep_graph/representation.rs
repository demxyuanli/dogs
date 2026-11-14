//! Geometry representation use-records for incidence storage.
//!
//! Source: `BRepGraphInc_Representation.hxx`.

use std::sync::Arc;

use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use super::{CoEdgeId, EdgeId, FaceId};

/// `EdgeCurve3DRep` (`hxx:37-45`).
#[derive(Clone)]
pub struct EdgeCurve3DRep {
    pub parent_edge_id: EdgeId,
    pub curve: Option<Arc<dyn Curve>>,
    pub param_first: f64,
    pub param_last: f64,
}

impl Default for EdgeCurve3DRep {
    fn default() -> Self {
        Self {
            parent_edge_id: EdgeId::invalid(),
            curve: None,
            param_first: 0.0,
            param_last: 0.0,
        }
    }
}

impl std::fmt::Debug for EdgeCurve3DRep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EdgeCurve3DRep")
            .field("parent_edge_id", &self.parent_edge_id)
            .field("has_curve", &self.curve.is_some())
            .field("param_first", &self.param_first)
            .field("param_last", &self.param_last)
            .finish()
    }
}

/// `EdgePolygon3DRep` (`hxx:48-54`).
#[derive(Clone)]
pub struct EdgePolygon3DRep {
    pub parent_edge_id: EdgeId,
    pub polygon: Option<Arc<Polygon3D>>,
}

impl Default for EdgePolygon3DRep {
    fn default() -> Self {
        Self {
            parent_edge_id: EdgeId::invalid(),
            polygon: None,
        }
    }
}

impl std::fmt::Debug for EdgePolygon3DRep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EdgePolygon3DRep")
            .field("parent_edge_id", &self.parent_edge_id)
            .field("has_polygon", &self.polygon.is_some())
            .finish()
    }
}

/// `FaceSurfaceRep` (`hxx:86-92`).
#[derive(Clone)]
pub struct FaceSurfaceRep {
    pub parent_face_id: FaceId,
    pub surface: Option<Arc<dyn Surface>>,
}

impl Default for FaceSurfaceRep {
    fn default() -> Self {
        Self {
            parent_face_id: FaceId::invalid(),
            surface: None,
        }
    }
}

impl std::fmt::Debug for FaceSurfaceRep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FaceSurfaceRep")
            .field("parent_face_id", &self.parent_face_id)
            .field("has_surface", &self.surface.is_some())
            .finish()
    }
}

/// `CoEdgeCurve2DRep` (`hxx:57-65`).
#[derive(Clone)]
pub struct CoEdgeCurve2DRep {
    pub parent_coedge_id: CoEdgeId,
    pub curve: Option<Arc<dyn Curve2d>>,
    pub param_first: f64,
    pub param_last: f64,
}

impl Default for CoEdgeCurve2DRep {
    fn default() -> Self {
        Self {
            parent_coedge_id: CoEdgeId::invalid(),
            curve: None,
            param_first: 0.0,
            param_last: 0.0,
        }
    }
}

impl std::fmt::Debug for CoEdgeCurve2DRep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CoEdgeCurve2DRep")
            .field("parent_coedge_id", &self.parent_coedge_id)
            .field("has_curve", &self.curve.is_some())
            .field("param_first", &self.param_first)
            .field("param_last", &self.param_last)
            .finish()
    }
}

/// `CoEdgePolygon2DRep` (`hxx:68-74`).
#[derive(Clone)]
pub struct CoEdgePolygon2DRep {
    pub parent_coedge_id: CoEdgeId,
    pub polygon: Option<Arc<Polygon2D>>,
}

impl Default for CoEdgePolygon2DRep {
    fn default() -> Self {
        Self {
            parent_coedge_id: CoEdgeId::invalid(),
            polygon: None,
        }
    }
}

impl std::fmt::Debug for CoEdgePolygon2DRep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CoEdgePolygon2DRep")
            .field("parent_coedge_id", &self.parent_coedge_id)
            .field("has_polygon", &self.polygon.is_some())
            .finish()
    }
}

/// `CoEdgePolygonOnTriRep` (`hxx:77-83`).
#[derive(Clone)]
pub struct CoEdgePolygonOnTriRep {
    pub parent_coedge_id: CoEdgeId,
    pub polygon: Option<Arc<PolyPolygonOnTriangulation>>,
}

impl Default for CoEdgePolygonOnTriRep {
    fn default() -> Self {
        Self {
            parent_coedge_id: CoEdgeId::invalid(),
            polygon: None,
        }
    }
}

impl std::fmt::Debug for CoEdgePolygonOnTriRep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CoEdgePolygonOnTriRep")
            .field("parent_coedge_id", &self.parent_coedge_id)
            .field("has_polygon", &self.polygon.is_some())
            .finish()
    }
}

/// `FaceTriangulationRep` (`hxx:95-101`).
#[derive(Clone)]
pub struct FaceTriangulationRep {
    pub parent_face_id: FaceId,
    pub triangulation: Option<Arc<Triangulation>>,
}

impl Default for FaceTriangulationRep {
    fn default() -> Self {
        Self {
            parent_face_id: FaceId::invalid(),
            triangulation: None,
        }
    }
}

impl std::fmt::Debug for FaceTriangulationRep {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("FaceTriangulationRep")
            .field("parent_face_id", &self.parent_face_id)
            .field("has_triangulation", &self.triangulation.is_some())
            .finish()
    }
}
