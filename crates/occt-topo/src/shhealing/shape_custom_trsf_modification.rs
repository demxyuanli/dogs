//! `ShapeCustom_TrsfModification` (`ShapeCustom_TrsfModification.cxx:35-99`).
//!
//! Complements [`TrsfModification`] so tolerances use the raw TShape values
//! (`BRep_TFace` / `BRep_TEdge` / `BRep_TVertex`) rather than
//! `BRep_Tool::Tolerance` (which clamps below `Precision::Confusion`).

use std::sync::Arc;

use occt_core::gp::GpTrsf;
use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::poly::{PolyPolygonOnTriangulation, Polygon3D, Triangulation};
use occt_geom2d::curve::Curve2d;

use crate::brep_tools_modifier::{
    Modification, NewCurveInfo, NewParameterInfo, NewPointInfo, NewSurfaceInfo, TrsfModification,
};
use crate::shape::{Edge, Face, TopoShape, Vertex};
use crate::tgeometry::GeometryRegistry;

/// `ShapeCustom_TrsfModification`.
#[derive(Clone)]
pub struct ShapeCustomTrsfModification {
    inner: TrsfModification,
}

impl ShapeCustomTrsfModification {
    /// `ShapeCustom_TrsfModification(const gp_Trsf& T)` (`cxx:35-38`).
    pub fn new(trsf: GpTrsf) -> Self {
        Self {
            inner: TrsfModification::new(trsf),
        }
    }

    /// `Trsf()` from the base class.
    pub fn trsf(&self) -> &GpTrsf {
        self.inner.trsf()
    }

    /// Raw TShape tolerance * `|ScaleFactor|` (`cxx:50`, `:62`, `:71`, `:85`, `:97`).
    fn scaled_raw(&self, raw_tol: f64) -> f64 {
        raw_tol * self.inner.trsf().scale_factor().abs()
    }
}

impl Modification for ShapeCustomTrsfModification {
    /// `NewSurface` (`cxx:42-52`): base then overwrite Tol from `BRep_TFace`.
    fn new_surface(&self, f: &TopoShape) -> Option<NewSurfaceInfo> {
        let mut info = self.inner.new_surface(f)?;
        let face = Face::wrap(f.clone())?;
        let raw = GeometryRegistry::global().face_tolerance(&face.0);
        info.tolerance = self.scaled_raw(raw);
        Some(info)
    }

    fn new_triangulation(&self, f: &TopoShape) -> Option<Arc<Triangulation>> {
        self.inner.new_triangulation(f)
    }

    /// `NewCurve` (`cxx:56-64`): base then overwrite Tol from `BRep_TEdge`.
    fn new_curve(&self, e: &TopoShape) -> Option<NewCurveInfo> {
        let mut info = self.inner.new_curve(e)?;
        let edge = Edge::wrap(e.clone())?;
        let raw = GeometryRegistry::global().edge_tolerance(&edge.0);
        info.tolerance = self.scaled_raw(raw);
        Some(info)
    }

    fn new_polygon(&self, e: &TopoShape) -> Option<Arc<Polygon3D>> {
        self.inner.new_polygon(e)
    }

    fn new_polygon_on_triangulation(
        &self,
        e: &TopoShape,
        f: &TopoShape,
    ) -> Option<Arc<PolyPolygonOnTriangulation>> {
        self.inner.new_polygon_on_triangulation(e, f)
    }

    /// `NewPoint` (`cxx:68-73`): base then overwrite Tol from `BRep_TVertex`.
    fn new_point(&self, v: &TopoShape) -> Option<NewPointInfo> {
        let mut info = self.inner.new_point(v)?;
        let vertex = Vertex::wrap(v.clone())?;
        let raw = GeometryRegistry::global().vertex_tolerance(&vertex.0);
        info.tolerance = self.scaled_raw(raw);
        Some(info)
    }

    /// `NewCurve2d` (`cxx:77-87`): Tol rewrite is unused by `BRepTools_Modifier`
    /// (same as the ported `Modification` trait); forward the base curve.
    fn new_curve2d(
        &self,
        e: &TopoShape,
        f: &TopoShape,
        new_e: &TopoShape,
        new_f: &TopoShape,
    ) -> Option<Arc<dyn Curve2d>> {
        self.inner.new_curve2d(e, f, new_e, new_f)
    }

    /// `NewParameter` (`cxx:91-99`): base then overwrite Tol from `BRep_TVertex`.
    fn new_parameter(&self, v: &TopoShape, e: &TopoShape) -> Option<NewParameterInfo> {
        let mut info = self.inner.new_parameter(v, e)?;
        let vertex = Vertex::wrap(v.clone())?;
        let raw = GeometryRegistry::global().vertex_tolerance(&vertex.0);
        info.tolerance = self.scaled_raw(raw);
        Some(info)
    }

    fn continuity(
        &self,
        e: &TopoShape,
        f1: &TopoShape,
        f2: &TopoShape,
        new_e: &TopoShape,
        new_f1: &TopoShape,
        new_f2: &TopoShape,
    ) -> GeomAbsShape {
        self.inner.continuity(e, f1, f2, new_e, new_f1, new_f2)
    }
}
