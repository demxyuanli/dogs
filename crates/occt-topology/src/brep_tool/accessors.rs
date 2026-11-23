use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::poly::Triangulation;
use occt_core::toploc::TopLocLocation;
use occt_geom::{Curve, Surface};

use crate::abs::ShapeType;
use crate::shape::{Edge, Face, TopoShape, Vertex};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::explorer_shapes;

use super::helpers::clamp_to_confusion;
use super::BRepTool;

impl BRepTool {
    /// The location of a vertex (from `BRep_TVertex`), or the origin when
    /// the vertex has no registered geometry.
    pub fn vertex_point(v: &Vertex) -> GpPnt {
        GeometryRegistry::global().vertex_point(&v.0)
    }

    /// `BRep_Tool::Triangulation(theFace, theLocation, NONE)`
    /// (`BRep_Tool.cxx:111-119`): the face's active triangulation, if any.
    ///
    /// OCCT also returns the face location through the out parameter
    /// (`cxx:116`); the port's face location lives on the `TopoShape`, and no
    /// caller of this accessor needs it, so only the triangulation is returned.
    ///
    /// UNPORTED: the `Poly_MeshPurpose` argument (`cxx:115`) — see
    /// [`crate::tshape::TShape::face_triangulation`].
    pub fn face_triangulation(face: &Face) -> Option<Arc<Triangulation>> {
        let ts = face.0.tshape.read().unwrap();
        ts.face_triangulation().cloned()
    }

    /// `BRep_Tool::Triangulations(theFace, theLocation)`
    /// (`BRep_Tool.cxx:123-130`): every triangulation attached to the face.
    pub fn face_triangulations(face: &Face) -> Vec<Arc<Triangulation>> {
        let ts = face.0.tshape.read().unwrap();
        ts.face_triangulations().to_vec()
    }

    /// `BRep_Tool::Polygon3D(theEdge, theLocation)` (`BRep_Tool.cxx:306-325`):
    /// the polygon of a polygon-backed edge. `None` for an edge that carries
    /// only a curve. Location out-arg is ignored here; use
    /// [`Self::edge_polygon3d_with_location`].
    pub fn edge_polygon3d(edge: &Edge) -> Option<Arc<occt_core::poly::Polygon3D>> {
        Self::edge_polygon3d_with_location(edge).map(|(p, _)| p)
    }

    /// `BRep_Tool::Polygon3D(E, L)` with `L = E.Location() * GC->Location()`
    /// (`cxx:318`).
    pub fn edge_polygon3d_with_location(
        edge: &Edge,
    ) -> Option<(Arc<occt_core::poly::Polygon3D>, TopLocLocation)> {
        let ts = edge.0.tshape.read().unwrap();
        let core = ts.edge_core()?;
        let poly = core.polygon3d.clone()?;
        let loc = edge.0.location().multiplied(&core.polygon3d_location);
        Some((poly, loc))
    }

    /// `BRep_Tool::PolygonOnTriangulation(E, T, L)` (`BRep_Tool.cxx:721-751`):
    /// matches `IsPolygonOnTriangulation(T, L.Predivided(E.Location()))`.
    /// `reversed` is `Eisreversed` (`cxx:727`); closed-triangulation
    /// representations answer `PolygonOnTriangulation2` when reversed
    /// (`cxx:738-745`).
    pub fn polygon_on_triangulation(
        edge: &Edge,
        tri: &Arc<occt_core::poly::Triangulation>,
        location: &TopLocLocation,
        reversed: bool,
    ) -> Option<Arc<occt_core::poly::PolyPolygonOnTriangulation>> {
        let relative = location.predivided(edge.0.location());
        let ts = edge.0.tshape.read().unwrap();
        let core = ts.edge_core()?;
        let repr = core
            .polygons_on_triangulation
            .iter()
            .find(|r| r.matches(tri, &relative))?;
        if reversed {
            if let Some(p2) = &repr.polygon2 {
                return Some(p2.clone());
            }
        }
        Some(repr.polygon.clone())
    }

    /// `BRep_Tool::PolygonOnSurface(E, F)` (`BRep_Tool.cxx:585-598`).
    ///
    /// When the face is REVERSED the edge is locally reversed before lookup
    /// (`cxx:590-592`), which selects `Polygon2` on a closed-surface
    /// representation (`cxx:626-629`). Absolute surface location is the face
    /// location (`Surface(F, l)`).
    pub fn polygon_on_surface(
        edge: &Edge,
        face: &Face,
    ) -> Option<Arc<occt_core::poly::Polygon2D>> {
        let surface = Self::face_surface(face)?;
        let mut local = edge.clone();
        if face.orientation() == crate::abs::Orientation::Reversed {
            local.0.reverse();
        }
        let relative = face.0.location().predivided(local.0.location());
        let reversed = local.orientation() == crate::abs::Orientation::Reversed;
        let ts = local.0.tshape.read().unwrap();
        let core = ts.edge_core()?;
        let repr = core
            .polygons_on_surface
            .iter()
            .find(|r| r.matches(&surface, &relative))?;
        if reversed {
            if let Some(p2) = &repr.polygon2 {
                return Some(p2.clone());
            }
        }
        Some(repr.polygon.clone())
    }

    /// Every polygon-on-triangulation representation in
    /// `BRep_TEdge::Curves()` order. This is the representation-level access
    /// used by `BRepCheck_Edge::CheckPolygonOnTriangulation`
    /// (`BRepCheck_Edge.cxx:711-839`), which must inspect both the polygon and
    /// its owning triangulation rather than perform a keyed lookup.
    pub fn edge_polygons_on_triangulation(
        edge: &Edge,
    ) -> Vec<crate::tshape::PolygonOnTriangulationRepr> {
        let ts = edge.0.tshape.read().unwrap();
        ts.edge_core()
            .map(|core| core.polygons_on_triangulation.clone())
            .unwrap_or_default()
    }

    /// Version of Tolerance with a minimal value -- a port of
    /// `BRep_Tool::Tolerance(Vertex)` (`BRep_Tool.cxx:1314-1332`):
    ///
    /// ```text
    /// double p = aTVert->Tolerance();      // BRep_TVertex::Tolerance()
    /// constexpr double pMin = Precision::Confusion();
    /// if (p > pMin) return p; else return pMin;
    /// ```
    ///
    /// The clamp is load bearing: a `BRep_TVertex` starts at `RealEpsilon()`
    /// (`BRep_TVertex.cxx:27`), so the raw value is below `Confusion` and the
    /// clamp is what makes `BRep_Tool::Tolerance` answer `Confusion` for an
    /// untouched vertex. `BRepTools_WireExplorer::Init`
    /// (`BRepTools_WireExplorer.cxx:148-164`) treats a wire whose vertex *and*
    /// edge tolerances are all below `Confusion` as empty, which can only
    /// happen through the raw `BRep_TVertex` accessor, never through this one.
    pub fn vertex_tolerance(v: &Vertex) -> f64 {
        clamp_to_confusion(GeometryRegistry::global().vertex_tolerance(&v.0))
    }

    /// The curve underlying an edge (`Handle(Geom_Curve)`), if registered.
    pub fn edge_curve(e: &Edge) -> Option<Arc<dyn Curve>> {
        GeometryRegistry::global().edge_curve(&e.0)
    }

    /// `BRep_Tool::Curve(E, L, First, Last)` (`cxx:206-230`) with absolute
    /// `L = E.Location() * GC->Location()`.
    pub fn edge_curve_with_location(
        e: &Edge,
    ) -> Option<(Arc<dyn Curve>, TopLocLocation)> {
        GeometryRegistry::global().edge_curve_with_location(&e.0)
    }

    /// Parameter range of an edge. Unregistered edges report the unbounded
    /// range `(-inf, +inf)`.
    pub fn edge_parameters(e: &Edge) -> (f64, f64) {
        GeometryRegistry::global().edge_parameters(&e.0)
    }

    /// Edge tolerance -- `BRep_Tool::Tolerance(Edge)` (`BRep_Tool.cxx:881-894`),
    /// which returns `BRep_TEdge::Tolerance()` raised to `Precision::Confusion()`
    /// when the stored value is below it.
    pub fn edge_tolerance(e: &Edge) -> f64 {
        clamp_to_confusion(GeometryRegistry::global().edge_tolerance(&e.0))
    }

    /// The surface underlying a face (`Handle(Geom_Surface)`), if registered.
    pub fn face_surface(f: &Face) -> Option<Arc<dyn Surface>> {
        GeometryRegistry::global().face_surface(&f.0)
    }

    /// `BRep_TFace::Location()` — surface location relative to the face shape.
    pub fn face_surface_location(f: &Face) -> TopLocLocation {
        GeometryRegistry::global().face_surface_location(&f.0)
    }

    /// Face tolerance -- `BRep_Tool::Tolerance(Face)` (`BRep_Tool.cxx:137-150`),
    /// `BRep_TFace::Tolerance()` raised to `Precision::Confusion()`.
    pub fn face_tolerance(f: &Face) -> f64 {
        clamp_to_confusion(GeometryRegistry::global().face_tolerance(&f.0))
    }

    /// `BRep_Tool::MaxTolerance(theShape, theSubShape)`
    /// (`BRep_Tool.cxx:1792-1824`): the maximum `Tolerance` over every sub-shape
    /// of `sub_shape` found by a `TopExp_Explorer`. Any other type answers the
    /// initial `0.0`, exactly as the reference's unhandled branches do.
    pub fn max_tolerance(shape: &TopoShape, sub_shape: ShapeType) -> f64 {
        let mut tol: f64 = 0.0;
        match sub_shape {
            // `cxx:1798-1805`.
            ShapeType::Face => {
                for s in explorer_shapes(shape, ShapeType::Face) {
                    if let Some(f) = Face::wrap(s) {
                        tol = tol.max(Self::face_tolerance(&f));
                    }
                }
            }
            // `cxx:1806-1813`.
            ShapeType::Edge => {
                for s in explorer_shapes(shape, ShapeType::Edge) {
                    if let Some(e) = Edge::wrap(s) {
                        tol = tol.max(Self::edge_tolerance(&e));
                    }
                }
            }
            // `cxx:1814-1821`.
            ShapeType::Vertex => {
                for s in explorer_shapes(shape, ShapeType::Vertex) {
                    if let Some(v) = Vertex::wrap(s) {
                        tol = tol.max(Self::vertex_tolerance(&v));
                    }
                }
            }
            _ => {}
        }
        tol
    }
}
