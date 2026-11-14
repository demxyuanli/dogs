//! `BRepGraph::MeshView` — Cache / Persistent / Effective / Poly mesh accessors.
//!
//! Source: `BRepGraph_MeshView.hxx` / `.cxx`. Editor cache writes and
//! `PromoteToPersistent` (`:492-659`) are live via `MeshViewMut`.

use std::sync::Arc;

use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};

use super::cache::CACHE_MESH_ID;
use super::cache_mesh::{CacheMesh, CoEdgeMeshEntry, EdgeMeshEntry, FaceMeshEntry};
use super::graph::BRepGraph;
use super::node_id::NodeKind;
use super::rep_id::RepKind;
use super::{CoEdgeId, EdgeId, FaceId};

/// `BRepGraph::MeshView` (`MeshView.hxx:41`).
pub struct MeshView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> MeshView<'a> {
    pub(crate) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    /// `Mesh().Cache()`.
    pub fn cache(&self) -> CacheView<'a> {
        CacheView {
            graph: self.graph,
        }
    }

    /// `Mesh().Persistent()`.
    pub fn persistent(&self) -> PersistentView<'a> {
        PersistentView {
            graph: self.graph,
        }
    }

    /// `Mesh().Effective()` — cache first, persistent fallback (`hxx:583-584`).
    pub fn effective(&self) -> EffectiveView<'a> {
        EffectiveView {
            graph: self.graph,
        }
    }

    /// `Mesh().Poly()`.
    pub fn poly(&self) -> PolyView<'a> {
        PolyView {
            graph: self.graph,
        }
    }
}

/// `MeshView::CacheView`.
pub struct CacheView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> CacheView<'a> {
    pub fn faces(&self) -> CacheFaceOps<'a> {
        CacheFaceOps {
            graph: self.graph,
        }
    }

    pub fn edges(&self) -> CacheEdgeOps<'a> {
        CacheEdgeOps {
            graph: self.graph,
        }
    }

    /// `Cache().CoEdges()` (`hxx:156`).
    pub fn coedges(&self) -> CacheCoEdgeOps<'a> {
        CacheCoEdgeOps {
            graph: self.graph,
        }
    }
}

pub struct CacheFaceOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> CacheFaceOps<'a> {
    /// `Cache().Faces().Has` (`MeshView.cxx:92-95`).
    pub fn has(&self, face: FaceId) -> bool {
        self.entry(face).is_some()
    }

    /// `Cache().Faces().Entry` (`MeshView.cxx:114-118`).
    pub fn entry(&self, face: FaceId) -> Option<&'a FaceMeshEntry> {
        self.graph
            .cache_mesh()
            .find_face_mesh(self.graph.storage(), face)
    }

    /// `Cache().Faces().Triangulation` (`MeshView.cxx:101-110`).
    pub fn triangulation(&self, face: FaceId) -> Option<&'a Arc<Triangulation>> {
        self.entry(face)
            .and_then(|e| e.triangulation.as_ref())
    }
}

pub struct CacheEdgeOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> CacheEdgeOps<'a> {
    pub fn has(&self, edge: EdgeId) -> bool {
        self.entry(edge)
            .map(|e| e.polygon3d.is_some())
            .unwrap_or(false)
    }

    /// `Cache().Edges().Entry` (`MeshView.cxx:147-151`).
    pub fn entry(&self, edge: EdgeId) -> Option<&'a EdgeMeshEntry> {
        self.graph
            .cache_mesh()
            .find_edge_mesh(self.graph.storage(), edge)
    }

    pub fn polygon3d(&self, edge: EdgeId) -> Option<&'a Arc<Polygon3D>> {
        self.entry(edge).and_then(|e| e.polygon3d.as_ref())
    }
}

/// `MeshView::CacheView::CoEdgeOps` (`hxx:111-147`, `cxx:157-185`).
pub struct CacheCoEdgeOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> CacheCoEdgeOps<'a> {
    /// `Cache().CoEdges().Has` (`MeshView.cxx:157-160`).
    pub fn has(&self, coedge: CoEdgeId) -> bool {
        self.graph
            .cache_mesh()
            .has_coedge_mesh(self.graph.storage(), coedge)
    }

    /// `Cache().CoEdges().FindPolygon2D` (`MeshView.cxx:164-168`).
    pub fn find_polygon2d(&self, coedge: CoEdgeId) -> Option<&'a CoEdgeMeshEntry> {
        self.graph
            .cache_mesh()
            .find_coedge_polygon2d_entry(self.graph.storage(), coedge)
    }

    /// `Cache().CoEdges().FindPolygonOnTri` (`MeshView.cxx:172-176`).
    pub fn find_polygon_on_tri(&self, coedge: CoEdgeId) -> Option<&'a CoEdgeMeshEntry> {
        self.graph
            .cache_mesh()
            .find_coedge_polygon_on_tri_entry(self.graph.storage(), coedge)
    }

    /// `Cache().CoEdges().FindRaw` (`MeshView.cxx:180-185`).
    pub fn find_raw(&self, coedge: CoEdgeId) -> Option<&'a CoEdgeMeshEntry> {
        self.graph.cache_mesh().find_coedge_entry_raw(coedge)
    }
}

/// `MeshView::PersistentView`.
pub struct PersistentView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> PersistentView<'a> {
    pub fn faces(&self) -> PersistentFaceOps<'a> {
        PersistentFaceOps {
            graph: self.graph,
        }
    }

    pub fn edges(&self) -> PersistentEdgeOps<'a> {
        PersistentEdgeOps {
            graph: self.graph,
        }
    }

    /// `Persistent().CoEdges()` (`hxx:293`).
    pub fn coedges(&self) -> PersistentCoEdgeOps<'a> {
        PersistentCoEdgeOps {
            graph: self.graph,
        }
    }
}

pub struct PersistentFaceOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> PersistentFaceOps<'a> {
    /// `Persistent().Faces().Has` (`MeshView.cxx:190-201`).
    pub fn has(&self, face: FaceId) -> bool {
        let storage = self.graph.storage();
        if !face.is_valid_in(storage.nb(NodeKind::Face))
            || storage.is_node_removed(face.to_node_id())
        {
            return false;
        }
        let rep_id = storage.faces[face.index as usize].triangulation_rep_id;
        rep_id.is_valid_in(storage.nb_face_triangulations())
            && !storage.is_rep_removed(RepKind::FaceTriangulation, rep_id.index)
    }

    /// `Persistent().Faces().Triangulation` (`MeshView.cxx:205-220`).
    pub fn triangulation(&self, face: FaceId) -> Option<&'a Arc<Triangulation>> {
        let storage = self.graph.storage();
        if !face.is_valid_in(storage.nb(NodeKind::Face))
            || storage.is_node_removed(face.to_node_id())
        {
            return None;
        }
        let rep_id = storage.faces[face.index as usize].triangulation_rep_id;
        if !rep_id.is_valid_in(storage.nb_face_triangulations())
            || storage.is_rep_removed(RepKind::FaceTriangulation, rep_id.index)
        {
            return None;
        }
        storage.face_triangulation_rep(rep_id).triangulation.as_ref()
    }
}

pub struct PersistentEdgeOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> PersistentEdgeOps<'a> {
    /// `Persistent().Edges().Has` (`MeshView.cxx:226-235`).
    pub fn has(&self, edge: EdgeId) -> bool {
        let storage = self.graph.storage();
        if !edge.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(edge.to_node_id())
        {
            return false;
        }
        let rep_id = storage.edge(edge).polygon3d_rep_id;
        rep_id.is_valid_in(storage.nb_edge_polygons3d())
            && !storage.is_rep_removed(RepKind::EdgePolygon3D, rep_id.index)
    }

    /// `Persistent().Edges().Polygon3D` (`MeshView.cxx:239-253`).
    pub fn polygon3d(&self, edge: EdgeId) -> Option<&'a Arc<Polygon3D>> {
        let storage = self.graph.storage();
        if !edge.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(edge.to_node_id())
        {
            return None;
        }
        let rep_id = storage.edge(edge).polygon3d_rep_id;
        if !rep_id.is_valid_in(storage.nb_edge_polygons3d())
            || storage.is_rep_removed(RepKind::EdgePolygon3D, rep_id.index)
        {
            return None;
        }
        storage.edge_polygon3d_rep(rep_id).polygon.as_ref()
    }

    /// `Persistent().Edges().HasPolygonOnTriangulation` (`MeshView.cxx:257-271`).
    pub fn has_polygon_on_triangulation(&self, edge: EdgeId, face: FaceId) -> bool {
        let coedge = super::tool::Edge::find_coedge_id_any(self.graph, edge, face);
        if !coedge.is_valid() {
            return false;
        }
        PersistentCoEdgeOps {
            graph: self.graph,
        }
        .has_polygon_on_triangulation(coedge)
    }

    /// `Persistent().Edges().PolygonOnTriangulation` (`MeshView.cxx:277-294`).
    pub fn polygon_on_triangulation(
        &self,
        edge: EdgeId,
        face: FaceId,
    ) -> Option<&'a Arc<PolyPolygonOnTriangulation>> {
        let coedge = super::tool::Edge::find_coedge_id_any(self.graph, edge, face);
        if !coedge.is_valid() {
            return None;
        }
        PersistentCoEdgeOps {
            graph: self.graph,
        }
        .polygon_on_triangulation(coedge)
    }
}

/// `MeshView::PersistentView::CoEdgeOps` (`hxx:244-290`, `cxx:300-361`).
pub struct PersistentCoEdgeOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> PersistentCoEdgeOps<'a> {
    /// `Persistent().CoEdges().Has` (`MeshView.cxx:300-309`) — polygon-2D only.
    pub fn has(&self, coedge: CoEdgeId) -> bool {
        let storage = self.graph.storage();
        if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return false;
        }
        let rep_id = storage.coedge(coedge).polygon2d_rep_id;
        rep_id.is_valid_in(storage.nb_coedge_polygons2d())
            && !storage.is_rep_removed(RepKind::CoEdgePolygon2D, rep_id.index)
    }

    /// `Persistent().CoEdges().PolygonOnSurface` (`MeshView.cxx:315-329`).
    pub fn polygon_on_surface(&self, coedge: CoEdgeId) -> Option<&'a Arc<Polygon2D>> {
        let storage = self.graph.storage();
        if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return None;
        }
        let rep_id = storage.coedge(coedge).polygon2d_rep_id;
        if !rep_id.is_valid_in(storage.nb_coedge_polygons2d())
            || storage.is_rep_removed(RepKind::CoEdgePolygon2D, rep_id.index)
        {
            return None;
        }
        storage.coedge_polygon2d_rep(rep_id).polygon.as_ref()
    }

    /// `Persistent().CoEdges().HasPolygonOnTriangulation` (`MeshView.cxx:333-343`).
    pub fn has_polygon_on_triangulation(&self, coedge: CoEdgeId) -> bool {
        let storage = self.graph.storage();
        if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return false;
        }
        let rep_id = storage.coedge(coedge).polygon_on_tri_rep_id;
        rep_id.is_valid_in(storage.nb_coedge_polygons_on_tri())
            && !storage.is_rep_removed(RepKind::CoEdgePolygonOnTri, rep_id.index)
    }

    /// `Persistent().CoEdges().PolygonOnTriangulation` (`MeshView.cxx:347-361`).
    pub fn polygon_on_triangulation(
        &self,
        coedge: CoEdgeId,
    ) -> Option<&'a Arc<PolyPolygonOnTriangulation>> {
        let storage = self.graph.storage();
        if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return None;
        }
        let rep_id = storage.coedge(coedge).polygon_on_tri_rep_id;
        if !rep_id.is_valid_in(storage.nb_coedge_polygons_on_tri())
            || storage.is_rep_removed(RepKind::CoEdgePolygonOnTri, rep_id.index)
        {
            return None;
        }
        storage.coedge_polygon_on_tri_rep(rep_id).polygon.as_ref()
    }
}

/// `MeshView::EffectiveView` (`hxx:308-426`, `cxx:367-486`).
pub struct EffectiveView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> EffectiveView<'a> {
    pub fn faces(&self) -> EffectiveFaceOps<'a> {
        EffectiveFaceOps {
            graph: self.graph,
        }
    }

    pub fn edges(&self) -> EffectiveEdgeOps<'a> {
        EffectiveEdgeOps {
            graph: self.graph,
        }
    }

    pub fn coedges(&self) -> EffectiveCoEdgeOps<'a> {
        EffectiveCoEdgeOps {
            graph: self.graph,
        }
    }
}

pub struct EffectiveFaceOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> EffectiveFaceOps<'a> {
    /// `Effective().Faces().Has` (`MeshView.cxx:367-372`).
    pub fn has(&self, face: FaceId) -> bool {
        self.graph
            .cache_mesh()
            .find_face_mesh(self.graph.storage(), face)
            .is_some()
            || PersistentFaceOps {
                graph: self.graph,
            }
            .has(face)
    }

    /// `Effective().Faces().Triangulation` (`MeshView.cxx:376-387`).
    pub fn triangulation(&self, face: FaceId) -> Option<&'a Arc<Triangulation>> {
        if let Some(tri) = self
            .graph
            .cache_mesh()
            .find_face_mesh(self.graph.storage(), face)
            .and_then(|e| e.triangulation.as_ref())
        {
            return Some(tri);
        }
        PersistentFaceOps {
            graph: self.graph,
        }
        .triangulation(face)
    }
}

pub struct EffectiveEdgeOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> EffectiveEdgeOps<'a> {
    /// `Effective().Edges().Has` (`MeshView.cxx:393-398`).
    pub fn has(&self, edge: EdgeId) -> bool {
        self.graph
            .cache_mesh()
            .find_edge_mesh(self.graph.storage(), edge)
            .is_some()
            || PersistentEdgeOps {
                graph: self.graph,
            }
            .has(edge)
    }

    /// `Effective().Edges().Polygon3D` (`MeshView.cxx:402-413`).
    pub fn polygon3d(&self, edge: EdgeId) -> Option<&'a Arc<Polygon3D>> {
        if let Some(poly) = self
            .graph
            .cache_mesh()
            .find_edge_mesh(self.graph.storage(), edge)
            .and_then(|e| e.polygon3d.as_ref())
        {
            return Some(poly);
        }
        PersistentEdgeOps {
            graph: self.graph,
        }
        .polygon3d(edge)
    }
}

pub struct EffectiveCoEdgeOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> EffectiveCoEdgeOps<'a> {
    /// `Effective().CoEdges().Has` (`MeshView.cxx:419-422`).
    pub fn has(&self, coedge: CoEdgeId) -> bool {
        self.has_polygon_on_surface(coedge) || self.has_polygon_on_triangulation(coedge)
    }

    /// `Effective().CoEdges().HasPolygonOnSurface` (`MeshView.cxx:426-437`).
    pub fn has_polygon_on_surface(&self, coedge: CoEdgeId) -> bool {
        if let Some(entry) = self
            .graph
            .cache_mesh()
            .find_coedge_polygon2d_entry(self.graph.storage(), coedge)
        {
            if entry.polygon2d.is_some() {
                return true;
            }
        }
        PersistentCoEdgeOps {
            graph: self.graph,
        }
        .has(coedge)
    }

    /// `Effective().CoEdges().PolygonOnSurface` (`MeshView.cxx:441-452`).
    pub fn polygon_on_surface(&self, coedge: CoEdgeId) -> Option<&'a Arc<Polygon2D>> {
        if let Some(poly) = self
            .graph
            .cache_mesh()
            .find_coedge_polygon2d_entry(self.graph.storage(), coedge)
            .and_then(|e| e.polygon2d.as_ref())
        {
            return Some(poly);
        }
        PersistentCoEdgeOps {
            graph: self.graph,
        }
        .polygon_on_surface(coedge)
    }

    /// `Effective().CoEdges().HasPolygonOnTriangulation` (`MeshView.cxx:456-467`).
    pub fn has_polygon_on_triangulation(&self, coedge: CoEdgeId) -> bool {
        if let Some(entry) = self
            .graph
            .cache_mesh()
            .find_coedge_polygon_on_tri_entry(self.graph.storage(), coedge)
        {
            if !entry.polygons_on_tri.is_empty() {
                return true;
            }
        }
        PersistentCoEdgeOps {
            graph: self.graph,
        }
        .has_polygon_on_triangulation(coedge)
    }

    /// `Effective().CoEdges().PolygonOnTriangulation` (`MeshView.cxx:471-486`).
    pub fn polygon_on_triangulation(
        &self,
        coedge: CoEdgeId,
    ) -> Option<&'a Arc<PolyPolygonOnTriangulation>> {
        if let Some(poly) = self
            .graph
            .cache_mesh()
            .find_coedge_polygon_on_tri_entry(self.graph.storage(), coedge)
            .and_then(|e| e.polygons_on_tri.first())
        {
            return Some(poly);
        }
        PersistentCoEdgeOps {
            graph: self.graph,
        }
        .polygon_on_triangulation(coedge)
    }
}

/// `MeshView::PolyOps` count queries (`hxx:545-575`, `cxx:34-86`).
pub struct PolyView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> PolyView<'a> {
    /// `Poly().NbFaceTriangulations` (`cxx:34-37`).
    pub fn nb_face_triangulations(&self) -> u32 {
        self.graph.storage().nb_face_triangulations()
    }

    /// `Poly().NbEdgePolygons3D` (`cxx:41-44`).
    pub fn nb_edge_polygons3d(&self) -> u32 {
        self.graph.storage().nb_edge_polygons3d()
    }

    /// `Poly().NbCoEdgePolygons2D` (`cxx:48-51`).
    pub fn nb_coedge_polygons2d(&self) -> u32 {
        self.graph.storage().nb_coedge_polygons2d()
    }

    /// `Poly().NbCoEdgePolygonsOnTri` (`cxx:55-58`).
    pub fn nb_coedge_polygons_on_tri(&self) -> u32 {
        self.graph.storage().nb_coedge_polygons_on_tri()
    }

    /// `Poly().NbActiveTriangulations` (`cxx:62-65`).
    pub fn nb_active_triangulations(&self) -> u32 {
        self.graph.storage().nb_active_face_triangulations()
    }

    /// `Poly().NbActivePolygons3D` (`cxx:69-72`).
    pub fn nb_active_polygons3d(&self) -> u32 {
        self.graph.storage().nb_active_edge_polygons3d()
    }

    /// `Poly().NbActivePolygons2D` (`cxx:76-79`).
    pub fn nb_active_polygons2d(&self) -> u32 {
        self.graph.storage().nb_active_coedge_polygons2d()
    }

    /// `Poly().NbActivePolygonsOnTri` (`cxx:83-86`).
    pub fn nb_active_polygons_on_tri(&self) -> u32 {
        self.graph.storage().nb_active_coedge_polygons_on_tri()
    }
}

/// Mutable mesh accessors for cache writes (`MeshView::EditorView`, `cxx:492-659`).
pub struct MeshViewMut<'a> {
    graph: &'a mut BRepGraph,
}

impl<'a> MeshViewMut<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    pub fn cache_mesh_mut(&mut self) -> &mut CacheMesh {
        self.graph.cache_mesh_mut()
    }

    /// `Mesh().Editor().Faces()`.
    pub fn faces(&mut self) -> MeshEditorFaceOps<'_> {
        MeshEditorFaceOps {
            graph: self.graph,
        }
    }

    /// `Mesh().Editor().Edges()`.
    pub fn edges(&mut self) -> MeshEditorEdgeOps<'_> {
        MeshEditorEdgeOps {
            graph: self.graph,
        }
    }

    /// `Mesh().Editor().CoEdges()`.
    pub fn coedges(&mut self) -> MeshEditorCoEdgeOps<'_> {
        MeshEditorCoEdgeOps {
            graph: self.graph,
        }
    }

    /// `Mesh().Editor().PromoteToPersistent` (`cxx:594-659`).
    pub fn promote_to_persistent(&mut self) {
        let nb_faces = self.graph.storage().nb(NodeKind::Face);
        let mut face_tris: Vec<(FaceId, Arc<Triangulation>)> = Vec::new();
        for i in 0..nb_faces {
            let face_id = FaceId::new(i);
            if self.graph.storage().is_node_removed(face_id.to_node_id()) {
                continue;
            }
            if let Some(tri) = self
                .graph
                .cache_mesh()
                .find_face_mesh(self.graph.storage(), face_id)
                .and_then(|e| e.triangulation.clone())
            {
                face_tris.push((face_id, tri));
            }
        }

        let nb_edges = self.graph.storage().nb(NodeKind::Edge);
        let mut edge_polys: Vec<(EdgeId, Arc<Polygon3D>)> = Vec::new();
        for i in 0..nb_edges {
            let edge_id = EdgeId::new(i);
            if self.graph.storage().is_node_removed(edge_id.to_node_id()) {
                continue;
            }
            if let Some(poly) = self
                .graph
                .cache_mesh()
                .find_edge_mesh(self.graph.storage(), edge_id)
                .and_then(|e| e.polygon3d.clone())
            {
                edge_polys.push((edge_id, poly));
            }
        }

        let nb_coedges = self.graph.storage().nb(NodeKind::CoEdge);
        let mut coedge_poly2d: Vec<(CoEdgeId, Arc<Polygon2D>)> = Vec::new();
        let mut coedge_on_tri: Vec<(CoEdgeId, Arc<PolyPolygonOnTriangulation>)> = Vec::new();
        for i in 0..nb_coedges {
            let coedge_id = CoEdgeId::new(i);
            if self.graph.storage().is_node_removed(coedge_id.to_node_id()) {
                continue;
            }
            if let Some(entry) = self.graph.cache_mesh().find_coedge_entry_raw(coedge_id) {
                if let Some(poly2d) = entry.polygon2d.clone() {
                    coedge_poly2d.push((coedge_id, poly2d));
                }
                if let Some(poly) = entry.polygons_on_tri.first().cloned() {
                    coedge_on_tri.push((coedge_id, poly));
                }
            }
        }

        for (face_id, tri) in face_tris {
            self.graph
                .editor_gen()
                .faces()
                .set_persistent_triangulation(face_id, Some(tri));
        }
        for (edge_id, poly) in edge_polys {
            self.graph
                .editor_gen()
                .edges()
                .set_persistent_polygon3d(edge_id, Some(poly));
        }
        for (coedge_id, poly2d) in coedge_poly2d {
            self.graph
                .editor_gen()
                .coedges()
                .set_persistent_polygon2d(coedge_id, Some(poly2d));
        }
        for (coedge_id, poly) in coedge_on_tri {
            self.graph
                .editor_gen()
                .coedges()
                .set_persistent_polygon_on_tri(coedge_id, Some(poly));
        }
    }
}

/// `MeshView::EditorView::FaceOps` (`cxx:492-521`).
pub struct MeshEditorFaceOps<'a> {
    graph: &'a mut BRepGraph,
}

impl MeshEditorFaceOps<'_> {
    /// `SetCachedTriangulation` (`cxx:492-506`).
    pub fn set_cached_triangulation(
        &mut self,
        face: FaceId,
        triangulation: Option<Arc<Triangulation>>,
    ) {
        if !face.is_valid_in(self.graph.storage.nb(NodeKind::Face)) {
            return;
        }
        let graph = &mut *self.graph;
        let BRepGraph {
            storage,
            cache_registry,
            ..
        } = graph;
        let cache = cache_registry
            .find_mut::<CacheMesh>(CACHE_MESH_ID)
            .expect("CacheMesh ensured");
        cache.set_cached_face_triangulation(storage, face, triangulation);
        cache.bump_face_mesh_generation(face);
    }

    /// `Clear` (`cxx:510-521`).
    pub fn clear(&mut self, face: FaceId) {
        let graph = &mut *self.graph;
        let BRepGraph {
            storage,
            cache_registry,
            ..
        } = graph;
        let cache = cache_registry
            .find_mut::<CacheMesh>(CACHE_MESH_ID)
            .expect("CacheMesh ensured");
        cache.clear_cached_face_representation(storage, face);
        cache.bump_face_mesh_generation(face);
    }
}

/// `MeshView::EditorView::EdgeOps` (`cxx:527-547`).
pub struct MeshEditorEdgeOps<'a> {
    graph: &'a mut BRepGraph,
}

impl MeshEditorEdgeOps<'_> {
    /// `SetCachedPolygon3D` (`cxx:527-540`).
    pub fn set_cached_polygon3d(&mut self, edge: EdgeId, polygon: Option<Arc<Polygon3D>>) {
        if !edge.is_valid_in(self.graph.storage.nb(NodeKind::Edge)) {
            return;
        }
        let graph = &mut *self.graph;
        let BRepGraph {
            storage,
            cache_registry,
            ..
        } = graph;
        let cache = cache_registry
            .find_mut::<CacheMesh>(CACHE_MESH_ID)
            .expect("CacheMesh ensured");
        cache.set_cached_edge_polygon3d(storage, edge, polygon);
    }

    /// `Clear` (`cxx:544-547`).
    pub fn clear(&mut self, edge: EdgeId) {
        self.graph.cache_mesh_mut().clear_edge_mesh(edge);
    }
}

/// `MeshView::EditorView::CoEdgeOps` (`cxx:553-590`).
pub struct MeshEditorCoEdgeOps<'a> {
    graph: &'a mut BRepGraph,
}

impl MeshEditorCoEdgeOps<'_> {
    /// `AppendCachedPolygonOnTri` (`cxx:553-566`).
    pub fn append_cached_polygon_on_tri(
        &mut self,
        coedge: CoEdgeId,
        polygon: Arc<PolyPolygonOnTriangulation>,
    ) {
        if !coedge.is_valid_in(self.graph.storage.nb(NodeKind::CoEdge)) {
            return;
        }
        let graph = &mut *self.graph;
        let BRepGraph {
            storage,
            cache_registry,
            ..
        } = graph;
        let cache = cache_registry
            .find_mut::<CacheMesh>(CACHE_MESH_ID)
            .expect("CacheMesh ensured");
        cache.append_cached_coedge_polygon_on_tri(storage, coedge, polygon);
    }

    /// `SetCachedPolygon2D` (`cxx:570-583`).
    pub fn set_cached_polygon2d(&mut self, coedge: CoEdgeId, polygon: Option<Arc<Polygon2D>>) {
        if !coedge.is_valid_in(self.graph.storage.nb(NodeKind::CoEdge)) {
            return;
        }
        let graph = &mut *self.graph;
        let BRepGraph {
            storage,
            cache_registry,
            ..
        } = graph;
        let cache = cache_registry
            .find_mut::<CacheMesh>(CACHE_MESH_ID)
            .expect("CacheMesh ensured");
        cache.set_cached_coedge_polygon2d(storage, coedge, polygon);
    }

    /// `Clear` (`cxx:587-590`).
    pub fn clear(&mut self, coedge: CoEdgeId) {
        self.graph.cache_mesh_mut().clear_coedge_mesh(coedge);
    }
}
