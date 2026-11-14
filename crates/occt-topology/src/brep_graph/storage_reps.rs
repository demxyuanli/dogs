//! Geometry / mesh use-record bind helpers for BRepGraphInc_Storage.
//!
//! Source: BRepGraphInc_Storage Append*Rep / Bind* (Populate attach paths).

use std::sync::Arc;

use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use super::definition::{CoEdgeDef, FaceDef};
use super::node_id::NodeKind;
use super::relations::{OccurrenceRelations, VertexRelations};
use super::rep_id::{
    CoEdgeCurve2DRepId, CoEdgePolygon2DRepId, CoEdgePolygonOnTriRepId, EdgeCurve3DRepId,
    EdgePolygon3DRepId, FaceSurfaceRepId, FaceTriangulationRepId,
};
use super::representation::{
    CoEdgeCurve2DRep, CoEdgePolygon2DRep, CoEdgePolygonOnTriRep, EdgeCurve3DRep, EdgePolygon3DRep,
    FaceSurfaceRep, FaceTriangulationRep,
};
use super::storage::Storage;
use super::{CoEdgeId, EdgeId, FaceId, OccurrenceId, VertexId};

impl Storage {
    /// `AppendEdgeCurve3DRep` (`hxx:450`).
    pub fn append_edge_curve3d_rep(&mut self) -> EdgeCurve3DRepId {
        let id = EdgeCurve3DRepId::new(self.edge_curves3d.len() as u32);
        self.edge_curves3d.push(EdgeCurve3DRep::default());
        id
    }

    /// `AppendFaceSurfaceRep` (`hxx:468`).
    pub fn append_face_surface_rep(&mut self) -> FaceSurfaceRepId {
        let id = FaceSurfaceRepId::new(self.face_surfaces.len() as u32);
        self.face_surfaces.push(FaceSurfaceRep::default());
        id
    }

    pub fn nb_edge_curves3d(&self) -> u32 {
        self.edge_curves3d.len() as u32
    }

    pub fn nb_face_surfaces(&self) -> u32 {
        self.face_surfaces.len() as u32
    }

    pub fn edge_curve3d_rep(&self, id: EdgeCurve3DRepId) -> &EdgeCurve3DRep {
        &self.edge_curves3d[id.index as usize]
    }

    pub fn edge_curve3d_rep_mut(&mut self, id: EdgeCurve3DRepId) -> &mut EdgeCurve3DRep {
        &mut self.edge_curves3d[id.index as usize]
    }

    pub fn face_surface_rep(&self, id: FaceSurfaceRepId) -> &FaceSurfaceRep {
        &self.face_surfaces[id.index as usize]
    }

    pub fn face_surface_rep_mut(&mut self, id: FaceSurfaceRepId) -> &mut FaceSurfaceRep {
        &mut self.face_surfaces[id.index as usize]
    }

    /// Bind a 3D curve use onto an edge (`Populate.cxx:829-841`).
    pub fn bind_edge_curve3d(
        &mut self,
        edge_id: EdgeId,
        curve: Arc<dyn Curve>,
        param_first: f64,
        param_last: f64,
    ) -> EdgeCurve3DRepId {
        let rep_id = self.append_edge_curve3d_rep();
        {
            let use_rec = self.edge_curve3d_rep_mut(rep_id);
            use_rec.parent_edge_id = edge_id;
            use_rec.curve = Some(curve);
            use_rec.param_first = param_first;
            use_rec.param_last = param_last;
        }
        self.edge_mut(edge_id).curve3d_rep_id = rep_id;
        rep_id
    }

    /// Bind a surface use onto a face (`Populate.cxx:1259-1267`).
    pub fn bind_face_surface(
        &mut self,
        face_id: FaceId,
        surface: Arc<dyn Surface>,
    ) -> FaceSurfaceRepId {
        let rep_id = self.append_face_surface_rep();
        {
            let use_rec = self.face_surface_rep_mut(rep_id);
            use_rec.parent_face_id = face_id;
            use_rec.surface = Some(surface);
        }
        self.face_mut(face_id).surface_rep_id = rep_id;
        rep_id
    }

    /// `AppendEdgePolygon3DRep` (`hxx`).
    pub fn append_edge_polygon3d_rep(&mut self) -> EdgePolygon3DRepId {
        let id = EdgePolygon3DRepId::new(self.edge_polygons3d.len() as u32);
        self.edge_polygons3d.push(EdgePolygon3DRep::default());
        id
    }

    pub fn nb_edge_polygons3d(&self) -> u32 {
        self.edge_polygons3d.len() as u32
    }

    pub fn edge_polygon3d_rep(&self, id: EdgePolygon3DRepId) -> &EdgePolygon3DRep {
        &self.edge_polygons3d[id.index as usize]
    }

    pub fn edge_polygon3d_rep_mut(&mut self, id: EdgePolygon3DRepId) -> &mut EdgePolygon3DRep {
        &mut self.edge_polygons3d[id.index as usize]
    }

    /// Bind a 3D polygon use onto an edge (`Populate.cxx:860-868` / reuse `:811-819`).
    pub fn bind_edge_polygon3d(
        &mut self,
        edge_id: EdgeId,
        polygon: Arc<Polygon3D>,
    ) -> EdgePolygon3DRepId {
        let rep_id = self.append_edge_polygon3d_rep();
        {
            let use_rec = self.edge_polygon3d_rep_mut(rep_id);
            use_rec.parent_edge_id = edge_id;
            use_rec.polygon = Some(polygon);
        }
        self.edge_mut(edge_id).polygon3d_rep_id = rep_id;
        rep_id
    }

    /// `AppendFaceTriangulationRep`.
    pub fn append_face_triangulation_rep(&mut self) -> FaceTriangulationRepId {
        let id = FaceTriangulationRepId::new(self.face_triangulations.len() as u32);
        self.face_triangulations.push(FaceTriangulationRep::default());
        id
    }

    pub fn nb_face_triangulations(&self) -> u32 {
        self.face_triangulations.len() as u32
    }

    pub fn face_triangulation_rep(&self, id: FaceTriangulationRepId) -> &FaceTriangulationRep {
        &self.face_triangulations[id.index as usize]
    }

    pub fn face_triangulation_rep_mut(
        &mut self,
        id: FaceTriangulationRepId,
    ) -> &mut FaceTriangulationRep {
        &mut self.face_triangulations[id.index as usize]
    }

    /// Bind a triangulation use onto a face (`Populate.cxx:1270-1278`).
    pub fn bind_face_triangulation(
        &mut self,
        face_id: FaceId,
        triangulation: Arc<Triangulation>,
    ) -> FaceTriangulationRepId {
        let rep_id = self.append_face_triangulation_rep();
        {
            let use_rec = self.face_triangulation_rep_mut(rep_id);
            use_rec.parent_face_id = face_id;
            use_rec.triangulation = Some(triangulation);
        }
        self.face_mut(face_id).triangulation_rep_id = rep_id;
        rep_id
    }

    pub fn face_mut(&mut self, id: FaceId) -> &mut FaceDef {
        &mut self.faces[id.index as usize]
    }

    pub fn face(&self, id: FaceId) -> &FaceDef {
        &self.faces[id.index as usize]
    }

    pub fn coedge_mut(&mut self, id: CoEdgeId) -> &mut CoEdgeDef {
        &mut self.coedges[id.index as usize]
    }

    pub fn occurrence_relations(&self, id: OccurrenceId) -> &OccurrenceRelations {
        &self.occurrence_relations[id.index as usize]
    }

    pub fn vertex_relations(&self, id: VertexId) -> &VertexRelations {
        &self.vertex_relations[id.index as usize]
    }

    /// `AppendCoEdgeCurve2DRep`.
    pub fn append_coedge_curve2d_rep(&mut self) -> CoEdgeCurve2DRepId {
        let id = CoEdgeCurve2DRepId::new(self.coedge_curves2d.len() as u32);
        self.coedge_curves2d.push(CoEdgeCurve2DRep::default());
        id
    }

    pub fn nb_coedge_curves2d(&self) -> u32 {
        self.coedge_curves2d.len() as u32
    }

    pub fn coedge_curve2d_rep(&self, id: CoEdgeCurve2DRepId) -> &CoEdgeCurve2DRep {
        &self.coedge_curves2d[id.index as usize]
    }

    pub fn coedge_curve2d_rep_mut(&mut self, id: CoEdgeCurve2DRepId) -> &mut CoEdgeCurve2DRep {
        &mut self.coedge_curves2d[id.index as usize]
    }

    /// Bind a stored pcurve use onto a coedge (`appendFaceCoEdge` `cxx:916-929`).
    pub fn bind_coedge_curve2d(
        &mut self,
        coedge_id: CoEdgeId,
        curve: Arc<dyn Curve2d>,
        param_first: f64,
        param_last: f64,
    ) -> CoEdgeCurve2DRepId {
        let rep_id = self.append_coedge_curve2d_rep();
        {
            let use_rec = self.coedge_curve2d_rep_mut(rep_id);
            use_rec.parent_coedge_id = coedge_id;
            use_rec.curve = Some(curve);
            use_rec.param_first = param_first;
            use_rec.param_last = param_last;
        }
        self.coedge_mut(coedge_id).curve2d_rep_id = rep_id;
        rep_id
    }

    /// `AppendCoEdgePolygon2DRep`.
    pub fn append_coedge_polygon2d_rep(&mut self) -> CoEdgePolygon2DRepId {
        let id = CoEdgePolygon2DRepId::new(self.coedge_polygons2d.len() as u32);
        self.coedge_polygons2d.push(CoEdgePolygon2DRep::default());
        id
    }

    pub fn nb_coedge_polygons2d(&self) -> u32 {
        self.coedge_polygons2d.len() as u32
    }

    pub fn coedge_polygon2d_rep(&self, id: CoEdgePolygon2DRepId) -> &CoEdgePolygon2DRep {
        &self.coedge_polygons2d[id.index as usize]
    }

    pub fn coedge_polygon2d_rep_mut(
        &mut self,
        id: CoEdgePolygon2DRepId,
    ) -> &mut CoEdgePolygon2DRep {
        &mut self.coedge_polygons2d[id.index as usize]
    }

    /// Bind polygon-on-surface onto a coedge (`appendFaceCoEdge` `cxx:905-914`).
    pub fn bind_coedge_polygon2d(
        &mut self,
        coedge_id: CoEdgeId,
        polygon: Arc<Polygon2D>,
    ) -> CoEdgePolygon2DRepId {
        let rep_id = self.append_coedge_polygon2d_rep();
        {
            let use_rec = self.coedge_polygon2d_rep_mut(rep_id);
            use_rec.parent_coedge_id = coedge_id;
            use_rec.polygon = Some(polygon);
        }
        self.coedge_mut(coedge_id).polygon2d_rep_id = rep_id;
        rep_id
    }

    /// `AppendCoEdgePolygonOnTriRep`.
    pub fn append_coedge_polygon_on_tri_rep(&mut self) -> CoEdgePolygonOnTriRepId {
        let id = CoEdgePolygonOnTriRepId::new(self.coedge_polygons_on_tri.len() as u32);
        self.coedge_polygons_on_tri
            .push(CoEdgePolygonOnTriRep::default());
        id
    }

    pub fn nb_coedge_polygons_on_tri(&self) -> u32 {
        self.coedge_polygons_on_tri.len() as u32
    }

    pub fn coedge_polygon_on_tri_rep(
        &self,
        id: CoEdgePolygonOnTriRepId,
    ) -> &CoEdgePolygonOnTriRep {
        &self.coedge_polygons_on_tri[id.index as usize]
    }

    pub fn coedge_polygon_on_tri_rep_mut(
        &mut self,
        id: CoEdgePolygonOnTriRepId,
    ) -> &mut CoEdgePolygonOnTriRep {
        &mut self.coedge_polygons_on_tri[id.index as usize]
    }

    /// Bind polygon-on-triangulation onto a coedge (`appendFaceCoEdge` `cxx:931-940`).
    pub fn bind_coedge_polygon_on_tri(
        &mut self,
        coedge_id: CoEdgeId,
        polygon: Arc<PolyPolygonOnTriangulation>,
    ) -> CoEdgePolygonOnTriRepId {
        let rep_id = self.append_coedge_polygon_on_tri_rep();
        {
            let use_rec = self.coedge_polygon_on_tri_rep_mut(rep_id);
            use_rec.parent_coedge_id = coedge_id;
            use_rec.polygon = Some(polygon);
        }
        self.coedge_mut(coedge_id).polygon_on_tri_rep_id = rep_id;
        rep_id
    }

    /// `BRepGraph_Tool::CoEdge::HasPCurve` — Curve2DRep present with a curve.
    pub fn coedge_has_pcurve(&self, coedge_id: CoEdgeId) -> bool {
        if !coedge_id.is_valid_in(self.nb(NodeKind::CoEdge)) {
            return false;
        }
        let rep_id = self.coedge(coedge_id).curve2d_rep_id;
        if !rep_id.is_valid_in(self.nb_coedge_curves2d()) {
            return false;
        }
        self.coedge_curve2d_rep(rep_id).curve.is_some()
    }

}
