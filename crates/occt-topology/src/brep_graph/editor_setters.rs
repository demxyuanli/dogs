//! Owner-scoped geometry / scalar setters (`BRepGraph_EditorView_Setters.cxx`).
//!
//! Source: Edge/CoEdge/Face Use-based API (`:1067-1403`) plus VertexOps /
//! SetTolerance / SetParamRange / SetOrientation (`:156-390`, `:434-449`).
//! Structural SetRef* live in `editor_refs.rs`. MutGuard factories live here;
//! Mut overload Set* live in `editor_mut_setters.rs`.

use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::poly::{Polygon2D, Polygon3D, PolyPolygonOnTriangulation, Triangulation};
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use super::graph::BRepGraph;
use super::node_id::NodeKind;
use super::parity_orientation::ParityOrientation;
use super::rep_id::{CoEdgeCurve2DRepId, RepKind};
use super::{CoEdgeId, EdgeId, FaceId, VertexId};

/// `EditorView::EdgeOps` geometry setters.
pub struct EdgeOps<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> EdgeOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `EdgeOps::Mut` (`EditorView_Mut.cxx:272-283`).
    pub fn mut_edge(self, edge_id: EdgeId) -> Option<super::mut_guard::NodeMutGuard<'a>> {
        super::mut_guard::NodeMutGuard::acquire(self.graph, edge_id.to_node_id())
    }

    /// `SetCurve` (`cxx:1067-1105`).
    pub fn set_curve(
        &mut self,
        edge_id: EdgeId,
        curve: Option<Arc<dyn Curve>>,
        first: f64,
        last: f64,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
            return;
        }
        match curve {
            Some(curve) => {
                let rep_id = storage.edge(edge_id).curve3d_rep_id;
                if rep_id.is_valid_in(storage.nb_edge_curves3d()) {
                    storage.clear_rep_removed(RepKind::EdgeCurve3D, rep_id.index);
                    let use_rec = storage.edge_curve3d_rep_mut(rep_id);
                    use_rec.parent_edge_id = edge_id;
                    use_rec.curve = Some(curve);
                    use_rec.param_first = first;
                    use_rec.param_last = last;
                } else {
                    storage.bind_edge_curve3d(edge_id, curve, first, last);
                }
            }
            None => {
                let rid = storage.edge(edge_id).curve3d_rep_id;
                if rid.is_valid() {
                    storage.mark_rep_removed(RepKind::EdgeCurve3D, rid.index);
                }
            }
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
    }

    /// `ClearCurve` (`cxx:1109-1117`).
    pub fn clear_curve(&mut self, edge_id: EdgeId) {
        self.set_curve(edge_id, None, 0.0, 0.0);
    }

    /// `SetPersistentPolygon3D` (`cxx:1122-1155`).
    pub fn set_persistent_polygon3d(
        &mut self,
        edge_id: EdgeId,
        polygon: Option<Arc<Polygon3D>>,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
            return;
        }
        match polygon {
            Some(polygon) => {
                let rep_id = storage.edge(edge_id).polygon3d_rep_id;
                if rep_id.is_valid_in(storage.nb_edge_polygons3d()) {
                    storage.clear_rep_removed(RepKind::EdgePolygon3D, rep_id.index);
                    let use_rec = storage.edge_polygon3d_rep_mut(rep_id);
                    use_rec.parent_edge_id = edge_id;
                    use_rec.polygon = Some(polygon);
                } else {
                    storage.bind_edge_polygon3d(edge_id, polygon);
                }
            }
            None => {
                let rid = storage.edge(edge_id).polygon3d_rep_id;
                if rid.is_valid() {
                    storage.mark_rep_removed(RepKind::EdgePolygon3D, rid.index);
                }
            }
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
    }

    /// `ClearPersistentPolygon3D` (`cxx:1159-1167`).
    pub fn clear_persistent_polygon3d(&mut self, edge_id: EdgeId) {
        self.set_persistent_polygon3d(edge_id, None);
    }

    /// `SetTolerance` (`cxx:174-180`).
    pub fn set_tolerance(&mut self, edge_id: EdgeId, tolerance: f64) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
            return;
        }
        storage.edge_mut(edge_id).tolerance = tolerance;
        BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
    }

    /// `SetParamRange` (`cxx:304-318`).
    pub fn set_param_range(&mut self, edge_id: EdgeId, first: f64, last: f64) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
            return;
        }
        let rep_id = storage.edge(edge_id).curve3d_rep_id;
        if rep_id.is_valid_in(storage.nb_edge_curves3d()) {
            let use_rec = storage.edge_curve3d_rep_mut(rep_id);
            use_rec.param_first = first;
            use_rec.param_last = last;
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
    }
}

/// `EditorView::CoEdgeOps` geometry setters.
pub struct CoEdgeOps<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> CoEdgeOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `CoEdgeOps::Mut` (`EditorView_Mut.cxx:377+`).
    pub fn mut_coedge(self, coedge_id: CoEdgeId) -> Option<super::mut_guard::NodeMutGuard<'a>> {
        super::mut_guard::NodeMutGuard::acquire(self.graph, coedge_id.to_node_id())
    }

    /// `SetPCurve` (`cxx:1174-1212`).
    pub fn set_pcurve(
        &mut self,
        coedge_id: CoEdgeId,
        curve: Option<Arc<dyn Curve2d>>,
        first: f64,
        last: f64,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return;
        }
        match curve {
            Some(curve) => {
                let rep_id = storage.coedge(coedge_id).curve2d_rep_id;
                if rep_id.is_valid_in(storage.nb_coedge_curves2d()) {
                    storage.clear_rep_removed(RepKind::CoEdgeCurve2D, rep_id.index);
                    let use_rec = storage.coedge_curve2d_rep_mut(rep_id);
                    use_rec.parent_coedge_id = coedge_id;
                    use_rec.curve = Some(curve);
                    use_rec.param_first = first;
                    use_rec.param_last = last;
                } else {
                    storage.bind_coedge_curve2d(coedge_id, curve, first, last);
                }
            }
            None => {
                let rid = storage.coedge(coedge_id).curve2d_rep_id;
                if rid.is_valid() {
                    storage.mark_rep_removed(RepKind::CoEdgeCurve2D, rid.index);
                }
            }
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
    }

    /// `SetPCurve(CoEdge, Curve2d)` overload (`EditorView.cxx:3018-3041`).
    ///
    /// Preserves existing use-record param range when present; otherwise uses
    /// `Curve2d::FirstParameter` / `LastParameter`.
    pub fn set_pcurve_auto_range(&mut self, coedge_id: CoEdgeId, curve: Option<Arc<dyn Curve2d>>) {
        let Some(curve) = curve else {
            self.clear_pcurve(coedge_id);
            return;
        };
        let storage = self.graph.storage();
        if coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            && !storage.is_node_removed(coedge_id.to_node_id())
        {
            let rep_id = storage.coedge(coedge_id).curve2d_rep_id;
            if rep_id.is_valid_in(storage.nb_coedge_curves2d())
                && !storage.is_rep_removed(RepKind::CoEdgeCurve2D, rep_id.index)
            {
                let use_rec = storage.coedge_curve2d_rep(rep_id);
                let first = use_rec.param_first;
                let last = use_rec.param_last;
                self.set_pcurve(coedge_id, Some(curve), first, last);
                return;
            }
        }
        let first = curve.first_parameter();
        let last = curve.last_parameter();
        self.set_pcurve(coedge_id, Some(curve), first, last);
    }

    /// `ClearPCurve` (`cxx:1216-1224`).
    pub fn clear_pcurve(&mut self, coedge_id: CoEdgeId) {
        self.set_pcurve(coedge_id, None, 0.0, 0.0);
    }

    /// `SetPersistentPolygon2D` (`cxx:1228-1263`).
    pub fn set_persistent_polygon2d(
        &mut self,
        coedge_id: CoEdgeId,
        polygon: Option<Arc<Polygon2D>>,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return;
        }
        match polygon {
            Some(polygon) => {
                let rep_id = storage.coedge(coedge_id).polygon2d_rep_id;
                if rep_id.is_valid_in(storage.nb_coedge_polygons2d()) {
                    storage.clear_rep_removed(RepKind::CoEdgePolygon2D, rep_id.index);
                    let use_rec = storage.coedge_polygon2d_rep_mut(rep_id);
                    use_rec.parent_coedge_id = coedge_id;
                    use_rec.polygon = Some(polygon);
                } else {
                    storage.bind_coedge_polygon2d(coedge_id, polygon);
                }
            }
            None => {
                let rid = storage.coedge(coedge_id).polygon2d_rep_id;
                if rid.is_valid() {
                    storage.mark_rep_removed(RepKind::CoEdgePolygon2D, rid.index);
                }
            }
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
    }

    /// `SetPersistentPolygonOnTri` (`cxx:1267-1301`).
    pub fn set_persistent_polygon_on_tri(
        &mut self,
        coedge_id: CoEdgeId,
        polygon: Option<Arc<PolyPolygonOnTriangulation>>,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return;
        }
        match polygon {
            Some(polygon) => {
                let rep_id = storage.coedge(coedge_id).polygon_on_tri_rep_id;
                if rep_id.is_valid_in(storage.nb_coedge_polygons_on_tri()) {
                    storage.clear_rep_removed(RepKind::CoEdgePolygonOnTri, rep_id.index);
                    let use_rec = storage.coedge_polygon_on_tri_rep_mut(rep_id);
                    use_rec.parent_coedge_id = coedge_id;
                    use_rec.polygon = Some(polygon);
                } else {
                    storage.bind_coedge_polygon_on_tri(coedge_id, polygon);
                }
            }
            None => {
                let rid = storage.coedge(coedge_id).polygon_on_tri_rep_id;
                if rid.is_valid() {
                    storage.mark_rep_removed(RepKind::CoEdgePolygonOnTri, rid.index);
                }
            }
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
    }

    /// `SetParamRange` (`cxx:192-206`).
    pub fn set_param_range(&mut self, coedge_id: CoEdgeId, first: f64, last: f64) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return;
        }
        let rep_id = storage.coedge(coedge_id).curve2d_rep_id;
        if rep_id.is_valid_in(storage.nb_coedge_curves2d()) {
            let use_rec = storage.coedge_curve2d_rep_mut(rep_id);
            use_rec.param_first = first;
            use_rec.param_last = last;
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
    }

    /// `SetOrientation` (`cxx:339-346`).
    pub fn set_orientation(&mut self, coedge_id: CoEdgeId, orientation: ParityOrientation) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return;
        }
        storage.coedge_mut(coedge_id).orientation = orientation;
        BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
    }

    /// `ResetPCurveBinding` (`cxx:359-373`).
    pub fn reset_pcurve_binding(&mut self, coedge_id: CoEdgeId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return;
        }
        let old_id = storage.coedge(coedge_id).curve2d_rep_id;
        storage.coedge_mut(coedge_id).curve2d_rep_id = CoEdgeCurve2DRepId::invalid();
        if old_id.is_valid_in(storage.nb_coedge_curves2d()) {
            let use_rec = storage.coedge_curve2d_rep_mut(old_id);
            use_rec.param_first = 0.0;
            use_rec.param_last = 0.0;
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
    }

    /// `SetChildEdgeId` (`cxx:772-786`).
    pub fn set_child_edge_id(&mut self, coedge_id: CoEdgeId, edge_id: EdgeId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return;
        }
        let old_edge = storage.coedge(coedge_id).child_edge_id;
        if old_edge == edge_id {
            return;
        }
        storage.coedge_mut(coedge_id).child_edge_id = edge_id;
        storage.rebind_coedge_edge(coedge_id, old_edge, edge_id);
        BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
    }

    /// `SetFaceId` on CoEdgeDef (`EditorView` face-merge path `Deduplicate.cxx:1063-1066`).
    pub fn set_face_id(&mut self, coedge_id: CoEdgeId, face_id: FaceId) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return;
        }
        storage.coedge_mut(coedge_id).face_id = face_id;
        BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
    }
}

/// `EditorView::FaceOps` geometry setters.
pub struct FaceOps<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> FaceOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `FaceOps::Mut` (`EditorView_Mut.cxx:302-313`).
    pub fn mut_face(self, face_id: FaceId) -> Option<super::mut_guard::NodeMutGuard<'a>> {
        super::mut_guard::NodeMutGuard::acquire(self.graph, face_id.to_node_id())
    }

    /// `FaceOps::MutRef` (`EditorView_Mut.cxx:452-459`).
    pub fn mut_ref(
        self,
        face_ref: super::ref_id::FaceRefId,
    ) -> Option<super::mut_guard::RefMutGuard<'a>> {
        if !face_ref.is_valid_in(self.graph.storage().nb_face_refs())
            || self.graph.storage().is_ref_removed(face_ref.to_ref_id())
        {
            return None;
        }
        super::mut_guard::RefMutGuard::acquire(self.graph, face_ref.to_ref_id())
    }

    /// `SetSurface` (`cxx:1307-1339`).
    pub fn set_surface(&mut self, face_id: FaceId, surface: Option<Arc<dyn Surface>>) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !face_id.is_valid_in(storage.nb(NodeKind::Face)) {
            return;
        }
        match surface {
            Some(surface) => {
                let rep_id = storage.face(face_id).surface_rep_id;
                if rep_id.is_valid_in(storage.nb_face_surfaces()) {
                    storage.clear_rep_removed(RepKind::FaceSurface, rep_id.index);
                    let use_rec = storage.face_surface_rep_mut(rep_id);
                    use_rec.parent_face_id = face_id;
                    use_rec.surface = Some(surface);
                } else {
                    storage.bind_face_surface(face_id, surface);
                }
            }
            None => {
                let rid = storage.face(face_id).surface_rep_id;
                if rid.is_valid() {
                    storage.mark_rep_removed(RepKind::FaceSurface, rid.index);
                }
            }
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, face_id.to_node_id());
    }

    /// `ClearSurface` (`cxx:1343-1351`).
    pub fn clear_surface(&mut self, face_id: FaceId) {
        self.set_surface(face_id, None);
    }

    /// `SetPersistentTriangulation` (`cxx:1356-1390`).
    pub fn set_persistent_triangulation(
        &mut self,
        face_id: FaceId,
        triangulation: Option<Arc<Triangulation>>,
    ) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !face_id.is_valid_in(storage.nb(NodeKind::Face)) {
            return;
        }
        match triangulation {
            Some(triangulation) => {
                let rep_id = storage.face(face_id).triangulation_rep_id;
                if rep_id.is_valid_in(storage.nb_face_triangulations()) {
                    storage.clear_rep_removed(RepKind::FaceTriangulation, rep_id.index);
                    let use_rec = storage.face_triangulation_rep_mut(rep_id);
                    use_rec.parent_face_id = face_id;
                    use_rec.triangulation = Some(triangulation);
                } else {
                    storage.bind_face_triangulation(face_id, triangulation);
                }
            }
            None => {
                let rid = storage.face(face_id).triangulation_rep_id;
                if rid.is_valid() {
                    storage.mark_rep_removed(RepKind::FaceTriangulation, rid.index);
                }
            }
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, face_id.to_node_id());
    }

    /// `ClearPersistentTriangulation` (`cxx:1394-1402`).
    pub fn clear_persistent_triangulation(&mut self, face_id: FaceId) {
        self.set_persistent_triangulation(face_id, None);
    }

    /// `SetTolerance` (`cxx:227-233`).
    pub fn set_tolerance(&mut self, face_id: FaceId, tolerance: f64) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !face_id.is_valid_in(storage.nb(NodeKind::Face)) {
            return;
        }
        storage.face_mut(face_id).tolerance = tolerance;
        BRepGraph::mark_node_modified_parts(storage, layer_registry, face_id.to_node_id());
    }
}

/// `EditorView::VertexOps` (`cxx:156-170`, `:434-449`).
pub struct VertexOps<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> VertexOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `VertexOps::Mut` (`EditorView_Mut.cxx:257-268`).
    pub fn mut_vertex(self, vertex_id: VertexId) -> Option<super::mut_guard::NodeMutGuard<'a>> {
        super::mut_guard::NodeMutGuard::acquire(self.graph, vertex_id.to_node_id())
    }

    /// `VertexOps::MutRef` (`EditorView_Mut.cxx:422-429`).
    pub fn mut_ref(
        self,
        vertex_ref: super::ref_id::VertexRefId,
    ) -> Option<super::mut_guard::RefMutGuard<'a>> {
        if !vertex_ref.is_valid_in(self.graph.storage().nb_vertex_refs())
            || self.graph.storage().is_ref_removed(vertex_ref.to_ref_id())
        {
            return None;
        }
        super::mut_guard::RefMutGuard::acquire(self.graph, vertex_ref.to_ref_id())
    }

    /// `SetPoint` (`cxx:156-162`).
    pub fn set_point(&mut self, vertex_id: VertexId, point: GpPnt) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !vertex_id.is_valid_in(storage.nb(NodeKind::Vertex)) {
            return;
        }
        storage.vertex_mut(vertex_id).point = point;
        BRepGraph::mark_node_modified_parts(storage, layer_registry, vertex_id.to_node_id());
    }

    /// `SetTolerance` (`cxx:434-440`).
    pub fn set_tolerance(&mut self, vertex_id: VertexId, tolerance: f64) {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !vertex_id.is_valid_in(storage.nb(NodeKind::Vertex)) {
            return;
        }
        storage.vertex_mut(vertex_id).tolerance = tolerance;
        BRepGraph::mark_node_modified_parts(storage, layer_registry, vertex_id.to_node_id());
    }
}
