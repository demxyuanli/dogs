//! `BRepGraph_Tool::Edge` (`BRepGraph_Tool.cxx:261-572`, `:790-821`, `:1104-1136`).

use std::sync::Arc;

use occt_core::gp::GpTrsf;
use occt_geom::curve_on_surface::CurveOnSurface;
use occt_geom::{Curve, GeomAdaptorTransformedCurve};
use occt_geom2d::adaptor_trim::TrimmedAdaptor2d;

use crate::abs::Orientation;

use super::super::derived_state::{
    edge_is_closed, edge_is_degenerated, edge_nb_faces, edge_range,
};
use super::super::graph::BRepGraph;
use super::super::node_id::NodeKind;
use super::super::rep_id::RepKind;
use super::super::{CoEdgeId, EdgeId, FaceId, VertexId, VertexRefId};
use super::lookup::{
    find_coedge_id, find_coedge_id_oriented, CoEdgeLookupContent,
};
use super::{CoEdgeUsage, CurveOnSurfaceQuery, TransformedCurveQuery};

/// `BRepGraph_Tool::Edge::Tolerance` (`cxx:261-264`).
pub fn tolerance(graph: &BRepGraph, edge: EdgeId) -> f64 {
    graph.storage().edge(edge).tolerance
}

/// `BRepGraph_Tool::Edge::Degenerated` (`cxx:268-271`) — via derived_state.
pub fn degenerated(graph: &BRepGraph, edge: EdgeId) -> bool {
    edge_is_degenerated(graph, edge)
}

/// `BRepGraph_Tool::Edge::IsClosed` (`cxx:291-294`) — via derived_state.
pub fn is_closed(graph: &BRepGraph, edge: EdgeId) -> bool {
    edge_is_closed(graph, edge)
}

/// `BRepGraph_Tool::Edge::Range` (`cxx:298-312`) — via derived_state.
pub fn range(graph: &BRepGraph, edge: EdgeId) -> (f64, f64) {
    edge_range(graph, edge)
}

/// `BRepGraph_Tool::Edge::StartVertexId` (`cxx:324-328`).
pub fn start_vertex_id(graph: &BRepGraph, edge: EdgeId) -> VertexRefId {
    graph.storage().edge(edge).start_vertex_ref_id
}

/// `BRepGraph_Tool::Edge::EndVertexId` (`cxx:332-336`).
pub fn end_vertex_id(graph: &BRepGraph, edge: EdgeId) -> VertexRefId {
    graph.storage().edge(edge).end_vertex_ref_id
}

/// `BRepGraph_Tool::Edge::HasCurve` (`cxx:316-320`).
pub fn has_curve(graph: &BRepGraph, edge: EdgeId) -> bool {
    curve(graph, edge).is_some()
}

/// `BRepGraph_Tool::Edge::Curve(EdgeId)` (`cxx:421-432`).
pub fn curve(graph: &BRepGraph, edge: EdgeId) -> Option<Arc<dyn Curve>> {
    let storage = graph.storage();
    let rep_id = storage.edge(edge).curve3d_rep_id;
    if !rep_id.is_valid_in(storage.nb_edge_curves3d())
        || storage.is_rep_removed(RepKind::EdgeCurve3D, rep_id.index)
    {
        return None;
    }
    storage.edge_curve3d_rep(rep_id).curve.clone()
}

/// `BRepGraph_Tool::Edge::Curve(CoEdgeUsage)` (`cxx:436-455`).
pub fn curve_usage(graph: &BRepGraph, the_ref: &CoEdgeUsage) -> Option<Arc<dyn Curve>> {
    let storage = graph.storage();
    let coedge = storage.coedge(the_ref.def_id);
    let edge = storage.edge(coedge.child_edge_id);
    if !edge.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
        || storage.is_rep_removed(RepKind::EdgeCurve3D, edge.curve3d_rep_id.index)
    {
        return None;
    }
    let curve_rep = storage.edge_curve3d_rep(edge.curve3d_rep_id);
    let Some(c) = curve_rep.curve.clone() else {
        return None;
    };
    if the_ref.location.is_identity() {
        Some(c)
    } else {
        Some(Arc::from(c.transformed(&the_ref.location.transformation())))
    }
}

/// `BRepGraph_Tool::Edge::CurveAdaptor(EdgeId)` (`cxx:397-415`).
pub fn curve_adaptor(graph: &BRepGraph, edge: EdgeId) -> TransformedCurveQuery {
    let storage = graph.storage();
    let def = storage.edge(edge);
    if !def.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
        || storage.is_rep_removed(RepKind::EdgeCurve3D, def.curve3d_rep_id.index)
    {
        return GeomAdaptorTransformedCurve::default();
    }
    let curve_rep = storage.edge_curve3d_rep(def.curve3d_rep_id);
    let Some(c) = curve_rep.curve.clone() else {
        return GeomAdaptorTransformedCurve::default();
    };
    GeomAdaptorTransformedCurve::with_range(
        c,
        curve_rep.param_first,
        curve_rep.param_last,
        GpTrsf::identity(),
    )
}

/// `BRepGraph_Tool::Edge::CurveAdaptor(CoEdgeUsage)` (`cxx:340-393`).
pub fn curve_adaptor_usage(graph: &BRepGraph, the_ref: &CoEdgeUsage) -> TransformedCurveQuery {
    let storage = graph.storage();
    let coedge = storage.coedge(the_ref.def_id);
    let edge = storage.edge(coedge.child_edge_id);
    let trsf = if the_ref.location.is_identity() {
        GpTrsf::identity()
    } else {
        the_ref.location.transformation()
    };

    if edge.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
        && !storage.is_rep_removed(RepKind::EdgeCurve3D, edge.curve3d_rep_id.index)
    {
        let curve_rep = storage.edge_curve3d_rep(edge.curve3d_rep_id);
        if let Some(c) = curve_rep.curve.clone() {
            return GeomAdaptorTransformedCurve::with_range(
                c,
                curve_rep.param_first,
                curve_rep.param_last,
                trsf,
            );
        }
    }

    // Fallback: CurveOnSurface from PCurve + surface (`cxx:362-389`).
    if coedge.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
        && !storage.is_rep_removed(RepKind::CoEdgeCurve2D, coedge.curve2d_rep_id.index)
        && coedge.face_id.is_valid()
    {
        let face = storage.face(coedge.face_id);
        if face.surface_rep_id.is_valid_in(storage.nb_face_surfaces())
            && !storage.is_rep_removed(RepKind::FaceSurface, face.surface_rep_id.index)
        {
            let pc_use = storage.coedge_curve2d_rep(coedge.curve2d_rep_id);
            let surf_rep = storage.face_surface_rep(face.surface_rep_id);
            if let (Some(pc), Some(surf)) = (pc_use.curve.clone(), surf_rep.surface.clone()) {
                // `cxx:381-387`: SetTrsf + Geom2dAdaptor_Curve(pc, first, last)
                // + GeomAdaptor_Surface(surf) + LoadCurveOnSurface(COS).
                let mut result = GeomAdaptorTransformedCurve::default();
                result.set_trsf(trsf);
                let hc2d = Arc::new(TrimmedAdaptor2d::new(
                    pc,
                    pc_use.param_first,
                    pc_use.param_last,
                ));
                result.load_curve_on_surface(CurveOnSurface::new(hc2d, surf));
                return result;
            }
        }
    }

    GeomAdaptorTransformedCurve::default()
}

/// `BRepGraph_Tool::Edge::FindByVertices` (`cxx:467-509`).
pub fn find_by_vertices(
    graph: &BRepGraph,
    start_vertex: VertexId,
    end_vertex: VertexId,
    ignore_orientation: bool,
) -> EdgeId {
    let storage = graph.storage();
    if !start_vertex.is_valid_in(storage.nb(NodeKind::Vertex))
        || !end_vertex.is_valid_in(storage.nb(NodeKind::Vertex))
        || storage.is_node_removed(start_vertex.to_node_id())
        || storage.is_node_removed(end_vertex.to_node_id())
    {
        return EdgeId::invalid();
    }

    for &edge_id in &storage.vertex_relations(start_vertex).edge_ids {
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(edge_id.to_node_id())
        {
            continue;
        }
        let edge = storage.edge(edge_id);
        if !edge.start_vertex_ref_id.is_valid_in(storage.nb_vertex_refs())
            || !edge.end_vertex_ref_id.is_valid_in(storage.nb_vertex_refs())
            || storage.is_ref_removed(edge.start_vertex_ref_id.to_ref_id())
            || storage.is_ref_removed(edge.end_vertex_ref_id.to_ref_id())
        {
            continue;
        }
        let a_start = storage.vertex_ref(edge.start_vertex_ref_id).child_vertex_id;
        let an_end = storage.vertex_ref(edge.end_vertex_ref_id).child_vertex_id;
        if a_start == start_vertex && an_end == end_vertex {
            return edge_id;
        }
        if ignore_orientation && a_start == end_vertex && an_end == start_vertex {
            return edge_id;
        }
    }
    EdgeId::invalid()
}

/// `BRepGraph_Tool::Edge::FindPCurveCoEdgeId` (`cxx:513-518`).
pub fn find_pcurve_coedge_id(graph: &BRepGraph, edge: EdgeId, face: FaceId) -> CoEdgeId {
    find_coedge_id(graph, edge, face, CoEdgeLookupContent::WithPCurve)
}

/// `BRepGraph_Tool::Edge::FindPCurveCoEdgeId` oriented (`cxx:522-528`).
pub fn find_pcurve_coedge_id_oriented(
    graph: &BRepGraph,
    edge: EdgeId,
    face: FaceId,
    orientation: Orientation,
) -> CoEdgeId {
    find_coedge_id_oriented(
        graph,
        edge,
        face,
        orientation,
        CoEdgeLookupContent::WithPCurve,
    )
}

/// `BRepGraph_Tool::Edge::FindCoEdgeId` (`cxx:532-537`).
pub fn find_coedge_id_any(graph: &BRepGraph, edge: EdgeId, face: FaceId) -> CoEdgeId {
    find_coedge_id(graph, edge, face, CoEdgeLookupContent::Any)
}

/// `BRepGraph_Tool::Edge::FindCoEdgeId` oriented (`cxx:541-547`).
pub fn find_coedge_id_oriented_any(
    graph: &BRepGraph,
    edge: EdgeId,
    face: FaceId,
    orientation: Orientation,
) -> CoEdgeId {
    find_coedge_id_oriented(graph, edge, face, orientation, CoEdgeLookupContent::Any)
}

/// `BRepGraph_Tool::Edge::NbFaces` (`cxx:551-554`) — via derived_state.
pub fn nb_faces(graph: &BRepGraph, edge: EdgeId) -> u32 {
    edge_nb_faces(graph, edge)
}

/// `BRepGraph_Tool::Edge::IsManifold` (`cxx:558-561`).
pub fn is_manifold(graph: &BRepGraph, edge: EdgeId) -> bool {
    nb_faces(graph, edge) == 2
}

/// `BRepGraph_Tool::Edge::IsBoundary` (`cxx:565-568`).
pub fn is_boundary(graph: &BRepGraph, edge: EdgeId) -> bool {
    nb_faces(graph, edge) == 1
}

/// `BRepGraph_Tool::Edge::IsSeamOnFace` (`cxx:790-821`).
pub fn is_seam_on_face(graph: &BRepGraph, edge: EdgeId, face: FaceId) -> bool {
    if !edge.is_valid() || !face.is_valid() {
        return false;
    }
    let storage = graph.storage();
    let mut has_orientation = false;
    let mut orientation = Orientation::Forward;
    for &coedge_id in &storage.edge_relations(edge).coedge_ids {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            continue;
        }
        let def = storage.coedge(coedge_id);
        if def.face_id != face {
            continue;
        }
        if !has_orientation {
            orientation = def.orientation.to_orientation();
            has_orientation = true;
            continue;
        }
        if def.orientation.to_orientation() != orientation {
            return true;
        }
    }
    false
}

/// `BRepGraph_Tool::Edge::CurveOnSurface` (`cxx:1104-1136`).
pub fn curve_on_surface(
    graph: &BRepGraph,
    the_ref: &CoEdgeUsage,
    face: FaceId,
) -> Option<CurveOnSurfaceQuery> {
    let storage = graph.storage();
    let coedge = storage.coedge(the_ref.def_id);
    let face_def = storage.face(face);

    if !coedge.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
        || storage.is_rep_removed(RepKind::CoEdgeCurve2D, coedge.curve2d_rep_id.index)
        || !face_def.surface_rep_id.is_valid_in(storage.nb_face_surfaces())
        || storage.is_rep_removed(RepKind::FaceSurface, face_def.surface_rep_id.index)
    {
        return None;
    }

    let pc_use = storage.coedge_curve2d_rep(coedge.curve2d_rep_id);
    let surf_rep = storage.face_surface_rep(face_def.surface_rep_id);
    let (Some(pc), Some(surf)) = (pc_use.curve.clone(), surf_rep.surface.clone()) else {
        return None;
    };

    Some(CurveOnSurfaceQuery {
        adaptor: CurveOnSurface::new(pc, surf),
        first: pc_use.param_first,
        last: pc_use.param_last,
    })
}
