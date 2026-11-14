//! `BRepGraph_Tool::CoEdge` (`BRepGraph_Tool.cxx:275-287`, `:572-786`).

use std::sync::Arc;

use occt_core::gp::GpPnt2d;
use occt_core::precision::CONFUSION;
use occt_geom::geom_proj_lib;
use occt_geom::Surface;
use occt_geom2d::adaptor_curve::Geom2dAdaptorCurve;
use occt_geom2d::curve::Curve2d;

use crate::abs::Orientation;

use super::super::derived_state::{coedge_range, coedge_same_parameter, coedge_same_range};
use super::super::graph::BRepGraph;
use super::super::node_id::NodeKind;
use super::super::rep_id::RepKind;
use super::super::{CoEdgeId, EdgeId, FaceId};
use super::edge;
use super::face;
use super::CoEdgeUsage;

/// `BRepGraph_Tool::CoEdge::Orientation` (`cxx:572-576`).
pub fn orientation(graph: &BRepGraph, coedge: CoEdgeId) -> Orientation {
    graph.storage().coedge(coedge).orientation.to_orientation()
}

/// `BRepGraph_Tool::CoEdge::IsReversed` (`cxx:580-584`).
pub fn is_reversed(graph: &BRepGraph, coedge: CoEdgeId) -> bool {
    orientation(graph, coedge) == Orientation::Reversed
}

/// `BRepGraph_Tool::CoEdge::EdgeOf` (`cxx:588-592`).
pub fn edge_of(graph: &BRepGraph, coedge: CoEdgeId) -> EdgeId {
    graph.storage().coedge(coedge).child_edge_id
}

/// `BRepGraph_Tool::CoEdge::FaceOf` (`cxx:596-600`).
pub fn face_of(graph: &BRepGraph, coedge: CoEdgeId) -> FaceId {
    graph.storage().coedge(coedge).face_id
}

/// `BRepGraph_Tool::CoEdge::SeamPair` (`cxx:604-629`).
pub fn seam_pair(graph: &BRepGraph, coedge: CoEdgeId) -> CoEdgeId {
    let storage = graph.storage();
    let def = storage.coedge(coedge);
    if !def.child_edge_id.is_valid() || !def.face_id.is_valid() {
        return CoEdgeId::invalid();
    }
    for &other in &storage.edge_relations(def.child_edge_id).coedge_ids {
        if other == coedge {
            continue;
        }
        if !other.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(other.to_node_id())
        {
            continue;
        }
        let other_def = storage.coedge(other);
        if other_def.face_id == def.face_id && other_def.orientation != def.orientation {
            return other;
        }
    }
    CoEdgeId::invalid()
}

/// `BRepGraph_Tool::CoEdge::IsSeam` (`cxx:633-636`).
pub fn is_seam(graph: &BRepGraph, coedge: CoEdgeId) -> bool {
    seam_pair(graph, coedge).is_valid()
}

/// `BRepGraph_Tool::CoEdge::HasPCurve` (`cxx:740-747`).
pub fn has_pcurve(graph: &BRepGraph, coedge: CoEdgeId) -> bool {
    let storage = graph.storage();
    let def = storage.coedge(coedge);
    def.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
        && !storage.is_rep_removed(RepKind::CoEdgeCurve2D, def.curve2d_rep_id.index)
}

/// `BRepGraph_Tool::CoEdge::SameParameter` (`cxx:275-279`) — via derived_state.
pub fn same_parameter(graph: &BRepGraph, coedge: CoEdgeId) -> bool {
    coedge_same_parameter(graph, coedge)
}

/// `BRepGraph_Tool::CoEdge::SameRange` (`cxx:283-287`) — via derived_state.
pub fn same_range(graph: &BRepGraph, coedge: CoEdgeId) -> bool {
    coedge_same_range(graph, coedge)
}

/// `BRepGraph_Tool::CoEdge::PCurve` (`cxx:725-736`).
pub fn pcurve(graph: &BRepGraph, coedge: CoEdgeId) -> Option<Arc<dyn Curve2d>> {
    let storage = graph.storage();
    let def = storage.coedge(coedge);
    if !def.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
        || storage.is_rep_removed(RepKind::CoEdgeCurve2D, def.curve2d_rep_id.index)
    {
        return None;
    }
    storage.coedge_curve2d_rep(def.curve2d_rep_id).curve.clone()
}

/// `BRepGraph_Tool::CoEdge::Range` (`cxx:772-786`) — via derived_state.
pub fn range(graph: &BRepGraph, coedge: CoEdgeId) -> (f64, f64) {
    coedge_range(graph, coedge)
}

/// `BRepGraph_Tool::CoEdge::UVPoints` (`cxx:751-768`).
pub fn uv_points(graph: &BRepGraph, coedge: CoEdgeId) -> (GpPnt2d, GpPnt2d) {
    let storage = graph.storage();
    let def = storage.coedge(coedge);
    if !def.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
        || storage.is_rep_removed(RepKind::CoEdgeCurve2D, def.curve2d_rep_id.index)
    {
        return (GpPnt2d::default(), GpPnt2d::default());
    }
    let pc_use = storage.coedge_curve2d_rep(def.curve2d_rep_id);
    let Some(curve) = pc_use.curve.as_ref() else {
        return (GpPnt2d::default(), GpPnt2d::default());
    };
    (
        curve.d0(pc_use.param_first),
        curve.d0(pc_use.param_last),
    )
}

/// `BRepGraph_Tool::CoEdge::PCurveAdaptor(CoEdgeUsage)` (`cxx:640-645`).
pub fn pcurve_adaptor_usage(graph: &BRepGraph, the_ref: &CoEdgeUsage) -> Geom2dAdaptorCurve {
    pcurve_adaptor(graph, the_ref.def_id)
}

/// `BRepGraph_Tool::CoEdge::PCurveAdaptor(CoEdgeId)` (`cxx:649-719`).
pub fn pcurve_adaptor(graph: &BRepGraph, coedge: CoEdgeId) -> Geom2dAdaptorCurve {
    if !coedge.is_valid() {
        return Geom2dAdaptorCurve::new();
    }

    let storage = graph.storage();
    let def = storage.coedge(coedge);

    // Stored PCurve first (`cxx:659-674`).
    if let Some(stored) = pcurve(graph, coedge) {
        let (pc_first, pc_last) = if def.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
            && !storage.is_rep_removed(RepKind::CoEdgeCurve2D, def.curve2d_rep_id.index)
        {
            let pc_use = storage.coedge_curve2d_rep(def.curve2d_rep_id);
            (pc_use.param_first, pc_use.param_last)
        } else {
            (0.0, 0.0)
        };
        return Geom2dAdaptorCurve::with_range(stored, pc_first, pc_last);
    }

    // Planar face: project 3D curve onto the plane (`cxx:676-718`).
    if !def.face_id.is_valid() || !def.child_edge_id.is_valid() {
        return Geom2dAdaptorCurve::new();
    }
    let Some(surface) = face::surface(graph, def.face_id) else {
        return Geom2dAdaptorCurve::new();
    };
    if !edge::has_curve(graph, def.child_edge_id) {
        return Geom2dAdaptorCurve::new();
    }

    let Some(plane_surf) = resolve_plane_surface(surface.as_ref()) else {
        return Geom2dAdaptorCurve::new();
    };
    let Some(curve3d) = edge::curve(graph, def.child_edge_id) else {
        return Geom2dAdaptorCurve::new();
    };
    let (first, last) = edge::range(graph, def.child_edge_id);
    let mut tol = CONFUSION;
    let Some(projected) =
        geom_proj_lib::curve_2d_range(&curve3d, first, last, &plane_surf, &mut tol)
    else {
        return Geom2dAdaptorCurve::new();
    };
    Geom2dAdaptorCurve::with_range(projected, first, last)
}

/// Unwrap `Geom_Plane` / trimmed-plane basis (`cxx:688-702`).
fn resolve_plane_surface(surface: &dyn Surface) -> Option<Arc<dyn Surface>> {
    if surface.gp_pln().is_some() {
        return Some(Arc::from(surface.clone_dyn()));
    }
    if let Some(basis) = surface.rectangular_trimmed_basis() {
        if basis.gp_pln().is_some() {
            return Some(basis);
        }
    }
    None
}
