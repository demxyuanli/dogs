//! `BRepGraph_CacheDerivedState` compute helpers (uncached).
//!
//! Source: `BRepGraph_CacheDerivedState.cxx` (`computeStatusOnly` `:368-402`,
//! `IsDegenerated` `:621-629`, `computeSameRange` `:406-437`,
//! `computeSameParameter` `:441-486`, helpers `isCoEdgeSameRange` `:145-169`,
//! `isCoEdgeSameParameter` `:173-222`, `ComputeWireIsClosed` `:689-727`,
//! `computeShellClosure` `:731-859`, `ComputeEdgeProperties` `:669-685`,
//! `ComputeShellIsClosed` `:927-931`). OwnGen cache lives in `cache_derived.rs`.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use super::graph::BRepGraph;
use super::node_id::NodeKind;
use super::rep_id::RepKind;
use super::{CoEdgeId, EdgeId, FaceId, ShellId, WireId, VertexId};

/// `EdgeEntry::GeomStatus` (`hxx` companion to `computeStatusOnly`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EdgeGeomStatus {
    HasCurve3D,
    DegenerateOnSurface,
    MissingCurve3D,
}

/// `computeStatusOnly` (`cxx:368-402`).
pub fn edge_geom_status(graph: &BRepGraph, edge_id: EdgeId) -> Option<EdgeGeomStatus> {
    let storage = graph.storage();
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
        return None;
    }
    let def = storage.edge(edge_id);
    let start_v = if def.start_vertex_ref_id.is_valid() {
        Some(storage.vertex_ref(def.start_vertex_ref_id).child_vertex_id)
    } else {
        None
    };
    let end_v = if def.end_vertex_ref_id.is_valid() {
        Some(storage.vertex_ref(def.end_vertex_ref_id).child_vertex_id)
    } else {
        None
    };
    let has_curve = def.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
        && storage
            .edge_curve3d_rep(def.curve3d_rep_id)
            .curve
            .is_some();
    if has_curve {
        return Some(EdgeGeomStatus::HasCurve3D);
    }
    let closed = matches!((start_v, end_v), (Some(a), Some(b)) if a == b && a.is_valid());
    if closed {
        return Some(EdgeGeomStatus::DegenerateOnSurface);
    }
    if let (Some(sv), Some(ev)) = (start_v, end_v) {
        if sv.is_valid_in(storage.nb(NodeKind::Vertex))
            && ev.is_valid_in(storage.nb(NodeKind::Vertex))
        {
            let p0 = storage.vertex(sv).point;
            let p1 = storage.vertex(ev).point;
            let dist = p0.distance(&p1);
            if dist <= def.tolerance {
                return Some(EdgeGeomStatus::DegenerateOnSurface);
            }
        }
    }
    Some(EdgeGeomStatus::MissingCurve3D)
}

/// `BRepGraph_Tool::Edge::Degenerated` / `IsDegenerated` (`cxx:621-629`).
pub fn edge_is_degenerated(graph: &BRepGraph, edge_id: EdgeId) -> bool {
    matches!(
        edge_geom_status(graph, edge_id),
        Some(EdgeGeomStatus::DegenerateOnSurface)
    )
}

fn resolve_child_vertex(
    graph: &BRepGraph,
    ref_id: super::ref_id::VertexRefId,
) -> Option<super::VertexId> {
    let storage = graph.storage();
    if !ref_id.is_valid_in(storage.nb_vertex_refs())
        || storage.is_ref_removed(ref_id.to_ref_id())
    {
        return None;
    }
    let child = storage.vertex_ref(ref_id).child_vertex_id;
    if child.is_valid_in(storage.nb(NodeKind::Vertex))
        && !storage.is_node_removed(child.to_node_id())
    {
        Some(child)
    } else {
        None
    }
}

fn edge_curve3d(graph: &BRepGraph, edge_id: EdgeId) -> Option<Arc<dyn Curve>> {
    let storage = graph.storage();
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
        || storage.is_node_removed(edge_id.to_node_id())
    {
        return None;
    }
    let def = storage.edge(edge_id);
    if !def.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
        || storage.is_rep_removed(RepKind::EdgeCurve3D, def.curve3d_rep_id.index)
    {
        return None;
    }
    storage.edge_curve3d_rep(def.curve3d_rep_id).curve.clone()
}

/// `BRepGraph_Tool::Edge::Range` (`BRepGraph_Tool.cxx:298-312`).
pub(crate) fn edge_range(graph: &BRepGraph, edge_id: EdgeId) -> (f64, f64) {
    let storage = graph.storage();
    let def = storage.edge(edge_id);
    if def.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
        && !storage.is_rep_removed(RepKind::EdgeCurve3D, def.curve3d_rep_id.index)
    {
        let use_rec = storage.edge_curve3d_rep(def.curve3d_rep_id);
        return (use_rec.param_first, use_rec.param_last);
    }
    (0.0, 0.0)
}

fn coedge_pcurve(graph: &BRepGraph, coedge_id: CoEdgeId) -> Option<Arc<dyn Curve2d>> {
    let storage = graph.storage();
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
        || storage.is_node_removed(coedge_id.to_node_id())
    {
        return None;
    }
    let def = storage.coedge(coedge_id);
    if !def.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
        || storage.is_rep_removed(RepKind::CoEdgeCurve2D, def.curve2d_rep_id.index)
    {
        return None;
    }
    storage.coedge_curve2d_rep(def.curve2d_rep_id).curve.clone()
}

/// `BRepGraph_Tool::CoEdge::Range` (`BRepGraph_Tool.cxx:772-786`).
pub(crate) fn coedge_range(graph: &BRepGraph, coedge_id: CoEdgeId) -> (f64, f64) {
    let storage = graph.storage();
    let def = storage.coedge(coedge_id);
    if def.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
        && !storage.is_rep_removed(RepKind::CoEdgeCurve2D, def.curve2d_rep_id.index)
    {
        let use_rec = storage.coedge_curve2d_rep(def.curve2d_rep_id);
        return (use_rec.param_first, use_rec.param_last);
    }
    (0.0, 0.0)
}

fn face_surface(graph: &BRepGraph, face_id: FaceId) -> Option<Arc<dyn Surface>> {
    let storage = graph.storage();
    if !face_id.is_valid_in(storage.nb(NodeKind::Face))
        || storage.is_node_removed(face_id.to_node_id())
    {
        return None;
    }
    let def = storage.face(face_id);
    if !def.surface_rep_id.is_valid_in(storage.nb_face_surfaces())
        || storage.is_rep_removed(RepKind::FaceSurface, def.surface_rep_id.index)
    {
        return None;
    }
    storage.face_surface_rep(def.surface_rep_id).surface.clone()
}

/// `isCoEdgeSameRange` (`cxx:145-169`).
fn is_coedge_same_range(graph: &BRepGraph, coedge_id: CoEdgeId, edge_id: EdgeId) -> bool {
    let storage = graph.storage();
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
        || storage.is_node_removed(coedge_id.to_node_id())
    {
        return true;
    }
    let coedge = storage.coedge(coedge_id);
    if !coedge.face_id.is_valid_in(storage.nb(NodeKind::Face))
        || storage.is_node_removed(coedge.face_id.to_node_id())
    {
        return true;
    }
    if coedge_pcurve(graph, coedge_id).is_none() {
        return true;
    }
    let (ef, el) = edge_range(graph, edge_id);
    let (pf, pl) = coedge_range(graph, coedge_id);
    (pf - ef).abs() <= PCONFUSION && (pl - el).abs() <= PCONFUSION
}

/// `isCoEdgeSameParameter` (`cxx:173-222`).
fn is_coedge_same_parameter(
    graph: &BRepGraph,
    coedge_id: CoEdgeId,
    edge_tol: f64,
    curve3d: &dyn Curve,
    edge_range: (f64, f64),
) -> bool {
    let storage = graph.storage();
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
        || storage.is_node_removed(coedge_id.to_node_id())
    {
        return true;
    }
    let coedge = storage.coedge(coedge_id);
    if !coedge.face_id.is_valid_in(storage.nb(NodeKind::Face))
        || storage.is_node_removed(coedge.face_id.to_node_id())
    {
        return true;
    }
    let Some(pcurve) = coedge_pcurve(graph, coedge_id) else {
        return true;
    };
    let Some(surface) = face_surface(graph, coedge.face_id) else {
        return true;
    };

    let tol = edge_tol + CONFUSION;
    const NB_SAMPLES: i32 = 5;
    let (first, last) = edge_range;
    for idx in 0..=NB_SAMPLES {
        let param = first + (last - first) * f64::from(idx) / f64::from(NB_SAMPLES);
        let point3d = curve3d.value(param);
        let uv = pcurve.value(param);
        let surface_point = surface.value(uv.x(), uv.y());
        if point3d.distance(&surface_point) > tol {
            return false;
        }
    }
    true
}

/// `computeSameRange` / `SameRange(CoEdge)` (`cxx:406-437`, `:645-652`).
pub fn coedge_same_range(graph: &BRepGraph, coedge_id: CoEdgeId) -> bool {
    let storage = graph.storage();
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
        || storage.is_node_removed(coedge_id.to_node_id())
    {
        return true;
    }
    let edge_id = storage.coedge(coedge_id).child_edge_id;
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
        || storage.is_node_removed(edge_id.to_node_id())
    {
        return true;
    }
    if edge_curve3d(graph, edge_id).is_some() {
        is_coedge_same_range(graph, coedge_id, edge_id)
    } else {
        let def = storage.edge(edge_id);
        match (
            resolve_child_vertex(graph, def.start_vertex_ref_id),
            resolve_child_vertex(graph, def.end_vertex_ref_id),
        ) {
            (Some(a), Some(b)) => a == b,
            _ => false,
        }
    }
}

/// `computeSameParameter` / `SameParameter(CoEdge)` (`cxx:441-486`, `:633-640`).
pub fn coedge_same_parameter(graph: &BRepGraph, coedge_id: CoEdgeId) -> bool {
    let same_range = coedge_same_range(graph, coedge_id);
    let storage = graph.storage();
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
        || storage.is_node_removed(coedge_id.to_node_id())
    {
        return true;
    }
    let edge_id = storage.coedge(coedge_id).child_edge_id;
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
        || storage.is_node_removed(edge_id.to_node_id())
    {
        return true;
    }
    let def = storage.edge(edge_id);
    if let Some(curve3d) = edge_curve3d(graph, edge_id) {
        if same_range {
            let range = edge_range(graph, edge_id);
            is_coedge_same_parameter(graph, coedge_id, def.tolerance, curve3d.as_ref(), range)
        } else {
            false
        }
    } else {
        match (
            resolve_child_vertex(graph, def.start_vertex_ref_id),
            resolve_child_vertex(graph, def.end_vertex_ref_id),
        ) {
            (Some(a), Some(b)) => a == b,
            _ => false,
        }
    }
}

/// Aggregate per-coedge SameRange/SameParameter for Reconstruct
/// (`BRepGraphInc_Reconstruct.cxx:224-246` / `:571-593`): true only if all
/// coedges agree.
pub fn edge_same_range_and_parameter(graph: &BRepGraph, edge_id: EdgeId) -> (bool, bool) {
    let storage = graph.storage();
    let mut same_range = true;
    let mut same_parameter = true;
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
        return (same_range, same_parameter);
    }
    for &coedge_id in &storage.edge_relations(edge_id).coedge_ids {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            continue;
        }
        if !coedge_same_range(graph, coedge_id) {
            same_range = false;
        }
        if !coedge_same_parameter(graph, coedge_id) {
            same_parameter = false;
        }
    }
    (same_range, same_parameter)
}

/// `IsClosed(Edge)` (`cxx:657-665`) — start/end vertices identical.
pub fn edge_is_closed(graph: &BRepGraph, edge_id: EdgeId) -> bool {
    let storage = graph.storage();
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
        || storage.is_node_removed(edge_id.to_node_id())
    {
        return false;
    }
    let def = storage.edge(edge_id);
    match (
        resolve_child_vertex(graph, def.start_vertex_ref_id),
        resolve_child_vertex(graph, def.end_vertex_ref_id),
    ) {
        (Some(a), Some(b)) => a == b,
        _ => false,
    }
}

/// `coEdgeOrientedVertices` (`cxx:115-141`).
fn coedge_oriented_vertices(
    graph: &BRepGraph,
    coedge_id: CoEdgeId,
) -> Option<(VertexId, VertexId)> {
    let storage = graph.storage();
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
        || storage.is_node_removed(coedge_id.to_node_id())
    {
        return None;
    }
    let coedge = storage.coedge(coedge_id);
    if !coedge.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge))
        || storage.is_node_removed(coedge.child_edge_id.to_node_id())
    {
        return None;
    }
    let edge = storage.edge(coedge.child_edge_id);
    let (start_ref, end_ref) = if coedge.orientation.is_reversed {
        (edge.end_vertex_ref_id, edge.start_vertex_ref_id)
    } else {
        (edge.start_vertex_ref_id, edge.end_vertex_ref_id)
    };
    let start = resolve_child_vertex(graph, start_ref)?;
    let end = resolve_child_vertex(graph, end_ref)?;
    Some((start, end))
}

/// `ComputeWireIsClosed` (`cxx:689-727`).
pub fn wire_is_closed(graph: &BRepGraph, wire_id: WireId) -> bool {
    let storage = graph.storage();
    if !wire_id.is_valid_in(storage.nb(NodeKind::Wire))
        || storage.is_node_removed(wire_id.to_node_id())
    {
        return false;
    }
    let coedge_ids = &storage.wire_relations(wire_id).coedge_ids;
    if coedge_ids.is_empty() {
        return false;
    }
    let mut first_start: Option<VertexId> = None;
    let mut previous_end: Option<VertexId> = None;
    for &coedge_id in coedge_ids {
        let Some((start, end)) = coedge_oriented_vertices(graph, coedge_id) else {
            return false;
        };
        match first_start {
            None => first_start = Some(start),
            Some(_) => {
                if Some(start) != previous_end {
                    return false;
                }
            }
        }
        previous_end = Some(end);
    }
    matches!((first_start, previous_end), (Some(a), Some(b)) if a == b)
}

/// `ShellEntry::ClosureStatus` (`hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ShellClosureStatus {
    Invalid,
    Empty,
    Open,
    Closed,
    NonManifold,
}

/// `computeShellClosure` (`cxx:731-859`).
pub fn shell_closure_status(graph: &BRepGraph, shell_id: ShellId) -> ShellClosureStatus {
    let storage = graph.storage();
    if !shell_id.is_valid_in(storage.nb(NodeKind::Shell))
        || storage.is_node_removed(shell_id.to_node_id())
    {
        return ShellClosureStatus::Invalid;
    }
    let face_ref_ids = &storage.shell_relations(shell_id).face_ref_ids;
    if face_ref_ids.is_empty() {
        return ShellClosureStatus::Empty;
    }

    let mut active_faces: HashSet<FaceId> = HashSet::new();
    for &face_ref_id in face_ref_ids {
        if !face_ref_id.is_valid_in(storage.nb_face_refs())
            || storage.is_ref_removed(face_ref_id.to_ref_id())
        {
            continue;
        }
        let face_id = storage.face_ref(face_ref_id).child_face_id;
        if face_id.is_valid_in(storage.nb(NodeKind::Face))
            && !storage.is_node_removed(face_id.to_node_id())
        {
            active_faces.insert(face_id);
        }
    }
    if active_faces.is_empty() {
        return ShellClosureStatus::Empty;
    }

    let mut edge_usage: HashMap<EdgeId, u32> = HashMap::new();
    for &face_id in &active_faces {
        let wire_refs = storage.face_relations(face_id).wire_ref_ids.clone();
        for wire_ref_id in wire_refs {
            if !wire_ref_id.is_valid_in(storage.nb_wire_refs())
                || storage.is_ref_removed(wire_ref_id.to_ref_id())
            {
                continue;
            }
            let wire_id = storage.wire_ref(wire_ref_id).child_wire_id;
            if !wire_id.is_valid_in(storage.nb(NodeKind::Wire))
                || storage.is_node_removed(wire_id.to_node_id())
            {
                continue;
            }
            let coedge_ids = storage.wire_relations(wire_id).coedge_ids.clone();
            for coedge_id in coedge_ids {
                if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                    || storage.is_node_removed(coedge_id.to_node_id())
                {
                    continue;
                }
                let coedge = storage.coedge(coedge_id);
                if coedge.face_id != face_id {
                    continue;
                }
                let edge_id = coedge.child_edge_id;
                if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
                    || storage.is_node_removed(edge_id.to_node_id())
                {
                    continue;
                }
                if edge_is_degenerated(graph, edge_id) {
                    continue;
                }
                *edge_usage.entry(edge_id).or_insert(0) += 1;
            }
        }
    }

    if edge_usage.is_empty() {
        return ShellClosureStatus::Closed;
    }

    let mut has_open = false;
    let mut has_non_manifold = false;
    for count in edge_usage.values() {
        if *count == 1 {
            has_open = true;
        } else if *count > 2 {
            has_non_manifold = true;
        }
    }
    if has_non_manifold {
        return ShellClosureStatus::NonManifold;
    }
    if has_open {
        return ShellClosureStatus::Open;
    }
    ShellClosureStatus::Closed
}

/// `ComputeShellIsClosed` (`cxx:927-931`).
pub fn shell_is_closed(graph: &BRepGraph, shell_id: ShellId) -> bool {
    shell_closure_status(graph, shell_id) == ShellClosureStatus::Closed
}

/// `TopoView::EdgeOps::NbFaces` (`TopoView.cxx:150-209`).
pub fn edge_nb_faces(graph: &BRepGraph, edge_id: EdgeId) -> u32 {
    let storage = graph.storage();
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
        || storage.is_node_removed(edge_id.to_node_id())
        || storage.nb_active(NodeKind::Face) == 0
    {
        return 0;
    }
    let mut seen: Vec<FaceId> = Vec::new();
    for &coedge_id in &storage.edge_relations(edge_id).coedge_ids {
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            continue;
        }
        let face_id = storage.coedge(coedge_id).face_id;
        if !face_id.is_valid_in(storage.nb(NodeKind::Face))
            || storage.is_node_removed(face_id.to_node_id())
        {
            continue;
        }
        if !seen.contains(&face_id) {
            seen.push(face_id);
        }
    }
    seen.len() as u32
}

/// `ComputeEdgeProperties` (`cxx:669-685`).
pub fn compute_edge_properties(
    graph: &BRepGraph,
    edge_id: EdgeId,
) -> Option<(bool, bool)> {
    if !edge_id.is_valid_in(graph.storage().nb(NodeKind::Edge))
        || graph.storage().is_node_removed(edge_id.to_node_id())
    {
        return None;
    }
    Some((
        edge_is_degenerated(graph, edge_id),
        edge_is_closed(graph, edge_id),
    ))
}
