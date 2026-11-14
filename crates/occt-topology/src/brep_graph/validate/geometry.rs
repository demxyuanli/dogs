//! Geometry / wire / owned-use checks for BRepGraph_Validate.

use super::super::derived_state;
use super::super::graph::BRepGraph;
use super::super::node_id::{NodeId, NodeKind};
use super::super::parity_orientation::ParityOrientation;
use super::super::{CoEdgeId, EdgeId, FaceId, WireId};
use super::{push_error, push_warning, ValidateIssue};

pub(crate) fn check_wire_connectivity(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for w in 0..storage.nb(NodeKind::Wire) {
        let wire_id = WireId::new(w);
        let coedges = &storage.wire_relations(wire_id).coedge_ids;
        if coedges.len() < 2 {
            continue;
        }
        for idx in 1..coedges.len() {
            let prev_id = coedges[idx - 1];
            let curr_id = coedges[idx];
            if !prev_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                || !curr_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            {
                continue;
            }
            let prev_co = storage.coedge(prev_id);
            let curr_co = storage.coedge(curr_id);
            if !prev_co.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge))
                || !curr_co.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge))
            {
                continue;
            }
            let prev_edge = storage.edge(prev_co.child_edge_id);
            let curr_edge = storage.edge(curr_co.child_edge_id);

            let prev_end_ref = if prev_co.orientation == ParityOrientation::forward() {
                prev_edge.end_vertex_ref_id
            } else {
                prev_edge.start_vertex_ref_id
            };
            let curr_start_ref = if curr_co.orientation == ParityOrientation::forward() {
                curr_edge.start_vertex_ref_id
            } else {
                curr_edge.end_vertex_ref_id
            };

            let prev_end = if prev_end_ref.is_valid() {
                Some(storage.vertex_ref(prev_end_ref).child_vertex_id)
            } else {
                None
            };
            let curr_start = if curr_start_ref.is_valid() {
                Some(storage.vertex_ref(curr_start_ref).child_vertex_id)
            } else {
                None
            };

            if let (Some(a), Some(b)) = (prev_end, curr_start) {
                if a.is_valid() && b.is_valid() && a != b {
                    push_warning(
                        issues,
                        wire_id.to_node_id(),
                        format!(
                            "Wire edges not connected: edge[{}] end != edge[{}] start",
                            idx - 1,
                            idx
                        ),
                    );
                }
            }
        }
    }
}

/// `checkGeometryReferences` subset — Curve3D / FaceSurface / Polygon3D /
/// Triangulation / CoEdge polygon bounds + HasCurve (`Validate.cxx:572+`).
pub(crate) fn check_geometry_references(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();
    for i in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(i);
        let edge = storage.edge(edge_id);
        let rep = edge.curve3d_rep_id;
        if rep.is_valid() && !rep.is_valid_in(storage.nb_edge_curves3d()) {
            push_error(
                issues,
                edge_id.to_node_id(),
                "EdgeDef.Curve3DRepId out of bounds",
            );
        }
        let poly_rep = edge.polygon3d_rep_id;
        if poly_rep.is_valid() && !poly_rep.is_valid_in(storage.nb_edge_polygons3d()) {
            push_error(
                issues,
                edge_id.to_node_id(),
                "EdgeDef.Polygon3DRepId out of bounds",
            );
        }
        let has_curve = rep.is_valid_in(storage.nb_edge_curves3d())
            && storage.edge_curve3d_rep(rep).curve.is_some();
        if !derived_state::edge_is_degenerated(graph, edge_id) && !has_curve {
            // Mirror OCCT needsCurve3D simplification: require curve when any
            // incident face has an active surface (or no faces at all).
            let mut needs_curve = true;
            let mut saw_face = false;
            for &coedge_id in &storage.edge_relations(edge_id).coedge_ids {
                let face_id = storage.coedge(coedge_id).face_id;
                if !face_id.is_valid() {
                    continue;
                }
                saw_face = true;
                let surf_rep = storage.faces[face_id.index as usize].surface_rep_id;
                if surf_rep.is_valid_in(storage.nb_face_surfaces())
                    && storage.face_surface_rep(surf_rep).surface.is_some()
                {
                    needs_curve = true;
                    break;
                }
                needs_curve = false;
            }
            if !saw_face {
                needs_curve = true;
            }
            if needs_curve {
                push_error(
                    issues,
                    edge_id.to_node_id(),
                    "Non-degenerate EdgeDef has no Curve3D representation",
                );
            }
        }
    }
    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        let coedge = storage.coedge(coedge_id);
        if coedge.curve2d_rep_id.is_valid()
            && !coedge
                .curve2d_rep_id
                .is_valid_in(storage.nb_coedge_curves2d())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.Curve2DRepId out of bounds",
            );
        }
        if coedge.polygon2d_rep_id.is_valid()
            && !coedge
                .polygon2d_rep_id
                .is_valid_in(storage.nb_coedge_polygons2d())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.Polygon2DRepId out of bounds",
            );
        }
        if coedge.polygon_on_tri_rep_id.is_valid()
            && !coedge
                .polygon_on_tri_rep_id
                .is_valid_in(storage.nb_coedge_polygons_on_tri())
        {
            push_error(
                issues,
                coedge_id.to_node_id(),
                "CoEdgeDef.PolygonOnTriRepId out of bounds",
            );
        }
    }
    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        let face = &storage.faces[face_id.index as usize];
        let rep = face.surface_rep_id;
        if rep.is_valid() && !rep.is_valid_in(storage.nb_face_surfaces()) {
            push_error(
                issues,
                face_id.to_node_id(),
                "FaceDef.SurfaceRepId out of bounds",
            );
        }
        let tri_rep = face.triangulation_rep_id;
        if tri_rep.is_valid() && !tri_rep.is_valid_in(storage.nb_face_triangulations()) {
            push_error(
                issues,
                face_id.to_node_id(),
                "FaceDef.TriangulationRepId out of bounds",
            );
        }
        // `CacheMesh.FaceMesh.Triangulation is null` (`Validate.cxx:662-670`).
        // Uses raw slot: FindFaceMesh hides cleared representations via IsPresent.
        if let Some(entry) = graph.cache_mesh().find_face_entry_raw(face_id) {
            if entry.node.is_bound() && entry.triangulation.is_none() {
                push_error(
                    issues,
                    face_id.to_node_id(),
                    "CacheMesh.FaceMesh.Triangulation is null",
                );
            }
        }
    }

    // Surfaced face without wire refs (`cxx:674-688`) — diagnostic Warning.
    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        let face = &storage.faces[face_id.index as usize];
        let surf_rep = face.surface_rep_id;
        if !surf_rep.is_valid_in(storage.nb_face_surfaces()) {
            continue;
        }
        if storage.face_surface_rep(surf_rep).surface.is_none() {
            continue;
        }
        let has_wire = !storage.face_relations(face_id).wire_ref_ids.is_empty();
        if !has_wire {
            push_warning(
                issues,
                face_id.to_node_id(),
                "Surfaced face has no wire refs",
            );
        }
    }
}

/// `CheckOwnedUseReferences` (`Validate.cxx:743-1007`) — parent / null /
/// single-owner invariants for geometry use-records.
pub(crate) fn check_owned_use_references(graph: &BRepGraph, issues: &mut Vec<ValidateIssue>) {
    let storage = graph.storage();

    let mut surface_owners = vec![0u32; storage.nb_face_surfaces() as usize];
    let mut surface_owner = vec![NodeId::default(); storage.nb_face_surfaces() as usize];
    let mut triangulation_owners = vec![0u32; storage.nb_face_triangulations() as usize];
    let mut triangulation_owner =
        vec![NodeId::default(); storage.nb_face_triangulations() as usize];
    let mut curve3d_owners = vec![0u32; storage.nb_edge_curves3d() as usize];
    let mut curve3d_owner = vec![NodeId::default(); storage.nb_edge_curves3d() as usize];
    let mut polygon3d_owners = vec![0u32; storage.nb_edge_polygons3d() as usize];
    let mut polygon3d_owner = vec![NodeId::default(); storage.nb_edge_polygons3d() as usize];
    let mut curve2d_owners = vec![0u32; storage.nb_coedge_curves2d() as usize];
    let mut curve2d_owner = vec![NodeId::default(); storage.nb_coedge_curves2d() as usize];
    let mut polygon2d_owners = vec![0u32; storage.nb_coedge_polygons2d() as usize];
    let mut polygon2d_owner = vec![NodeId::default(); storage.nb_coedge_polygons2d() as usize];
    let mut polygon_on_tri_owners = vec![0u32; storage.nb_coedge_polygons_on_tri() as usize];
    let mut polygon_on_tri_owner =
        vec![NodeId::default(); storage.nb_coedge_polygons_on_tri() as usize];

    let remember =
        |counts: &mut [u32], owners: &mut [NodeId], index: u32, owner: NodeId| {
            let idx = index as usize;
            counts[idx] += 1;
            if !owners[idx].is_valid() {
                owners[idx] = owner;
            }
        };

    for i in 0..storage.nb(NodeKind::Edge) {
        let edge_id = EdgeId::new(i);
        if storage.is_node_removed(edge_id.to_node_id()) {
            continue;
        }
        let edge = storage.edge(edge_id);
        let node = edge_id.to_node_id();
        if edge.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d()) {
            let use_rec = storage.edge_curve3d_rep(edge.curve3d_rep_id);
            remember(
                &mut curve3d_owners,
                &mut curve3d_owner,
                edge.curve3d_rep_id.index,
                node,
            );
            if use_rec.parent_edge_id != edge_id {
                push_error(issues, node, "EdgeCurve3DRep.ParentEdgeId mismatch");
            }
            if use_rec.curve.is_none() {
                push_error(issues, node, "EdgeCurve3DRep.Curve is null");
            }
        }
        if edge.polygon3d_rep_id.is_valid_in(storage.nb_edge_polygons3d()) {
            let use_rec = storage.edge_polygon3d_rep(edge.polygon3d_rep_id);
            remember(
                &mut polygon3d_owners,
                &mut polygon3d_owner,
                edge.polygon3d_rep_id.index,
                node,
            );
            if use_rec.parent_edge_id != edge_id {
                push_error(issues, node, "EdgePolygon3DRep.ParentEdgeId mismatch");
            }
            if use_rec.polygon.is_none() {
                push_error(issues, node, "EdgePolygon3DRep.Polygon is null");
            }
        }
    }

    for i in 0..storage.nb(NodeKind::CoEdge) {
        let coedge_id = CoEdgeId::new(i);
        let coedge = storage.coedge(coedge_id);
        let node = coedge_id.to_node_id();
        if coedge.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d()) {
            let use_rec = storage.coedge_curve2d_rep(coedge.curve2d_rep_id);
            remember(
                &mut curve2d_owners,
                &mut curve2d_owner,
                coedge.curve2d_rep_id.index,
                node,
            );
            if use_rec.parent_coedge_id != coedge_id {
                push_error(issues, node, "CoEdgeCurve2DRep.ParentCoEdgeId mismatch");
            }
            if use_rec.curve.is_none() {
                push_error(issues, node, "CoEdgeCurve2DRep.Curve is null");
            }
        }
        if coedge.polygon2d_rep_id.is_valid_in(storage.nb_coedge_polygons2d()) {
            let use_rec = storage.coedge_polygon2d_rep(coedge.polygon2d_rep_id);
            remember(
                &mut polygon2d_owners,
                &mut polygon2d_owner,
                coedge.polygon2d_rep_id.index,
                node,
            );
            if use_rec.parent_coedge_id != coedge_id {
                push_error(issues, node, "CoEdgePolygon2DRep.ParentCoEdgeId mismatch");
            }
            if use_rec.polygon.is_none() {
                push_error(issues, node, "CoEdgePolygon2DRep.Polygon is null");
            }
        }
        if coedge
            .polygon_on_tri_rep_id
            .is_valid_in(storage.nb_coedge_polygons_on_tri())
        {
            let use_rec = storage.coedge_polygon_on_tri_rep(coedge.polygon_on_tri_rep_id);
            remember(
                &mut polygon_on_tri_owners,
                &mut polygon_on_tri_owner,
                coedge.polygon_on_tri_rep_id.index,
                node,
            );
            if use_rec.parent_coedge_id != coedge_id {
                push_error(
                    issues,
                    node,
                    "CoEdgePolygonOnTriRep.ParentCoEdgeId mismatch",
                );
            }
            if use_rec.polygon.is_none() {
                push_error(issues, node, "CoEdgePolygonOnTriRep.Polygon is null");
            }
        }
    }

    for i in 0..storage.nb(NodeKind::Face) {
        let face_id = FaceId::new(i);
        let face = &storage.faces[face_id.index as usize];
        let node = face_id.to_node_id();
        if face.surface_rep_id.is_valid_in(storage.nb_face_surfaces()) {
            let use_rec = storage.face_surface_rep(face.surface_rep_id);
            remember(
                &mut surface_owners,
                &mut surface_owner,
                face.surface_rep_id.index,
                node,
            );
            if use_rec.parent_face_id != face_id {
                push_error(issues, node, "FaceSurfaceRep.ParentFaceId mismatch");
            }
            if use_rec.surface.is_none() {
                push_error(issues, node, "FaceSurfaceRep.Surface is null");
            }
        }
        if face
            .triangulation_rep_id
            .is_valid_in(storage.nb_face_triangulations())
        {
            let use_rec = storage.face_triangulation_rep(face.triangulation_rep_id);
            remember(
                &mut triangulation_owners,
                &mut triangulation_owner,
                face.triangulation_rep_id.index,
                node,
            );
            if use_rec.parent_face_id != face_id {
                push_error(issues, node, "FaceTriangulationRep.ParentFaceId mismatch");
            }
            if use_rec.triangulation.is_none() {
                push_error(issues, node, "FaceTriangulationRep.Triangulation is null");
            }
        }
    }

    check_store_owners(issues, "FaceSurfaceRep", &surface_owners, &surface_owner);
    check_store_owners(
        issues,
        "FaceTriangulationRep",
        &triangulation_owners,
        &triangulation_owner,
    );
    check_store_owners(issues, "EdgeCurve3DRep", &curve3d_owners, &curve3d_owner);
    check_store_owners(
        issues,
        "EdgePolygon3DRep",
        &polygon3d_owners,
        &polygon3d_owner,
    );
    check_store_owners(issues, "CoEdgeCurve2DRep", &curve2d_owners, &curve2d_owner);
    check_store_owners(
        issues,
        "CoEdgePolygon2DRep",
        &polygon2d_owners,
        &polygon2d_owner,
    );
    check_store_owners(
        issues,
        "CoEdgePolygonOnTriRep",
        &polygon_on_tri_owners,
        &polygon_on_tri_owner,
    );
}

pub(crate) fn check_store_owners(
    issues: &mut Vec<ValidateIssue>,
    name: &str,
    owner_counts: &[u32],
    owners: &[NodeId],
) {
    for (idx, &count) in owner_counts.iter().enumerate() {
        if count == 0 {
            push_error(
                issues,
                NodeId::default(),
                format!("Active {name} has no owner"),
            );
        } else if count > 1 {
            push_error(
                issues,
                owners[idx],
                format!("Active {name} has multiple owners"),
            );
        }
    }
}
