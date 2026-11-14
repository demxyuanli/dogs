//! Face enqueue, natural-bound synthesis, and wire traversal for Populate.

use std::sync::Arc;

use occt_core::poly::Triangulation;
use occt_core::precision::{Precision, CONFUSION};
use occt_core::toploc::TopLocLocation;
use occt_geom::Surface;

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::brep_tool_curve_on_surface::curve_on_surface;
use crate::brep_tools_wire_explorer::WireExplorer;
use crate::shape::{Edge, Face, TopoShape, Wire};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::is_same;

use super::super::boundary_builder::{self, SurfaceBoundary};
use super::super::definition::{EdgeDef, FaceDef, VertexDef, WireDef};
use super::super::node_id::{NodeId, NodeKind};
use super::super::parity_orientation::ParityOrientation;
use super::super::wire_order;
use super::super::{FaceId, WireId};
use super::supplement::attach_supplement;
use super::{
    bake_surface, bake_triangulation, bind_located, find_existing, is_core_parity_orientation,
    is_forward_child_type, raw_children, traverse_edge, BuildContext,
};

/// `enqueueFace` + inline `extractFaceData`/`registerFaceData` subset
/// (`cxx:1439+` / `1179-1246` / `1249+`) including NaturalBound detection.
pub(super) fn enqueue_face(
    build: &mut BuildContext<'_>,
    face: &Face,
    parent_location: &TopLocLocation,
) -> NodeId {
    let shape = face.shape();
    let def_loc = parent_location.multiplied(shape.location());
    if let Some(existing) = find_existing(build, shape, NodeKind::Face, &def_loc) {
        return existing;
    }
    let mut face_def = FaceDef::default();
    face_def.tolerance = BRepTool::face_tolerance(face);
    let face_id: FaceId = build.storage.append_face(face_def);
    let node = face_id.to_node_id();
    bind_located(build, shape, node, &def_loc);

    let surface = BRepTool::face_surface(face).map(|surf| bake_surface(&surf, &def_loc));
    if let Some(ref baked) = surface {
        build.storage.bind_face_surface(face_id, baked.clone());
    }

    // Raw triangulation keyed for PolygonOnTriangulation lookup (`cxx:1190-1194`);
    // ActiveTriangulation is the location-baked copy stored on FaceDef.
    let raw_triangulation = BRepTool::face_triangulation(face);
    if let Some(ref raw) = raw_triangulation {
        let active = bake_triangulation(raw, &def_loc);
        build.storage.bind_face_triangulation(face_id, active);
    }

    let mut wire_count = 0u32;
    for child in raw_children(shape) {
        if child.shape_type() != ShapeType::Wire {
            continue;
        }
        let wire_ori = child.orientation();
        if let Some(wire) = Wire::wrap(child) {
            let wire_node = traverse_wire(
                build,
                &wire,
                &def_loc,
                face_id,
                Some(face),
                raw_triangulation.as_ref(),
            );
            if wire_node.is_valid() && is_core_parity_orientation(wire_ori) {
                build.storage.attach_wire_to_face(
                    face_id,
                    WireId::from_node_id(wire_node),
                    ParityOrientation::from_orientation(wire_ori),
                );
                wire_count += 1;
            }
        }
    }

    if wire_count == 0 && BRepTool::natural_restriction(face) {
        match surface {
            None => build.has_warnings = true,
            Some(ref surf) if has_infinite_required_bound(surf.as_ref()) => {
                build.has_warnings = true;
            }
            Some(surf) => {
                synthesize_face_boundary(
                    build,
                    face_id,
                    surf.as_ref(),
                    face_def_tolerance(build, face_id),
                );
            }
        }
    }
    attach_supplement(build, node, shape);
    node
}

fn face_def_tolerance(build: &BuildContext<'_>, face_id: FaceId) -> f64 {
    build.storage.faces[face_id.index as usize].tolerance
}

fn has_infinite_required_bound(surface: &dyn Surface) -> bool {
    let (u1, u2) = surface.u_range();
    let (v1, v2) = surface.v_range();
    if !surface.is_u_periodic()
        && (Precision::is_infinite(u1) || Precision::is_infinite(u2))
    {
        return true;
    }
    if !surface.is_v_periodic()
        && (Precision::is_infinite(v1) || Precision::is_infinite(v2))
    {
        return true;
    }
    false
}

fn synthesize_face_boundary(
    build: &mut BuildContext<'_>,
    face_id: FaceId,
    surface: &dyn Surface,
    tolerance: f64,
) {
    let a_tol = tolerance.max(CONFUSION);
    let (u1, u2) = surface.u_range();
    let (v1, v2) = surface.v_range();

    let is_plane = surface.gp_pln().is_some()
        || surface
            .rectangular_trimmed_basis()
            .map(|b| b.gp_pln().is_some())
            .unwrap_or(false);

    let mut boundary = SurfaceBoundary::default();
    if !boundary_builder::build_surface_boundary(
        &mut boundary, surface, u1, u2, v1, v2, a_tol,
    ) {
        return;
    }

    let mut vertices = Vec::with_capacity(boundary.vertices.len());
    for bv in &boundary.vertices {
        let mut def = VertexDef::default();
        def.point = bv.point;
        def.tolerance = a_tol;
        vertices.push(build.storage.append_vertex(def));
    }

    let mut edges = Vec::with_capacity(boundary.edges.len());
    for be in &boundary.edges {
        let start_v = vertices[be.start_vertex];
        let end_v = vertices[be.end_vertex];
        let mut edge_def = EdgeDef::default();
        edge_def.tolerance = a_tol;
        let edge_id = build.storage.append_edge(edge_def);

        if let Some(ref curve) = be.curve3d {
            if !be.is_degenerate {
                build.storage.bind_edge_curve3d(
                    edge_id,
                    curve.clone(),
                    be.first,
                    be.last,
                );
            }
        }

        let start_ref = build.storage.append_vertex_ref_filled(
            start_v,
            ParityOrientation::forward(),
            edge_id,
        );
        build.storage.edge_mut(edge_id).start_vertex_ref_id = start_ref;
        build.storage.attach_edge_to_vertex(edge_id, start_v);

        let end_ref = build.storage.append_vertex_ref_filled(
            end_v,
            ParityOrientation::reversed(),
            edge_id,
        );
        build.storage.edge_mut(edge_id).end_vertex_ref_id = end_ref;
        if start_v != end_v {
            build.storage.attach_edge_to_vertex(edge_id, end_v);
        }
        edges.push(edge_id);
    }

    let wire_id = build.storage.append_wire(WireDef::default());
    for bc in &boundary.coedges {
        let coedge_id = build.storage.create_coedge_use(
            wire_id,
            edges[bc.edge_index],
            face_id,
            bc.orientation,
        );
        if !is_plane {
            if let Some(ref pc) = bc.pcurve {
                build
                    .storage
                    .bind_coedge_curve2d(coedge_id, pc.clone(), bc.first, bc.last);
            }
        }
    }
    let status = build
        .storage
        .canonicalize_wire_coedge_order_status(wire_id);
    if wire_order::is_wire_order_warning(status) {
        build.has_warnings = true;
    }
    build
        .storage
        .attach_wire_to_face(face_id, wire_id, ParityOrientation::forward());
}

fn order_extracted_wire_edges(wire: &Wire, face: Option<&Face>) -> (Vec<TopoShape>, bool) {
    let stored: Vec<TopoShape> = raw_children(wire.shape())
        .into_iter()
        .filter(|c| c.shape_type() == ShapeType::Edge)
        .collect();
    if stored.len() < 2 {
        return (stored, true);
    }

    let mut explorer = match face {
        Some(f) => WireExplorer::of_wire_on_face(wire, f),
        None => WireExplorer::of_wire(wire),
    };
    let mut used = vec![false; stored.len()];
    let mut ordered = Vec::with_capacity(stored.len());

    while explorer.more() {
        let Some(exp_edge) = explorer.current().cloned() else {
            break;
        };
        let mut matched = None;
        for (idx, child) in stored.iter().enumerate() {
            if used[idx] {
                continue;
            }
            if is_same(&exp_edge.0, child) && child.orientation() == exp_edge.0.orientation() {
                matched = Some(idx);
                break;
            }
        }
        if matched.is_none() {
            for (idx, child) in stored.iter().enumerate() {
                if used[idx] {
                    continue;
                }
                if is_same(&exp_edge.0, child) {
                    matched = Some(idx);
                    break;
                }
            }
        }
        if let Some(idx) = matched {
            used[idx] = true;
            ordered.push(stored[idx].clone());
        }
        explorer.next();
    }

    if ordered.is_empty() {
        return (stored, false);
    }
    let complete = ordered.len() == stored.len();
    for (idx, child) in stored.into_iter().enumerate() {
        if !used[idx] {
            ordered.push(child);
        }
    }
    (ordered, complete)
}

/// `traverseWire` (`cxx:1626-1668`).
pub(super) fn traverse_wire(
    build: &mut BuildContext<'_>,
    wire: &Wire,
    parent_location: &TopLocLocation,
    face_id: FaceId,
    face: Option<&Face>,
    raw_triangulation: Option<&Arc<Triangulation>>,
) -> NodeId {
    let shape = wire.shape();
    let def_loc = parent_location.multiplied(shape.location());
    if let Some(existing) = find_existing(build, shape, NodeKind::Wire, &def_loc) {
        return existing;
    }
    let wire_id: WireId = build.storage.append_wire(WireDef::default());
    let node = wire_id.to_node_id();
    bind_located(build, shape, node, &def_loc);

    let (ordered_edges, complete_explorer) = order_extracted_wire_edges(wire, face);
    if !complete_explorer {
        build.has_warnings = true;
    }

    for child in ordered_edges {
        if !is_forward_child_type(ShapeType::Wire, child.shape_type()) {
            continue;
        }
        let edge_ori = child.orientation();
        if let Some(edge) = Edge::wrap(child) {
            let edge_id = traverse_edge(build, &edge, &def_loc);
            if edge_id.is_valid() && is_core_parity_orientation(edge_ori) {
                let coedge_id = build.storage.create_coedge_use(
                    wire_id,
                    edge_id,
                    face_id,
                    ParityOrientation::from_orientation(edge_ori),
                );
                if let Some(f) = face {
                    if let Some(pc) = curve_on_surface(&edge, f) {
                        let (first, last) = GeometryRegistry::global()
                            .pcurve_range_on_face(&edge.0, &f.0)
                            .unwrap_or_else(|| BRepTool::edge_parameters(&edge));
                        build
                            .storage
                            .bind_coedge_curve2d(coedge_id, pc, first, last);
                    }
                    // `BRep_Tool::PolygonOnSurface` (`cxx:1038`) -> CoEdgePolygon2DRep.
                    if let Some(poly2d) = BRepTool::polygon_on_surface(&edge, f) {
                        build.storage.bind_coedge_polygon2d(coedge_id, poly2d);
                    }
                    if let Some(tri) = raw_triangulation {
                        let reversed = edge_ori == Orientation::Reversed;
                        // Absolute L is face location from Triangulation(F, L)
                        // (`Populate.cxx:1045-1048`).
                        if let Some(poly_on_tri) = BRepTool::polygon_on_triangulation(
                            &edge,
                            tri,
                            f.0.location(),
                            reversed,
                        ) {
                            build
                                .storage
                                .bind_coedge_polygon_on_tri(coedge_id, poly_on_tri);
                        }
                    }
                }
            }
        }
    }

    let status = build
        .storage
        .canonicalize_wire_coedge_order_status(wire_id);
    if wire_order::is_wire_order_warning(status) {
        build.has_warnings = true;
    }
    node
}
