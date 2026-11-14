//! `BRepGraph_Transform` — graph-to-graph geometric transform.
//!
//! Source: `BRepGraph_Transform.hxx` / `.cxx` (~801 lines).
//! MoveRef / location composition via `TopLocLocation::multiplied`.
//!
//! Self-copy `applyMeshCopy(graph, graph)` aliasing path for inplace
//! MeshPolicy::Copy under location-only mode uses cache clear only
//! (`cxx:652-655` / `:184-236` subset).

use std::sync::Arc;

use occt_core::gp::{GpDir, GpPnt2d, GpTrsf, TrsfForm};
use occt_core::poly::{Polygon3D, Triangulation};
use occt_core::toploc::TopLocLocation;
use occt_geom::{Curve, Surface};

use super::copy::{self, GeomPolicy, MeshPolicy};
use super::graph::BRepGraph;
use super::node_id::NodeKind;
use super::rep_id::RepKind;
use super::tool;
use super::{
    ChildRefId, CoEdgeId, EdgeId, FaceId, NodeId, OccurrenceRefId, ProductId, VertexId,
};

/// `TopLoc_Location::ScalePrec()` (`TopLoc_Location.hxx:157`).
const SCALE_PREC: f64 = 1.0e-14;

#[derive(Clone, Copy, Default)]
struct GraphCounts {
    nb_vertices: u32,
    nb_edges: u32,
    nb_coedges: u32,
    nb_faces: u32,
    nb_products: u32,
}

fn graph_counts(graph: &BRepGraph) -> GraphCounts {
    let s = graph.storage();
    GraphCounts {
        nb_vertices: s.nb(NodeKind::Vertex),
        nb_edges: s.nb(NodeKind::Edge),
        nb_coedges: s.nb(NodeKind::CoEdge),
        nb_faces: s.nb(NodeKind::Face),
        nb_products: s.nb(NodeKind::Product),
    }
}

fn is_in_copied_range_vertex(id: VertexId, counts: &GraphCounts) -> bool {
    id.index >= counts.nb_vertices
}
fn is_in_copied_range_edge(id: EdgeId, counts: &GraphCounts) -> bool {
    id.index >= counts.nb_edges
}
fn is_in_copied_range_coedge(id: CoEdgeId, counts: &GraphCounts) -> bool {
    id.index >= counts.nb_coedges
}
fn is_in_copied_range_face(id: FaceId, counts: &GraphCounts) -> bool {
    id.index >= counts.nb_faces
}
fn is_in_copied_range_product(id: ProductId, counts: &GraphCounts) -> bool {
    id.index >= counts.nb_products
}

/// Transform triangulation nodes / UV / normals / winding (`cxx:121-169`).
fn transform_triangulation(
    tri: &mut Triangulation,
    trsf: &GpTrsf,
    surf: Option<&dyn Surface>,
) {
    let scale = trsf.scale_factor().abs();
    let defl = tri.deflection() * scale;
    tri.set_deflection(defl);

    for p in &mut tri.nodes {
        *p = p.transformed(trsf);
    }

    // UV reparam via `Geom_Surface::ParametricTransformation` (`cxx:135-147`).
    if let (Some(uv), Some(surface)) = (tri.uv_nodes.as_mut(), surf) {
        if !uv.is_empty() {
            let uv_trsf = surface.parametric_transformation(trsf);
            if uv_trsf.form() != TrsfForm::Identity {
                for (u, v) in uv.iter_mut() {
                    let p = uv_trsf.transforms(&GpPnt2d::new(*u, *v));
                    *u = p.x();
                    *v = p.y();
                }
            }
        }
    }

    if let Some(normals) = tri.normals.as_mut() {
        for n in normals {
            if let Ok(mut dir) = GpDir::new(n.x(), n.y(), n.z()) {
                dir.transform(trsf);
                *n = occt_core::gp::GpPnt::new(dir.x(), dir.y(), dir.z());
            }
        }
    }

    if trsf.is_negative() {
        for t in &mut tri.triangles {
            std::mem::swap(&mut t.n1, &mut t.n2);
        }
    }
}

fn transform_polygon3d(poly: &mut Polygon3D, trsf: &GpTrsf) {
    poly.deflection *= trsf.scale_factor().abs();
    for p in &mut poly.nodes {
        *p = p.transformed(trsf);
    }
}

/// `transformExistingMesh` (`cxx:184-236`).
fn transform_existing_mesh(
    graph: &mut BRepGraph,
    counts: &GraphCounts,
    trsf: &GpTrsf,
    do_transform: bool,
) {
    let nb_faces = graph.storage().nb(NodeKind::Face);
    for i in 0..nb_faces {
        let face_id = FaceId::new(i);
        if !is_in_copied_range_face(face_id, counts) {
            continue;
        }
        if do_transform {
            if let Some(tri_arc) = graph
                .mesh()
                .persistent()
                .faces()
                .triangulation(face_id)
                .cloned()
            {
                // `cxx:200`: `BRepGraph_Tool::Face::Surface(theGraph, aFaceId)`.
                let surf = tool::Face::surface(graph, face_id);
                let mut tri = (*tri_arc).clone();
                transform_triangulation(&mut tri, trsf, surf.as_deref());
                graph
                    .editor_gen()
                    .faces()
                    .set_persistent_triangulation(face_id, Some(Arc::new(tri)));
            }
        }
        graph.mesh_mut().faces().clear(face_id);
    }

    let nb_edges = graph.storage().nb(NodeKind::Edge);
    for i in 0..nb_edges {
        let edge_id = EdgeId::new(i);
        if !is_in_copied_range_edge(edge_id, counts) {
            continue;
        }
        if do_transform {
            if let Some(poly_arc) = graph
                .mesh()
                .persistent()
                .edges()
                .polygon3d(edge_id)
                .cloned()
            {
                let mut poly = (*poly_arc).clone();
                transform_polygon3d(&mut poly, trsf);
                graph
                    .editor_gen()
                    .edges()
                    .set_persistent_polygon3d(edge_id, Some(Arc::new(poly)));
            }
        }
        graph.mesh_mut().edges().clear(edge_id);
    }

    let nb_coedges = graph.storage().nb(NodeKind::CoEdge);
    for i in 0..nb_coedges {
        let coedge_id = CoEdgeId::new(i);
        if !is_in_copied_range_coedge(coedge_id, counts) {
            continue;
        }
        if do_transform {
            let rep_id = graph.storage().coedge(coedge_id).polygon_on_tri_rep_id;
            if rep_id.is_valid_in(graph.storage().nb_coedge_polygons_on_tri())
                && !graph
                    .storage()
                    .is_rep_removed(RepKind::CoEdgePolygonOnTri, rep_id.index)
            {
                if let Some(poly) = graph
                    .storage()
                    .coedge_polygon_on_tri_rep(rep_id)
                    .polygon
                    .clone()
                {
                    let mut p = (*poly).clone();
                    p.set_deflection(p.deflection() * trsf.scale_factor().abs());
                    graph
                        .editor_gen()
                        .coedges()
                        .set_persistent_polygon_on_tri(coedge_id, Some(Arc::new(p)));
                }
            }
        }
        graph.mesh_mut().coedges().clear(coedge_id);
    }
}

/// Persistent mesh copy + optional transform (`cxx:248-408`) for append path.
///
/// Coedge Polygon2D / PolygonOnTri copied from storage reps (PersistentView
/// has no CoEdges accessor yet).
fn apply_mesh_copy_from_storage(
    source: &BRepGraph,
    dest: &mut BRepGraph,
    trsf: &GpTrsf,
    do_transform: bool,
) {
    let nb_faces = source.storage().nb(NodeKind::Face);
    for i in 0..nb_faces {
        let face_id = FaceId::new(i);
        dest.mesh_mut().faces().clear(face_id);
        let src_tri = source
            .mesh()
            .persistent()
            .faces()
            .triangulation(face_id)
            .cloned();
        if let Some(src) = src_tri {
            let mut tri = (*src).clone();
            if do_transform {
                // `cxx:288-289`: `BRepGraph_Tool::Face::Surface(theDest, aFaceId)`.
                let surf = tool::Face::surface(dest, face_id);
                transform_triangulation(&mut tri, trsf, surf.as_deref());
            }
            dest.editor_gen()
                .faces()
                .set_persistent_triangulation(face_id, Some(Arc::new(tri)));
        }
    }

    let nb_edges = source.storage().nb(NodeKind::Edge);
    for i in 0..nb_edges {
        let edge_id = EdgeId::new(i);
        if let Some(src) = source
            .mesh()
            .persistent()
            .edges()
            .polygon3d(edge_id)
            .cloned()
        {
            let mut poly = (*src).clone();
            if do_transform {
                transform_polygon3d(&mut poly, trsf);
            }
            dest.editor_gen()
                .edges()
                .set_persistent_polygon3d(edge_id, Some(Arc::new(poly)));
        }
        dest.mesh_mut().edges().clear(edge_id);
    }

    let nb_coedges = source.storage().nb(NodeKind::CoEdge);
    for i in 0..nb_coedges {
        let coedge_id = CoEdgeId::new(i);
        let poly2d_id = source.storage().coedge(coedge_id).polygon2d_rep_id;
        if poly2d_id.is_valid_in(source.storage().nb_coedge_polygons2d())
            && !source
                .storage()
                .is_rep_removed(RepKind::CoEdgePolygon2D, poly2d_id.index)
        {
            if let Some(poly) = source
                .storage()
                .coedge_polygon2d_rep(poly2d_id)
                .polygon
                .clone()
            {
                dest.editor_gen()
                    .coedges()
                    .set_persistent_polygon2d(coedge_id, Some(Arc::new((*poly).clone())));
            }
        }
        let on_tri_id = source.storage().coedge(coedge_id).polygon_on_tri_rep_id;
        if on_tri_id.is_valid_in(source.storage().nb_coedge_polygons_on_tri())
            && !source
                .storage()
                .is_rep_removed(RepKind::CoEdgePolygonOnTri, on_tri_id.index)
        {
            if let Some(poly) = source
                .storage()
                .coedge_polygon_on_tri_rep(on_tri_id)
                .polygon
                .clone()
            {
                let mut p = (*poly).clone();
                if do_transform {
                    p.set_deflection(p.deflection() * trsf.scale_factor().abs());
                }
                dest.editor_gen()
                    .coedges()
                    .set_persistent_polygon_on_tri(coedge_id, Some(Arc::new(p)));
            }
        }
        dest.mesh_mut().coedges().clear(coedge_id);
    }
}

/// Geometry-level transform (`cxx:416-481`) for inplace / full-graph range.
fn apply_geometry_transform_all(graph: &mut BRepGraph, trsf: &GpTrsf, copy_mesh: bool) {
    let nb_vertices = graph.storage().nb(NodeKind::Vertex);
    for i in 0..nb_vertices {
        let vert_id = VertexId::new(i);
        if graph.storage().is_node_removed(vert_id.to_node_id()) {
            continue;
        }
        let pnt = graph.storage().vertex(vert_id).point.transformed(trsf);
        graph.editor_gen().vertices().set_point(vert_id, pnt);
    }

    let nb_faces = graph.storage().nb(NodeKind::Face);
    for i in 0..nb_faces {
        let face_id = FaceId::new(i);
        if graph.storage().is_node_removed(face_id.to_node_id()) {
            continue;
        }
        if tool::face::has_surface(graph, face_id) {
            if let Some(surf) = tool::face::surface(graph, face_id) {
                let transformed: Arc<dyn Surface> = Arc::from(surf.transformed(trsf));
                graph
                    .editor_gen()
                    .faces()
                    .set_surface(face_id, Some(transformed));
            }
        }
        if !copy_mesh {
            graph
                .editor_gen()
                .faces()
                .clear_persistent_triangulation(face_id);
            graph.mesh_mut().faces().clear(face_id);
        }
    }

    let nb_edges = graph.storage().nb(NodeKind::Edge);
    for i in 0..nb_edges {
        let edge_id = EdgeId::new(i);
        if graph.storage().is_node_removed(edge_id.to_node_id()) {
            continue;
        }
        if tool::edge::has_curve(graph, edge_id) {
            if let Some(curve) = tool::edge::curve(graph, edge_id) {
                let (first, last) = tool::edge::range(graph, edge_id);
                let transformed: Arc<dyn Curve> = Arc::from(curve.transformed(trsf));
                graph
                    .editor_gen()
                    .edges()
                    .set_curve(edge_id, Some(transformed), first, last);
            }
        }
        if !copy_mesh {
            graph.mesh_mut().edges().clear(edge_id);
        }
    }

    if copy_mesh {
        let counts = GraphCounts::default();
        transform_existing_mesh(graph, &counts, trsf, true);
    }
}

/// `applyGeometryTransformInCopiedRange` (`cxx:483-554`).
fn apply_geometry_transform_in_copied_range(
    graph: &mut BRepGraph,
    counts: &GraphCounts,
    trsf: &GpTrsf,
    copy_mesh: bool,
) {
    let nb_vertices = graph.storage().nb(NodeKind::Vertex);
    for i in 0..nb_vertices {
        let vert_id = VertexId::new(i);
        if !is_in_copied_range_vertex(vert_id, counts)
            || graph.storage().is_node_removed(vert_id.to_node_id())
        {
            continue;
        }
        let pnt = graph.storage().vertex(vert_id).point.transformed(trsf);
        graph.editor_gen().vertices().set_point(vert_id, pnt);
    }

    let nb_faces = graph.storage().nb(NodeKind::Face);
    for i in 0..nb_faces {
        let face_id = FaceId::new(i);
        if !is_in_copied_range_face(face_id, counts)
            || graph.storage().is_node_removed(face_id.to_node_id())
        {
            continue;
        }
        if tool::face::has_surface(graph, face_id) {
            if let Some(surf) = tool::face::surface(graph, face_id) {
                let transformed: Arc<dyn Surface> = Arc::from(surf.transformed(trsf));
                graph
                    .editor_gen()
                    .faces()
                    .set_surface(face_id, Some(transformed));
            }
        }
        if !copy_mesh {
            graph
                .editor_gen()
                .faces()
                .clear_persistent_triangulation(face_id);
            graph.mesh_mut().faces().clear(face_id);
        }
    }

    let nb_edges = graph.storage().nb(NodeKind::Edge);
    for i in 0..nb_edges {
        let edge_id = EdgeId::new(i);
        if !is_in_copied_range_edge(edge_id, counts)
            || graph.storage().is_node_removed(edge_id.to_node_id())
        {
            continue;
        }
        if tool::edge::has_curve(graph, edge_id) {
            if let Some(curve) = tool::edge::curve(graph, edge_id) {
                let (first, last) = tool::edge::range(graph, edge_id);
                let transformed: Arc<dyn Curve> = Arc::from(curve.transformed(trsf));
                graph
                    .editor_gen()
                    .edges()
                    .set_curve(edge_id, Some(transformed), first, last);
            }
        }
        if !copy_mesh {
            graph.mesh_mut().edges().clear(edge_id);
        }
    }

    if copy_mesh {
        transform_existing_mesh(graph, counts, trsf, true);
    }
}

/// `applyLocationTransform` (`cxx:560-579`).
fn apply_location_transform(graph: &mut BRepGraph, trsf: &GpTrsf) {
    let loc = TopLocLocation::composed(trsf, TopLocLocation::identity());
    let products: Vec<ProductId> = graph.storage().root_product_ids.clone();
    for product_id in products {
        if !product_id.is_valid_in(graph.storage().nb(NodeKind::Product))
            || graph.storage().is_node_removed(product_id.to_node_id())
        {
            continue;
        }
        let refs: Vec<OccurrenceRefId> = graph
            .storage()
            .product_relations(product_id)
            .occurrence_ref_ids
            .clone();
        for ref_id in refs {
            if !ref_id.is_valid_in(graph.storage().nb_occurrence_refs())
                || graph.storage().is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let old_loc = graph.storage().occurrence_ref(ref_id).local_location.clone();
            let new_loc = loc.multiplied(&old_loc);
            graph
                .editor_gen()
                .occurrences()
                .set_ref_local_location(ref_id, new_loc);
        }
    }
}

/// `applyLocationTransformInCopiedRange` (`cxx:583-601`).
fn apply_location_transform_in_copied_range(
    graph: &mut BRepGraph,
    counts: &GraphCounts,
    trsf: &GpTrsf,
) {
    let loc = TopLocLocation::composed(trsf, TopLocLocation::identity());
    let products: Vec<ProductId> = graph.storage().root_product_ids.clone();
    for product_id in products {
        if !product_id.is_valid_in(graph.storage().nb(NodeKind::Product))
            || !is_in_copied_range_product(product_id, counts)
            || graph.storage().is_node_removed(product_id.to_node_id())
        {
            continue;
        }
        let refs: Vec<OccurrenceRefId> = graph
            .storage()
            .product_relations(product_id)
            .occurrence_ref_ids
            .clone();
        for ref_id in refs {
            if !ref_id.is_valid_in(graph.storage().nb_occurrence_refs())
                || graph.storage().is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let old_loc = graph.storage().occurrence_ref(ref_id).local_location.clone();
            let new_loc = loc.multiplied(&old_loc);
            graph
                .editor_gen()
                .occurrences()
                .set_ref_local_location(ref_id, new_loc);
        }
    }
}

fn needs_geom_modif(trsf: &GpTrsf, geom_policy: GeomPolicy) -> bool {
    let is_negative = trsf.is_negative();
    let is_scaled = (trsf.scale_factor().abs() - 1.0).abs() > SCALE_PREC;
    geom_policy == GeomPolicy::Copy || is_negative || is_scaled
}

/// `BRepGraph_Transform::Perform` external path (`cxx:605-680`).
///
/// Self-transform uses [`perform_inplace`].
pub fn perform(
    source: &BRepGraph,
    target: &mut BRepGraph,
    trsf: &GpTrsf,
    geom_policy: GeomPolicy,
    mesh_policy: MeshPolicy,
) -> bool {
    if source.is_empty() {
        return false;
    }

    let use_geom_modif = needs_geom_modif(trsf, geom_policy);
    if use_geom_modif && geom_policy == GeomPolicy::Drop {
        return false;
    }
    if use_geom_modif && mesh_policy == MeshPolicy::Share {
        return false;
    }

    let do_copy_mesh = mesh_policy == MeshPolicy::Copy;
    let target_counts = graph_counts(target);

    if !copy::perform(
        source,
        target,
        geom_policy,
        mesh_policy,
        copy::CachePolicy::Drop,
    ) {
        return false;
    }

    if use_geom_modif {
        apply_geometry_transform_in_copied_range(target, &target_counts, trsf, do_copy_mesh);
        // When target was empty, Copy already cloned mesh; transform_existing_mesh
        // above rewrites the copied range. When appending into a non-empty target,
        // Copy ensure* may Share/Drop mesh — re-copy from source if needed.
        if do_copy_mesh && target_counts.nb_faces > 0 {
            apply_mesh_copy_from_storage(source, target, trsf, true);
        }
    } else {
        apply_location_transform_in_copied_range(target, &target_counts, trsf);
        if do_copy_mesh {
            transform_existing_mesh(target, &target_counts, trsf, false);
        }
    }
    true
}

/// Self-transform in-place (`cxx:643-657`).
pub fn perform_inplace(
    graph: &mut BRepGraph,
    trsf: &GpTrsf,
    geom_policy: GeomPolicy,
    mesh_policy: MeshPolicy,
) -> bool {
    if graph.is_empty() {
        return false;
    }
    let use_geom_modif = needs_geom_modif(trsf, geom_policy);
    if use_geom_modif && geom_policy == GeomPolicy::Drop {
        return false;
    }
    if use_geom_modif && mesh_policy == MeshPolicy::Share {
        return false;
    }
    let do_copy_mesh = mesh_policy == MeshPolicy::Copy;
    if use_geom_modif {
        apply_geometry_transform_all(graph, trsf, do_copy_mesh);
    } else {
        apply_location_transform(graph, trsf);
        if do_copy_mesh {
            // Location-only: mesh stays in entity frame (`cxx:652-655`).
            // Clear runtime cache for all entities (transformExistingMesh doTransform=false).
            let counts = GraphCounts::default();
            transform_existing_mesh(graph, &counts, trsf, false);
        }
    }
    true
}

/// `BRepGraph_Transform::TransformNode` (`cxx:684-755`).
pub fn transform_node(
    source: &BRepGraph,
    target: &mut BRepGraph,
    node: NodeId,
    trsf: &GpTrsf,
    geom_policy: GeomPolicy,
    mesh_policy: MeshPolicy,
) -> NodeId {
    if source.is_empty() {
        return NodeId::default();
    }

    let is_negative = trsf.is_negative();
    let is_scaled = (trsf.scale_factor().abs() - 1.0).abs() > SCALE_PREC;
    let is_placement = matches!(node.kind, NodeKind::Product | NodeKind::Occurrence);
    let use_geom_modif =
        !is_placement || geom_policy == GeomPolicy::Copy || is_negative || is_scaled;

    if use_geom_modif && geom_policy == GeomPolicy::Drop {
        return NodeId::default();
    }
    if use_geom_modif && mesh_policy == MeshPolicy::Share {
        return NodeId::default();
    }
    if use_geom_modif && is_placement {
        return NodeId::default();
    }

    let target_counts = graph_counts(target);
    let root_id = copy::copy_node(
        source,
        target,
        node,
        geom_policy,
        mesh_policy,
        copy::CachePolicy::Drop,
    );
    if !root_id.is_valid() {
        return NodeId::default();
    }

    let do_copy_mesh = mesh_policy == MeshPolicy::Copy;
    if use_geom_modif {
        apply_geometry_transform_in_copied_range(target, &target_counts, trsf, do_copy_mesh);
    } else {
        apply_location_transform_in_copied_range(target, &target_counts, trsf);
        if do_copy_mesh {
            transform_existing_mesh(target, &target_counts, trsf, false);
        }
    }
    root_id
}

/// `MoveRef(ChildRefId)` (`cxx:759-778`).
pub fn move_child_ref(graph: &mut BRepGraph, ref_id: ChildRefId, trsf: &GpTrsf) -> bool {
    if (trsf.scale_factor().abs() - 1.0).abs() > SCALE_PREC {
        return false;
    }
    if !ref_id.is_valid_in(graph.storage().nb_child_refs())
        || graph.storage().is_ref_removed(ref_id.to_ref_id())
    {
        return false;
    }
    let loc = TopLocLocation::composed(trsf, TopLocLocation::identity());
    let old_loc = graph.storage().child_ref(ref_id).local_location.clone();
    graph
        .editor_gen()
        .set_child_ref_local_location(ref_id, loc.multiplied(&old_loc));
    true
}

/// `MoveRef(OccurrenceRefId)` (`cxx:782-801`).
pub fn move_occurrence_ref(
    graph: &mut BRepGraph,
    ref_id: OccurrenceRefId,
    trsf: &GpTrsf,
) -> bool {
    if (trsf.scale_factor().abs() - 1.0).abs() > SCALE_PREC {
        return false;
    }
    if !ref_id.is_valid_in(graph.storage().nb_occurrence_refs())
        || graph.storage().is_ref_removed(ref_id.to_ref_id())
    {
        return false;
    }
    let loc = TopLocLocation::composed(trsf, TopLocLocation::identity());
    let old_loc = graph.storage().occurrence_ref(ref_id).local_location.clone();
    graph
        .editor_gen()
        .occurrences()
        .set_ref_local_location(ref_id, loc.multiplied(&old_loc));
    true
}
