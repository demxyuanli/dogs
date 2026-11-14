//! `BRepGraphInc_Reconstruct` — incidence storage back to TopoDS.
//!
//! Source: `BRepGraphInc_Reconstruct.cxx` (`Node` `:140-459`,
//! `FaceWithCache` `:463+` topology path).
//!
//! Curve3D / Surface / Polygon3D / FaceTriangulation / PolygonOnTri use-records
//! are replayed (including PolygonOnSurface). LayerTopoSupplement attachments
//! are replayed via `replay_supplement_attachments`. SameParameter / SameRange
//! flags are aggregated from per-coedge derived state (`cxx:224-246`).

use std::collections::HashMap;

use occt_core::toploc::TopLocLocation;

use crate::abs::{Orientation, ShapeType};
use crate::builder::TopoBuilder;
use crate::shape::{Compound, Edge, Face, Shell, Solid, TopoShape, Wire};
use crate::tgeometry::GeometryRegistry;

use super::derived_state::{edge_is_degenerated, edge_same_range_and_parameter};
use super::graph::BRepGraph;
use super::node_id::{NodeId, NodeKind, NODE_KIND_COUNT};
use super::rep_id::RepKind;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, ShellId, SolidId, VertexId, WireId,
};

fn null_shape() -> TopoShape {
    TopoShape::new(ShapeType::Shape)
}

fn is_null_shape(shape: &TopoShape) -> bool {
    // Dogs has no TShape-null; ShapeType::Shape is the Reconstruct invalid sentinel.
    shape.shape_type() == ShapeType::Shape
}

/// `replaySupplementAttachments` (`Reconstruct.cxx:36-61`).
fn replay_supplement_attachments(graph: &BRepGraph, owner: NodeId, owner_shape: &mut TopoShape) {
    if is_null_shape(owner_shape) {
        return;
    }
    let attached = graph.layer_topo_supplement().attached_to(owner);
    if attached.is_empty() {
        return;
    }
    let bb = TopoBuilder::new();
    for &uid in attached {
        let Some(entry) = graph.layer_topo_supplement().find_by_uid(uid) else {
            continue;
        };
        if is_null_shape(&entry.shape) {
            continue;
        }
        bb.add(owner_shape, &entry.shape);
    }
}

/// `BRepGraphInc_Reconstruct::Cache` (`hxx:39-71`) — per-kind dense shape cache.
#[derive(Default)]
pub struct ReconstructCache {
    kinds: [HashMap<u32, TopoShape>; NODE_KIND_COUNT],
}

impl ReconstructCache {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Seek` (`hxx:62`).
    pub fn seek(&self, node: NodeId) -> Option<&TopoShape> {
        if !node.is_valid() {
            return None;
        }
        self.kinds[node.kind as usize].get(&node.index)
    }

    /// `Bind` (`hxx:65`).
    pub fn bind(&mut self, node: NodeId, shape: TopoShape) {
        if !node.is_valid() {
            return;
        }
        self.kinds[node.kind as usize].insert(node.index, shape);
    }

    pub fn is_bound(&self, node: NodeId) -> bool {
        self.seek(node).is_some()
    }
}

/// `BRepGraphInc_Reconstruct::Node` without shared cache (`cxx:132-136`).
pub fn reconstruct_node(graph: &BRepGraph, node: NodeId) -> TopoShape {
    let mut cache = ReconstructCache::new();
    reconstruct_node_cached(graph, node, &mut cache)
}

/// `BRepGraphInc_Reconstruct::Node` with shared cache (`cxx:140-459`).
pub fn reconstruct_node_cached(
    graph: &BRepGraph,
    node: NodeId,
    cache: &mut ReconstructCache,
) -> TopoShape {
    if !node.is_valid() {
        return null_shape();
    }
    if let Some(cached) = cache.seek(node) {
        return cached.clone();
    }

    let bb = TopoBuilder::new();
    let storage = graph.storage();
    let result = match node.kind {
        NodeKind::Vertex => {
            let id = VertexId::from_node_id(node);
            if !id.is_valid_in(storage.nb(NodeKind::Vertex)) {
                return null_shape();
            }
            let def = storage.vertex(id);
            bb.make_vertex(def.point, def.tolerance).0
        }
        NodeKind::Edge => reconstruct_edge(graph, EdgeId::from_node_id(node), cache),
        NodeKind::Wire => reconstruct_wire(graph, WireId::from_node_id(node), cache),
        NodeKind::Face => reconstruct_face(graph, FaceId::from_node_id(node), cache),
        NodeKind::Shell => {
            let id = ShellId::from_node_id(node);
            if !id.is_valid_in(storage.nb(NodeKind::Shell)) {
                return null_shape();
            }
            let mut shell = Shell::new();
            shell.set_free(true);
            for face_ref_id in &storage.shell_relations(id).face_ref_ids {
                let face_ref = storage.face_ref(*face_ref_id);
                if !face_ref.child_face_id.is_valid_in(storage.nb(NodeKind::Face)) {
                    continue;
                }
                let mut face = reconstruct_face(graph, face_ref.child_face_id, cache);
                if !is_null_shape(&face) {
                    face.set_orientation(face_ref.orientation.to_orientation());
                    bb.add(&mut shell.0, &face);
                }
            }
            shell.0
        }
        NodeKind::Solid => {
            let id = SolidId::from_node_id(node);
            if !id.is_valid_in(storage.nb(NodeKind::Solid)) {
                return null_shape();
            }
            let mut solid = Solid::new();
            solid.set_free(true);
            for shell_ref_id in &storage.solid_relations(id).shell_ref_ids {
                let shell_ref = storage.shell_ref(*shell_ref_id);
                if !shell_ref.child_shell_id.is_valid_in(storage.nb(NodeKind::Shell)) {
                    continue;
                }
                let mut shell =
                    reconstruct_node_cached(graph, shell_ref.child_shell_id.to_node_id(), cache);
                if !is_null_shape(&shell) {
                    shell.set_orientation(shell_ref.orientation.to_orientation());
                    bb.add(&mut solid.0, &shell);
                }
            }
            solid.0
        }
        NodeKind::Compound => {
            let id = CompoundId::from_node_id(node);
            if !id.is_valid_in(storage.nb(NodeKind::Compound)) {
                return null_shape();
            }
            let mut compound = Compound::new();
            compound.set_free(true);
            for child_ref_id in &storage.compound_relations(id).child_ref_ids {
                let child_ref = storage.child_ref(*child_ref_id);
                if !child_ref.child_node_id.is_valid() {
                    continue;
                }
                let mut child = reconstruct_node_cached(graph, child_ref.child_node_id, cache);
                if !is_null_shape(&child) {
                    child.set_orientation(child_ref.orientation.to_orientation());
                    if !child_ref.local_location.is_identity() {
                        child.set_location(&child_ref.local_location);
                    }
                    bb.add(&mut compound.0, &child);
                }
            }
            compound.0
        }
        NodeKind::CompSolid => {
            let id = CompSolidId::from_node_id(node);
            if !id.is_valid_in(storage.nb(NodeKind::CompSolid)) {
                return null_shape();
            }
            let mut cs = TopoShape::new(ShapeType::CompSolid);
            cs.set_free(true);
            for solid_ref_id in &storage.compsolid_relations(id).solid_ref_ids {
                let solid_ref = storage.solid_ref(*solid_ref_id);
                if !solid_ref.child_solid_id.is_valid_in(storage.nb(NodeKind::Solid)) {
                    continue;
                }
                let mut solid =
                    reconstruct_node_cached(graph, solid_ref.child_solid_id.to_node_id(), cache);
                if !is_null_shape(&solid) {
                    solid.set_orientation(solid_ref.orientation.to_orientation());
                    bb.add(&mut cs, &solid);
                }
            }
            cs
        }
        NodeKind::CoEdge | NodeKind::Product | NodeKind::Occurrence => {
            return null_shape();
        }
    };

    // Face / Edge replay inside their builders (`cxx:453-456` skips Face here;
    // Edge replays in `aBuildEdge` `:654`).
    let mut result = result;
    if !matches!(node.kind, NodeKind::Face | NodeKind::Edge) {
        replay_supplement_attachments(graph, node, &mut result);
    }

    cache.bind(node, result.clone());
    result
}

fn reconstruct_edge(graph: &BRepGraph, edge_id: EdgeId, cache: &mut ReconstructCache) -> TopoShape {
    let storage = graph.storage();
    if !edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
        return null_shape();
    }
    let node = edge_id.to_node_id();
    if let Some(cached) = cache.seek(node) {
        return cached.clone();
    }

    let bb = TopoBuilder::new();
    let def = storage.edge(edge_id);
    let reg = GeometryRegistry::global();

    // `cxx:187-222`: Degenerated, else MakeEdge(+Curve3D) then Range from use.
    let mut edge = if edge_is_degenerated(graph, edge_id) {
        let e = Edge::new();
        reg.set_degenerated(&e.0, true);
        e
    } else if def.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
        && !storage.is_rep_removed(RepKind::EdgeCurve3D, def.curve3d_rep_id.index)
    {
        let use_rec = storage.edge_curve3d_rep(def.curve3d_rep_id);
        if let Some(curve) = use_rec.curve.as_ref() {
            bb.make_edge(curve.clone(), use_rec.param_first, use_rec.param_last)
        } else {
            Edge::new()
        }
    } else {
        Edge::new()
    };
    edge.set_free(true);

    // `cxx:212-222` Range even when degenerated / null curve.
    if def.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
        && !storage.is_rep_removed(RepKind::EdgeCurve3D, def.curve3d_rep_id.index)
    {
        let use_rec = storage.edge_curve3d_rep(def.curve3d_rep_id);
        let mut ts = edge.0.tshape.write().expect("poisoned TShape lock");
        let core = ts.edge_core_mut();
        core.first = use_rec.param_first;
        core.last = use_rec.param_last;
    }

    // `MakeEdge(..., Tolerance)` / UpdateEdge Tol (`cxx:204`, aBuildEdge path).
    reg.set_edge_tolerance(&edge.0, def.tolerance);

    // `cxx:224-246`: SameRange/SameParameter from all coedges.
    let (same_range, same_parameter) = edge_same_range_and_parameter(graph, edge_id);
    reg.set_same_range(&edge.0, same_range);
    reg.set_same_parameter(&edge.0, same_parameter);

    if def.start_vertex_ref_id.is_valid() {
        let start_ref = storage.vertex_ref(def.start_vertex_ref_id);
        let mut vtx = reconstruct_node_cached(graph, start_ref.child_vertex_id.to_node_id(), cache);
        if !is_null_shape(&vtx) {
            vtx.set_orientation(Orientation::Forward);
            bb.add(&mut edge.0, &vtx);
        }
    }
    if def.end_vertex_ref_id.is_valid() {
        let end_ref = storage.vertex_ref(def.end_vertex_ref_id);
        let mut vtx = reconstruct_node_cached(graph, end_ref.child_vertex_id.to_node_id(), cache);
        if !is_null_shape(&vtx) {
            vtx.set_orientation(Orientation::Reversed);
            bb.add(&mut edge.0, &vtx);
        }
    }

    // Attach Polygon3D discretization via use record (`cxx:268-279`).
    if def.polygon3d_rep_id.is_valid_in(storage.nb_edge_polygons3d())
        && !storage.is_rep_removed(RepKind::EdgePolygon3D, def.polygon3d_rep_id.index)
    {
        if let Some(polygon) = storage
            .edge_polygon3d_rep(def.polygon3d_rep_id)
            .polygon
            .clone()
        {
            bb.update_edge_polygon3d(&edge, Some(polygon));
        }
    }

    let mut shape = edge.0;
    replay_supplement_attachments(graph, node, &mut shape);
    cache.bind(node, shape.clone());
    shape
}

fn reconstruct_wire(graph: &BRepGraph, wire_id: WireId, cache: &mut ReconstructCache) -> TopoShape {
    let storage = graph.storage();
    if !wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
        return null_shape();
    }
    let node = wire_id.to_node_id();
    if let Some(cached) = cache.seek(node) {
        return cached.clone();
    }

    let bb = TopoBuilder::new();
    let mut wire = Wire::new();
    wire.set_free(true);
    for coedge_id in &storage.wire_relations(wire_id).coedge_ids {
        let coedge = storage.coedge(*coedge_id);
        if !coedge.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
            continue;
        }
        let mut edge = reconstruct_edge(graph, coedge.child_edge_id, cache);
        if !is_null_shape(&edge) {
            edge.set_orientation(coedge.orientation.to_orientation());
            bb.add(&mut wire.0, &edge);
        }
    }
    let shape = wire.0;
    cache.bind(node, shape.clone());
    shape
}

fn reconstruct_face(graph: &BRepGraph, face_id: FaceId, cache: &mut ReconstructCache) -> TopoShape {
    let storage = graph.storage();
    if !face_id.is_valid_in(storage.nb(NodeKind::Face)) {
        return null_shape();
    }
    let node = face_id.to_node_id();
    if let Some(cached) = cache.seek(node) {
        return cached.clone();
    }

    let bb = TopoBuilder::new();
    let face_def = &storage.faces[face_id.index as usize];

    // `cxx:497-505`: MakeFace with SurfaceRep when present, else bare face.
    let mut face = if face_def.surface_rep_id.is_valid_in(storage.nb_face_surfaces()) {
        let use_rec = storage.face_surface_rep(face_def.surface_rep_id);
        if let Some(surf) = use_rec.surface.as_ref() {
            bb.make_face_with_tolerance(surf.clone(), &[], face_def.tolerance)
        } else {
            Face::new()
        }
    } else {
        Face::new()
    };
    face.set_free(true);

    // Attach triangulation via use record (`cxx:507-525`).
    let face_triangulation = if face_def
        .triangulation_rep_id
        .is_valid_in(storage.nb_face_triangulations())
        && !storage.is_rep_removed(
            RepKind::FaceTriangulation,
            face_def.triangulation_rep_id.index,
        ) {
        storage
            .face_triangulation_rep(face_def.triangulation_rep_id)
            .triangulation
            .clone()
    } else {
        None
    };
    if let Some(tri) = face_triangulation.clone() {
        bb.update_face_triangulation(&face, Some(tri), true);
    }

    for wire_ref_id in &storage.face_relations(face_id).wire_ref_ids {
        let wire_ref = storage.wire_ref(*wire_ref_id);
        if !wire_ref.child_wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
            continue;
        }
        let mut wire = reconstruct_wire(graph, wire_ref.child_wire_id, cache);
        if !is_null_shape(&wire) {
            wire.set_orientation(wire_ref.orientation.to_orientation());
            bb.add(&mut face.0, &wire);
        }
    }

    // Attach PolygonOnSurface + PolygonOnTriangulation for face coedges
    // (`cxx:820-898` subset).
    let face_surface = if face_def.surface_rep_id.is_valid_in(storage.nb_face_surfaces()) {
        storage
            .face_surface_rep(face_def.surface_rep_id)
            .surface
            .clone()
    } else {
        None
    };
    if let Some(surf) = face_surface {
        attach_coedge_polygons_on_surface(graph, face_id, &surf, cache, &bb);
    }
    if let Some(tri) = face_triangulation {
        attach_coedge_polygons_on_tri(graph, face_id, &tri, cache, &bb);
    }

    let mut shape = face.0;
    // `FaceWithCache` replay (`cxx:950-953`).
    replay_supplement_attachments(graph, node, &mut shape);
    cache.bind(node, shape.clone());
    shape
}

/// Face-coedge PolygonOnSurface replay (`Reconstruct.cxx:820-857` subset).
fn attach_coedge_polygons_on_surface(
    graph: &BRepGraph,
    face_id: FaceId,
    surface: &std::sync::Arc<dyn occt_geom::Surface>,
    cache: &mut ReconstructCache,
    bb: &TopoBuilder,
) {
    let storage = graph.storage();
    for wire_ref_id in &storage.face_relations(face_id).wire_ref_ids {
        let wire_ref = storage.wire_ref(*wire_ref_id);
        if !wire_ref.child_wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
            continue;
        }
        for &coedge_id in &storage.wire_relations(wire_ref.child_wire_id).coedge_ids {
            attach_one_coedge_polygon_on_surface(graph, coedge_id, face_id, surface, cache, bb);
        }
    }
}

fn attach_one_coedge_polygon_on_surface(
    graph: &BRepGraph,
    coedge_id: CoEdgeId,
    face_id: FaceId,
    surface: &std::sync::Arc<dyn occt_geom::Surface>,
    cache: &mut ReconstructCache,
    bb: &TopoBuilder,
) {
    let storage = graph.storage();
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
        || storage.is_node_removed(coedge_id.to_node_id())
    {
        return;
    }
    let coedge = storage.coedge(coedge_id);
    if coedge.face_id != face_id {
        return;
    }
    if !coedge
        .polygon2d_rep_id
        .is_valid_in(storage.nb_coedge_polygons2d())
        || storage.is_rep_removed(RepKind::CoEdgePolygon2D, coedge.polygon2d_rep_id.index)
    {
        return;
    }
    let Some(polygon) = storage
        .coedge_polygon2d_rep(coedge.polygon2d_rep_id)
        .polygon
        .clone()
    else {
        return;
    };
    if !coedge.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
        return;
    }
    let edge_shape = reconstruct_edge(graph, coedge.child_edge_id, cache);
    if is_null_shape(&edge_shape) {
        return;
    }
    let Some(edge) = Edge::wrap(edge_shape) else {
        return;
    };
    // `cxx:855`: absolute L is identity `TopLoc_Location()`.
    bb.update_edge_polygons_on_surface_at(
        &edge,
        polygon,
        None,
        surface.clone(),
        TopLocLocation::identity(),
    );
}

/// Face-coedge PolygonOnTriangulation replay (`Reconstruct.cxx:860-900` subset).
fn attach_coedge_polygons_on_tri(
    graph: &BRepGraph,
    face_id: FaceId,
    triangulation: &std::sync::Arc<occt_core::poly::Triangulation>,
    cache: &mut ReconstructCache,
    bb: &TopoBuilder,
) {
    let storage = graph.storage();
    for wire_ref_id in &storage.face_relations(face_id).wire_ref_ids {
        let wire_ref = storage.wire_ref(*wire_ref_id);
        if !wire_ref.child_wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
            continue;
        }
        for &coedge_id in &storage.wire_relations(wire_ref.child_wire_id).coedge_ids {
            attach_one_coedge_polygon_on_tri(
                graph,
                coedge_id,
                face_id,
                triangulation,
                cache,
                bb,
            );
        }
    }
}

fn attach_one_coedge_polygon_on_tri(
    graph: &BRepGraph,
    coedge_id: CoEdgeId,
    face_id: FaceId,
    triangulation: &std::sync::Arc<occt_core::poly::Triangulation>,
    cache: &mut ReconstructCache,
    bb: &TopoBuilder,
) {
    let storage = graph.storage();
    if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
        || storage.is_node_removed(coedge_id.to_node_id())
    {
        return;
    }
    let coedge = storage.coedge(coedge_id);
    if coedge.face_id != face_id {
        return;
    }
    if !coedge
        .polygon_on_tri_rep_id
        .is_valid_in(storage.nb_coedge_polygons_on_tri())
        || storage.is_rep_removed(
            RepKind::CoEdgePolygonOnTri,
            coedge.polygon_on_tri_rep_id.index,
        )
    {
        return;
    }
    let Some(polygon) = storage
        .coedge_polygon_on_tri_rep(coedge.polygon_on_tri_rep_id)
        .polygon
        .clone()
    else {
        return;
    };
    if !coedge.child_edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
        return;
    }
    let edge_shape = reconstruct_edge(graph, coedge.child_edge_id, cache);
    if is_null_shape(&edge_shape) {
        return;
    }
    let Some(edge) = Edge::wrap(edge_shape) else {
        return;
    };
    // `cxx:888-896`: absolute L is identity `TopLoc_Location()`.
    bb.update_edge_polygon_on_triangulation_at(
        &edge,
        polygon,
        triangulation.clone(),
        TopLocLocation::identity(),
    );
}

/// Reconstruct the Populate root node when present; otherwise the first Solid.
pub fn reconstruct_root(graph: &BRepGraph) -> TopoShape {
    if graph.root().is_valid() {
        return reconstruct_node(graph, graph.root());
    }
    if graph.nb_solids() > 0 {
        return reconstruct_node(graph, SolidId::start().to_node_id());
    }
    if graph.nb_faces() > 0 {
        return reconstruct_node(graph, FaceId::start().to_node_id());
    }
    null_shape()
}
