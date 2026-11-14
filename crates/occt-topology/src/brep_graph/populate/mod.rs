//! `BRepGraphInc_Populate` — TopoDS -> incidence storage.
//!
//! Source: `BRepGraphInc_Populate.cxx` (`Perform` `:1835-1854`,
//! `traverseTopology` `:1735-1759`, `registerTopology` `:1688-1716`,
//! `traverseSolid`/`Shell`/`Wire`/`Edge` / `enqueueFace` / vertex register).
//!
//! **Ported (partial)**: FullHierarchy walk that allocates Solid/Shell/Face/
//! Wire/Edge/Vertex defs with TShape+Location dedup, AttachShell/Face/Wire refs,
//! CreateCoEdgeUse, Start/End VertexRef, Flattened Append, NaturalBound
//! synthesis via BoundaryBuilder, LayerTopo Supplement, and wire-order
//! canonicalize.

mod face_build;
mod supplement;

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::gp::GpDir;
use occt_core::gp::GpPnt;
use occt_core::poly::{Polygon3D, Triangulation};
use occt_core::toploc::TopLocLocation;
use occt_geom::{Curve, Surface};

use crate::abs::{Orientation, ShapeType};
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Shell, Solid, TopoShape, Vertex, Wire};
use crate::topo_tools::{edge_vertices, shape_map_key, ShapeMapKey};

use super::definition::{EdgeDef, ShellDef, SolidDef, VertexDef};
use super::graph::{BRepGraph, BuildStatus};
use super::layer_topo_supplement::LayerTopoSupplement;
use super::node_id::{NodeId, NodeKind};
use super::parity_orientation::ParityOrientation;
use super::storage::Storage;
use super::{EdgeId, FaceId, ShellId, SolidId, VertexId};

use face_build::{enqueue_face, traverse_wire};
use supplement::{attach_non_core_container_child, attach_supplement};

/// `TopologyBuildMode` (`cxx:563-567`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum TopologyBuildMode {
    FullHierarchy,
    Flattened,
}

/// `BuildContext` (`cxx:569-601`) — reduced to storage + dedup map + mode.
pub(super) struct BuildContext<'a> {
    pub(super) storage: &'a mut Storage,
    pub(super) supplement: &'a mut LayerTopoSupplement,
    mode: TopologyBuildMode,
    /// `LocatedNodeIndex` / `FindDefinitionByShape` stand-in keyed by
    /// `definitionShapeKey` (`cxx:616-622`).
    pub(super) located: HashMap<ShapeMapKey, NodeId>,
    /// Flattened appended roots (`AppendedRoots` `cxx:573`).
    appended_roots: Option<&'a mut Vec<NodeId>>,
    /// `UnsupportedNaturalBoundary` / wire-order warnings (`cxx:1791-1804`).
    pub(super) has_warnings: bool,
}

/// `TopoDS_Iterator(shape, false, false)` — stored relative children.
pub(super) fn raw_children(shape: &TopoShape) -> Vec<TopoShape> {
    shape
        .tshape
        .read()
        .expect("poisoned TShape lock")
        .children
        .clone()
}

/// `definitionShapeKey` (`cxx:616-622`).
fn definition_shape_key(shape: &TopoShape, definition_location: &TopLocLocation) -> TopoShape {
    let mut key = shape.clone();
    key.set_location(definition_location);
    key
}

/// `isCoreParityOrientation` — Forward/Reversed only.
pub(crate) fn is_core_parity_orientation(ori: Orientation) -> bool {
    matches!(ori, Orientation::Forward | Orientation::Reversed)
}

/// Bake definition-location into curve geometry (`applyDefinitionLocation`).
fn bake_curve(curve: &Arc<dyn Curve>, loc: &TopLocLocation) -> Arc<dyn Curve> {
    if loc.is_identity() {
        return curve.clone();
    }
    Arc::from(curve.transformed(&loc.transformation()))
}

/// Bake definition-location into surface geometry (`applyDefinitionLocation`).
pub(super) fn bake_surface(surface: &Arc<dyn Surface>, loc: &TopLocLocation) -> Arc<dyn Surface> {
    if loc.is_identity() {
        return surface.clone();
    }
    Arc::from(surface.transformed(&loc.transformation()))
}

/// `applyDefinitionLocationToPolygon3D` (`Populate.cxx:449-481`).
///
/// Callers pass `theParentLocation * aPoly3DLoc` from
/// `BRep_Tool::Polygon3D` (`cxx:1014-1017`).
pub(super) fn bake_polygon3d(
    polygon: &Arc<Polygon3D>,
    loc: &TopLocLocation,
) -> Arc<Polygon3D> {
    if loc.is_identity() {
        return polygon.clone();
    }
    let trsf = loc.transformation();
    let nodes: Vec<GpPnt> = polygon
        .nodes
        .iter()
        .map(|p| p.transformed(&trsf))
        .collect();
    let mut out = Polygon3D::new(nodes);
    if let Some(ref params) = polygon.params {
        out = out.with_params(params.clone());
    }
    if let Some(ref normals) = polygon.normals {
        out = out.with_normals(normals.clone());
    }
    out.deflection = polygon.deflection;
    out.is_closed = polygon.is_closed;
    Arc::new(out)
}

/// `applyDefinitionLocationToTriangulation` (`Populate.cxx:494-538`).
///
/// Always returns a fresh copy (OCCT `Copy()`). Location out-arg of
/// `BRep_Tool::Triangulation` is `theFace.Location()` (`BRep_Tool.cxx:150`),
/// already folded into the caller's `definitionLocation`.
pub(super) fn bake_triangulation(
    triangulation: &Arc<Triangulation>,
    loc: &TopLocLocation,
) -> Arc<Triangulation> {
    let mut copy = (**triangulation).clone();
    if loc.is_identity() {
        return Arc::new(copy);
    }
    let trsf = loc.transformation();
    copy.set_deflection(copy.deflection() * trsf.scale_factor().abs());
    for node in &mut copy.nodes {
        *node = node.transformed(&trsf);
    }
    if let Some(ref mut normals) = copy.normals {
        for n in normals.iter_mut() {
            if let Ok(mut dir) = GpDir::from_xyz(&n.coord) {
                dir.transform(&trsf);
                *n = GpPnt::from_xyz(dir.xyz());
            }
        }
    }
    if trsf.is_negative() {
        for tri in &mut copy.triangles {
            std::mem::swap(&mut tri.n1, &mut tri.n2);
        }
    }
    Arc::new(copy)
}

/// Child type allowed under a container (forward child filter subset).
pub(super) fn is_forward_child_type(parent: ShapeType, child: ShapeType) -> bool {
    match parent {
        ShapeType::Solid => child == ShapeType::Shell,
        ShapeType::Shell => child == ShapeType::Face,
        ShapeType::Face => child == ShapeType::Wire,
        ShapeType::Wire => child == ShapeType::Edge,
        ShapeType::Edge => child == ShapeType::Vertex,
        ShapeType::Compound | ShapeType::CompSolid => true,
        _ => false,
    }
}

/// `BRepGraphInc_Populate::Perform` (`cxx:1835-1854`).
pub fn populate_perform(
    graph: &mut BRepGraph,
    shape: &TopoShape,
    _parallel: bool,
) -> BuildStatus {
    graph.clear();
    if shape.is_null() {
        return BuildStatus::Failed;
    }
    let (root, status) = build_topology(graph, shape, TopologyBuildMode::FullHierarchy, None);
    graph.set_root(root);
    status
}

/// `BRepGraphInc_Populate::Append` (`cxx` sibling of Perform) — does not Clear.
pub fn populate_append(
    graph: &mut BRepGraph,
    shape: &TopoShape,
    _parallel: bool,
) -> BuildStatus {
    if shape.is_null() {
        return BuildStatus::Failed;
    }
    let (root, status) = build_topology(graph, shape, TopologyBuildMode::FullHierarchy, None);
    graph.set_root(root);
    status
}

/// `BRepGraphInc_Populate::AppendFlattened` (`cxx:1858-1878`) — does not Clear.
pub fn populate_append_flattened(
    graph: &mut BRepGraph,
    shape: &TopoShape,
    _parallel: bool,
) -> BuildStatus {
    if shape.is_null() {
        return BuildStatus::Failed;
    }
    let mut roots = Vec::new();
    let (_, status) = build_topology(
        graph,
        shape,
        TopologyBuildMode::Flattened,
        Some(&mut roots),
    );
    graph.append_flat_roots(roots);
    status
}

fn build_topology(
    graph: &mut BRepGraph,
    shape: &TopoShape,
    mode: TopologyBuildMode,
    appended_roots: Option<&mut Vec<NodeId>>,
) -> (NodeId, BuildStatus) {
    let (storage, supplement) = graph.storage_and_supplement_mut();
    let mut ctx = BuildContext {
        storage,
        supplement,
        mode,
        located: HashMap::new(),
        appended_roots,
        has_warnings: false,
    };
    let root = traverse_topology(&mut ctx, shape, &TopLocLocation::identity());
    let status = if ctx.has_warnings {
        BuildStatus::SuccessWithWarnings
    } else {
        BuildStatus::Success
    };
    (root, status)
}

/// `appendBuildRoot` (`cxx:1430-1437`).
fn append_build_root(build: &mut BuildContext<'_>, node: NodeId) {
    if !node.is_valid() {
        return;
    }
    if let Some(roots) = build.appended_roots.as_mut() {
        if !roots.iter().any(|n| *n == node) {
            roots.push(node);
        }
    }
}

/// `traverseFlattenedChildren` (`cxx:1718-1733`).
fn traverse_flattened_children(
    build: &mut BuildContext<'_>,
    container: &TopoShape,
    parent_location: &TopLocLocation,
) {
    let container_type = container.shape_type();
    let def_loc = parent_location.multiplied(container.location());
    for child in raw_children(container) {
        let ori = child.orientation();
        if is_forward_child_type(container_type, child.shape_type())
            && is_core_parity_orientation(ori)
        {
            let _ = traverse_topology(build, &child, &def_loc);
        }
    }
}

/// `traverseTopology` (`cxx:1735-1759`).
fn traverse_topology(
    build: &mut BuildContext<'_>,
    current: &TopoShape,
    parent_location: &TopLocLocation,
) -> NodeId {
    if current.is_null() {
        return NodeId::default();
    }
    // Flattened: skip Compound/CompSolid/Solid/Shell entity allocation and
    // walk into children (`cxx:1745-1751`).
    if build.mode == TopologyBuildMode::Flattened
        && matches!(
            current.shape_type(),
            ShapeType::Compound | ShapeType::CompSolid | ShapeType::Solid | ShapeType::Shell
        )
    {
        traverse_flattened_children(build, current, parent_location);
        return NodeId::default();
    }
    let node = register_topology(build, current, parent_location);
    if build.mode == TopologyBuildMode::Flattened {
        append_build_root(build, node);
    }
    node
}

/// `registerTopology` (`cxx:1688-1716`).
fn register_topology(
    build: &mut BuildContext<'_>,
    current: &TopoShape,
    parent_location: &TopLocLocation,
) -> NodeId {
    match current.shape_type() {
        ShapeType::Compound => traverse_compound(build, current, parent_location),
        ShapeType::CompSolid => traverse_compsolid(build, current, parent_location),
        ShapeType::Solid => {
            if let Some(solid) = Solid::wrap(current.clone()) {
                traverse_solid(build, &solid, parent_location)
            } else {
                NodeId::default()
            }
        }
        ShapeType::Shell => {
            if let Some(shell) = Shell::wrap(current.clone()) {
                traverse_shell(build, &shell, parent_location)
            } else {
                NodeId::default()
            }
        }
        ShapeType::Face => {
            if let Some(face) = Face::wrap(current.clone()) {
                enqueue_face(build, &face, parent_location)
            } else {
                NodeId::default()
            }
        }
        ShapeType::Wire => {
            if let Some(wire) = Wire::wrap(current.clone()) {
                traverse_wire(
                    build,
                    &wire,
                    parent_location,
                    FaceId::invalid(),
                    None,
                    None,
                )
            } else {
                NodeId::default()
            }
        }
        ShapeType::Edge => {
            if let Some(edge) = Edge::wrap(current.clone()) {
                traverse_edge(build, &edge, parent_location).to_node_id()
            } else {
                NodeId::default()
            }
        }
        ShapeType::Vertex => {
            if let Some(vertex) = Vertex::wrap(current.clone()) {
                let def_loc = parent_location.multiplied(current.location());
                register_or_reuse_vertex(build, &vertex, &def_loc).to_node_id()
            } else {
                NodeId::default()
            }
        }
        ShapeType::Shape => NodeId::default(),
    }
}

pub(super) fn find_existing(
    build: &BuildContext<'_>,
    shape: &TopoShape,
    expected: NodeKind,
    definition_location: &TopLocLocation,
) -> Option<NodeId> {
    let key = shape_map_key(&definition_shape_key(shape, definition_location));
    build.located.get(&key).copied().filter(|n| n.kind == expected)
}

pub(super) fn bind_located(
    build: &mut BuildContext<'_>,
    shape: &TopoShape,
    node: NodeId,
    definition_location: &TopLocLocation,
) {
    let def_shape = definition_shape_key(shape, definition_location);
    let key = shape_map_key(&def_shape);
    build.located.insert(key, node);
    // `bindLocatedNode(..., theBindShape=true)` + site-level `BindOriginal`
    // (`Populate.cxx:686-688`, `:716`, `:874`, ...).
    build
        .storage
        .set_definition_shape_binding(&def_shape, node);
    build.storage.bind_original(node, &def_shape);
}

/// `traverseSolid` (`cxx:1551-1590`).
fn traverse_solid(
    build: &mut BuildContext<'_>,
    solid: &Solid,
    parent_location: &TopLocLocation,
) -> NodeId {
    let shape = solid.shape();
    let def_loc = parent_location.multiplied(shape.location());
    if let Some(existing) = find_existing(build, shape, NodeKind::Solid, &def_loc) {
        return existing;
    }
    let solid_id: SolidId = build.storage.append_solid(SolidDef::default());
    let node = solid_id.to_node_id();
    bind_located(build, shape, node, &def_loc);
    for child in raw_children(shape) {
        let ori = child.orientation();
        if !is_forward_child_type(ShapeType::Solid, child.shape_type())
            || !is_core_parity_orientation(ori)
        {
            let _ = attach_non_core_container_child(build, node, ShapeType::Solid, &child);
            continue;
        }
        let child_node = traverse_topology(build, &child, &def_loc);
        if child_node.is_valid() && child_node.kind == NodeKind::Shell {
            build.storage.attach_shell_to_solid(
                solid_id,
                ShellId::from_node_id(child_node),
                ParityOrientation::from_orientation(ori),
            );
        }
    }
    node
}

/// `traverseShell` (`cxx:1592-1624`).
fn traverse_shell(
    build: &mut BuildContext<'_>,
    shell: &Shell,
    parent_location: &TopLocLocation,
) -> NodeId {
    let shape = shell.shape();
    let def_loc = parent_location.multiplied(shape.location());
    if let Some(existing) = find_existing(build, shape, NodeKind::Shell, &def_loc) {
        return existing;
    }
    let shell_id: ShellId = build.storage.append_shell(ShellDef::default());
    let node = shell_id.to_node_id();
    bind_located(build, shape, node, &def_loc);
    for child in raw_children(shape) {
        let ori = child.orientation();
        if !is_forward_child_type(ShapeType::Shell, child.shape_type())
            || !is_core_parity_orientation(ori)
        {
            let _ = attach_non_core_container_child(build, node, ShapeType::Shell, &child);
            continue;
        }
        if let Some(face) = Face::wrap(child) {
            let face_node = enqueue_face(build, &face, &def_loc);
            if face_node.is_valid() {
                build.storage.attach_face_to_shell(
                    shell_id,
                    FaceId::from_node_id(face_node),
                    ParityOrientation::from_orientation(ori),
                );
            }
        }
    }
    node
}

/// Free / wire edge registration — EdgeDef + Curve3DRep + Start/End VertexRef
/// (`registerEdge` `cxx:825-859`).
pub(super) fn traverse_edge(
    build: &mut BuildContext<'_>,
    edge: &Edge,
    parent_location: &TopLocLocation,
) -> EdgeId {
    let shape = edge.shape();
    let def_loc = parent_location.multiplied(shape.location());
    if let Some(existing) = find_existing(build, shape, NodeKind::Edge, &def_loc) {
        let edge_id = EdgeId::from_node_id(existing);
        // Reuse path may still attach a missing Polygon3D (`cxx:811-819`).
        let needs_poly = !build.storage.edge(edge_id).polygon3d_rep_id.is_valid();
        if needs_poly {
            if let Some((poly, poly_loc)) = BRepTool::edge_polygon3d_with_location(edge) {
                let bake_loc = parent_location.multiplied(&poly_loc);
                let baked = bake_polygon3d(&poly, &bake_loc);
                build.storage.bind_edge_polygon3d(edge_id, baked);
            }
        }
        return edge_id;
    }
    let mut edge_def = EdgeDef::default();
    edge_def.tolerance = BRepTool::edge_tolerance(edge);
    let edge_id: EdgeId = build.storage.append_edge(edge_def);
    let node = edge_id.to_node_id();
    bind_located(build, shape, node, &def_loc);

    // Curve3D use-record (`cxx:829-841`). Degenerate edges keep a null curve
    // so `computeStatusOnly` can classify DegenerateOnSurface.
    if !BRepTool::is_degenerated(edge) {
        if let Some(curve) = BRepTool::edge_curve(edge) {
            let (first, last) = BRepTool::edge_parameters(edge);
            let baked = bake_curve(&curve, &def_loc);
            build
                .storage
                .bind_edge_curve3d(edge_id, baked, first, last);
        }
    }

    // Polygon3D use-record (`cxx:860-868` / extract `cxx:1014-1017`).
    if let Some((poly, poly_loc)) = BRepTool::edge_polygon3d_with_location(edge) {
        let bake_loc = parent_location.multiplied(&poly_loc);
        let baked = bake_polygon3d(&poly, &bake_loc);
        build.storage.bind_edge_polygon3d(edge_id, baked);
    }

    // `edgeVertices` on FORWARD edge (`Populate.cxx:993-994`) via TopExp pair.
    let (v_first, v_last) = edge_vertices(edge);
    let degenerated = BRepTool::is_degenerated(edge);
    let mut start = v_first;
    let mut end = v_last;
    // Degenerate poles often share a single vertex; OCCT still fills both refs.
    if degenerated {
        if start.is_none() {
            start = end.clone();
        }
        if end.is_none() {
            end = start.clone();
        }
    }

    let start_id = start.as_ref().map(|vertex| {
        let v_loc = def_loc.multiplied(vertex.location());
        register_or_reuse_vertex(build, vertex, &v_loc)
    });
    // For degenerated edges force EndVertexRef to the same VertexId as Start
    // when both endpoints resolve to the same TShape (pole case).
    let end_id = if degenerated {
        if let (Some(sv), Some(ev), Some(sid)) = (start.as_ref(), end.as_ref(), start_id) {
            if crate::topo_tools::is_same(&sv.0, &ev.0) {
                Some(sid)
            } else {
                let v_loc = def_loc.multiplied(ev.location());
                Some(register_or_reuse_vertex(build, ev, &v_loc))
            }
        } else {
            start_id
        }
    } else {
        end.as_ref().map(|vertex| {
            let v_loc = def_loc.multiplied(vertex.location());
            register_or_reuse_vertex(build, vertex, &v_loc)
        })
    };

    if let Some(vid) = start_id {
        let ref_id = build.storage.append_vertex_ref_filled(
            vid,
            ParityOrientation::forward(),
            edge_id,
        );
        build.storage.edge_mut(edge_id).start_vertex_ref_id = ref_id;
        build.storage.attach_edge_to_vertex(edge_id, vid);
    }
    if let Some(vid) = end_id {
        let ref_id = build.storage.append_vertex_ref_filled(
            vid,
            ParityOrientation::reversed(),
            edge_id,
        );
        build.storage.edge_mut(edge_id).end_vertex_ref_id = ref_id;
        build.storage.attach_edge_to_vertex(edge_id, vid);
    }
    // `attachSupplement` (`cxx:877`).
    attach_supplement(build, node, shape);
    edge_id
}

/// `registerOrReuseVertex` (`cxx:1709-1712` call site).
fn register_or_reuse_vertex(
    build: &mut BuildContext<'_>,
    vertex: &Vertex,
    definition_location: &TopLocLocation,
) -> VertexId {
    let shape = vertex.shape();
    if let Some(existing) = find_existing(build, shape, NodeKind::Vertex, definition_location) {
        return VertexId::from_node_id(existing);
    }
    let mut def = VertexDef::default();
    def.point = BRepTool::vertex_point(vertex);
    def.tolerance = BRepTool::vertex_tolerance(vertex);
    let id = build.storage.append_vertex(def);
    bind_located(build, shape, id.to_node_id(), definition_location);
    id
}

/// Compound / CompSolid: walk children; AttachChild/SolidRef when possible.
fn traverse_compound(
    build: &mut BuildContext<'_>,
    shape: &TopoShape,
    parent_location: &TopLocLocation,
) -> NodeId {
    let def_loc = parent_location.multiplied(shape.location());
    if let Some(existing) = find_existing(build, shape, NodeKind::Compound, &def_loc) {
        return existing;
    }
    let id = build
        .storage
        .append_compound(super::definition::CompoundDef::default());
    let node = id.to_node_id();
    bind_located(build, shape, node, &def_loc);
    for child in raw_children(shape) {
        let ori = child.orientation();
        if !is_forward_child_type(ShapeType::Compound, child.shape_type())
            || !is_core_parity_orientation(ori)
        {
            let _ = attach_non_core_container_child(build, node, ShapeType::Compound, &child);
            continue;
        }
        let child_node = traverse_topology(build, &child, &def_loc);
        if child_node.is_valid() {
            build.storage.attach_child_to_compound(
                id,
                child_node,
                TopLocLocation::identity(),
                ParityOrientation::from_orientation(ori),
            );
        }
    }
    node
}

fn traverse_compsolid(
    build: &mut BuildContext<'_>,
    shape: &TopoShape,
    parent_location: &TopLocLocation,
) -> NodeId {
    let def_loc = parent_location.multiplied(shape.location());
    if let Some(existing) = find_existing(build, shape, NodeKind::CompSolid, &def_loc) {
        return existing;
    }
    let id = build
        .storage
        .append_compsolid(super::definition::CompSolidDef::default());
    let node = id.to_node_id();
    bind_located(build, shape, node, &def_loc);
    for child in raw_children(shape) {
        let ori = child.orientation();
        if !is_forward_child_type(ShapeType::CompSolid, child.shape_type())
            || !is_core_parity_orientation(ori)
        {
            let _ = attach_non_core_container_child(build, node, ShapeType::CompSolid, &child);
            continue;
        }
        let child_node = traverse_topology(build, &child, &def_loc);
        if child_node.is_valid() && child_node.kind == NodeKind::Solid {
            build.storage.attach_solid_to_compsolid(
                id,
                SolidId::from_node_id(child_node),
                ParityOrientation::from_orientation(ori),
            );
        }
    }
    node
}
