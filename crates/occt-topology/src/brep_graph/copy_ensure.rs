//! Explicit `ensure*` append path for `BRepGraph_Copy::Perform` / `CopyNode`.
//!
//! Source: `BRepGraph_Copy.cxx` (`ensureVertex` `:434` through
//! `ensureProduct` / `ensureOccurrence` `:883-927`, `ensureNode` `:729`).
//! GeomPolicy::Copy deep-clone remains Arc-share until Geometry::Copy is
//! available.

use std::collections::HashMap;
use std::sync::Arc;

use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use super::copy::{CachePolicy, GeomPolicy, MeshPolicy};
use super::copy_remap::{CopyMode, CopyRemap};
use occt_core::toploc::TopLocLocation;

use super::definition::{
    CompSolidDef, CompoundDef, EdgeDef, FaceDef, OccurrenceDef, ProductDef, ShellDef, SolidDef,
    VertexDef, WireDef,
};
use super::graph::BRepGraph;
use super::item_id::ItemId;
use super::node_id::{NodeId, NodeKind};
use super::parity_orientation::ParityOrientation;
use super::ref_id::{OccurrenceRefId, RefId};
use super::storage::Storage;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};

/// Memoised copy context (`cxx:138-174`).
pub struct GraphCopyContext<'a> {
    pub source: &'a BRepGraph,
    pub result: &'a mut BRepGraph,
    pub geom_pol: GeomPolicy,
    pub mesh_pol: MeshPolicy,
    pub vertices: HashMap<VertexId, VertexId>,
    pub edges: HashMap<EdgeId, EdgeId>,
    pub coedges: HashMap<CoEdgeId, CoEdgeId>,
    pub wires: HashMap<WireId, WireId>,
    pub faces: HashMap<FaceId, FaceId>,
    pub shells: HashMap<ShellId, ShellId>,
    pub solids: HashMap<SolidId, SolidId>,
    pub compounds: HashMap<CompoundId, CompoundId>,
    pub compsolids: HashMap<CompSolidId, CompSolidId>,
    pub products: HashMap<ProductId, ProductId>,
    pub occurrences: HashMap<OccurrenceId, OccurrenceId>,
    pub occurrence_refs: HashMap<OccurrenceRefId, OccurrenceRefId>,
    pub item_remap: HashMap<ItemId, ItemId>,
}

impl<'a> GraphCopyContext<'a> {
    pub fn new(
        source: &'a BRepGraph,
        result: &'a mut BRepGraph,
        geom_pol: GeomPolicy,
        mesh_pol: MeshPolicy,
    ) -> Self {
        Self {
            source,
            result,
            geom_pol,
            mesh_pol,
            vertices: HashMap::new(),
            edges: HashMap::new(),
            coedges: HashMap::new(),
            wires: HashMap::new(),
            faces: HashMap::new(),
            shells: HashMap::new(),
            solids: HashMap::new(),
            compounds: HashMap::new(),
            compsolids: HashMap::new(),
            products: HashMap::new(),
            occurrences: HashMap::new(),
            occurrence_refs: HashMap::new(),
            item_remap: HashMap::new(),
        }
    }

    fn src(&self) -> &Storage {
        self.source.storage()
    }

    fn dst(&mut self) -> &mut Storage {
        &mut self.result.storage
    }
}

fn bind_item(ctx: &mut GraphCopyContext<'_>, source: ItemId, target: ItemId) {
    if source.is_valid() && target.is_valid() {
        ctx.item_remap.insert(source, target);
    }
}

fn set_removed_node(ctx: &mut GraphCopyContext<'_>, src_id: NodeId, dst_id: NodeId) {
    let removed = ctx.src().is_node_removed(src_id);
    if removed {
        ctx.dst().mark_node_removed(dst_id);
    }
}

fn set_removed_ref(ctx: &mut GraphCopyContext<'_>, src_ref: RefId, dst_ref: RefId) {
    let removed = ctx.src().is_ref_removed(src_ref);
    if removed {
        ctx.dst().mark_removed_ref(dst_ref);
    }
}

/// `copyCurve` (`BRepGraph_Copy.cxx:75-91`) — Copy uses `Geom_Geometry::Copy`
/// stand-in `Curve::clone_dyn`.
fn copy_curve(curve: Option<&Arc<dyn Curve>>, policy: GeomPolicy) -> Option<Arc<dyn Curve>> {
    match policy {
        GeomPolicy::Drop => None,
        GeomPolicy::Share => curve.cloned(),
        GeomPolicy::Copy => curve.map(|c| Arc::from(c.clone_dyn())),
    }
}

/// `copySurface` (`cxx:56-73`).
fn copy_surface(surface: Option<&Arc<dyn Surface>>, policy: GeomPolicy) -> Option<Arc<dyn Surface>> {
    match policy {
        GeomPolicy::Drop => None,
        GeomPolicy::Share => surface.cloned(),
        GeomPolicy::Copy => surface.map(|s| Arc::from(s.clone_dyn())),
    }
}

/// `copyPCurve` (`cxx:93-109`).
fn copy_pcurve(
    curve: Option<&Arc<dyn Curve2d>>,
    policy: GeomPolicy,
) -> Option<Arc<dyn Curve2d>> {
    match policy {
        GeomPolicy::Drop => None,
        GeomPolicy::Share => curve.cloned(),
        GeomPolicy::Copy => curve.map(|c| Arc::from(c.clone_dyn())),
    }
}

/// `ensureVertex` (`cxx:434-456`).
pub fn ensure_vertex(ctx: &mut GraphCopyContext<'_>, src_id: VertexId) -> VertexId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Vertex)) {
        return VertexId::invalid();
    }
    if let Some(&existing) = ctx.vertices.get(&src_id) {
        return existing;
    }
    let def = *ctx.src().vertex(src_id);
    let mut new_def = VertexDef::default();
    new_def.point = def.point;
    new_def.tolerance = def.tolerance;
    let new_id = ctx.dst().append_vertex(new_def);
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());
    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.vertices.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );
    new_id
}

/// `ensureEdge` (`cxx:460-515`).
pub fn ensure_edge(ctx: &mut GraphCopyContext<'_>, src_id: EdgeId) -> EdgeId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Edge)) {
        return EdgeId::invalid();
    }
    if let Some(&existing) = ctx.edges.get(&src_id) {
        return existing;
    }
    let edge = *ctx.src().edge(src_id);
    let start_v = if edge.start_vertex_ref_id.is_valid_in(ctx.src().nb_vertex_refs()) {
        ensure_vertex(
            ctx,
            ctx.src()
                .vertex_ref(edge.start_vertex_ref_id)
                .child_vertex_id,
        )
    } else {
        VertexId::invalid()
    };
    let end_v = if edge.end_vertex_ref_id.is_valid_in(ctx.src().nb_vertex_refs()) {
        ensure_vertex(
            ctx,
            ctx.src()
                .vertex_ref(edge.end_vertex_ref_id)
                .child_vertex_id,
        )
    } else {
        VertexId::invalid()
    };

    let mut new_def = EdgeDef::default();
    new_def.tolerance = edge.tolerance;
    let new_id = ctx.dst().append_edge(new_def);
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());

    if start_v.is_valid() {
        let start_ori = if edge.start_vertex_ref_id.is_valid_in(ctx.src().nb_vertex_refs()) {
            ctx.src().vertex_ref(edge.start_vertex_ref_id).orientation
        } else {
            ParityOrientation::forward()
        };
        let start_ref =
            ctx.dst()
                .append_vertex_ref_filled(start_v, start_ori, new_id);
        ctx.dst().edge_mut(new_id).start_vertex_ref_id = start_ref;
        ctx.dst().attach_edge_to_vertex(new_id, start_v);
        let _ = ctx.dst().allocate_ref_uid(
            super::ref_id::RefKind::Vertex,
            start_ref.index,
        );
        set_removed_ref(
            ctx,
            edge.start_vertex_ref_id.to_ref_id(),
            start_ref.to_ref_id(),
        );
        bind_item(
            ctx,
            ItemId::from_ref(edge.start_vertex_ref_id.to_ref_id()),
            ItemId::from_ref(start_ref.to_ref_id()),
        );
    }
    if end_v.is_valid() {
        let end_ori = if edge.end_vertex_ref_id.is_valid_in(ctx.src().nb_vertex_refs()) {
            ctx.src().vertex_ref(edge.end_vertex_ref_id).orientation
        } else {
            ParityOrientation::reversed()
        };
        let end_ref = ctx
            .dst()
            .append_vertex_ref_filled(end_v, end_ori, new_id);
        ctx.dst().edge_mut(new_id).end_vertex_ref_id = end_ref;
        ctx.dst().attach_edge_to_vertex(new_id, end_v);
        let _ = ctx
            .dst()
            .allocate_ref_uid(super::ref_id::RefKind::Vertex, end_ref.index);
        set_removed_ref(
            ctx,
            edge.end_vertex_ref_id.to_ref_id(),
            end_ref.to_ref_id(),
        );
        bind_item(
            ctx,
            ItemId::from_ref(edge.end_vertex_ref_id.to_ref_id()),
            ItemId::from_ref(end_ref.to_ref_id()),
        );
    }

    if edge.curve3d_rep_id.is_valid_in(ctx.src().nb_edge_curves3d())
        && !ctx
            .src()
            .is_rep_removed(super::rep_id::RepKind::EdgeCurve3D, edge.curve3d_rep_id.index)
    {
        let (curve, param_first, param_last) = {
            let use_rec = ctx.src().edge_curve3d_rep(edge.curve3d_rep_id);
            (
                copy_curve(use_rec.curve.as_ref(), ctx.geom_pol),
                use_rec.param_first,
                use_rec.param_last,
            )
        };
        if let Some(curve) = curve {
            ctx.dst()
                .bind_edge_curve3d(new_id, curve, param_first, param_last);
        }
    }
    if ctx.mesh_pol != MeshPolicy::Drop
        && edge.polygon3d_rep_id.is_valid_in(ctx.src().nb_edge_polygons3d())
        && !ctx.src().is_rep_removed(
            super::rep_id::RepKind::EdgePolygon3D,
            edge.polygon3d_rep_id.index,
        )
    {
        let poly = ctx
            .src()
            .edge_polygon3d_rep(edge.polygon3d_rep_id)
            .polygon
            .clone();
        if let Some(poly) = poly {
            ctx.dst().bind_edge_polygon3d(new_id, poly);
        }
    }

    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.edges.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );
    new_id
}

/// `ensureWire` (`cxx:520-552`).
pub fn ensure_wire(ctx: &mut GraphCopyContext<'_>, src_id: WireId) -> WireId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Wire)) {
        return WireId::invalid();
    }
    if let Some(&existing) = ctx.wires.get(&src_id) {
        return existing;
    }
    let new_id = ctx.dst().append_wire(WireDef::default());
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());
    let src_coedges = ctx.src().wire_relations(src_id).coedge_ids.clone();
    for src_coedge in src_coedges {
        if !src_coedge.is_valid_in(ctx.src().nb(NodeKind::CoEdge)) {
            continue;
        }
        let coedge = *ctx.src().coedge(src_coedge);
        let new_edge = ensure_edge(ctx, coedge.child_edge_id);
        let new_coedge = ctx.dst().create_coedge_use(
            new_id,
            new_edge,
            FaceId::invalid(),
            coedge.orientation,
        );
        let _ = ctx.dst().allocate_node_uid(new_coedge.to_node_id());
        set_removed_node(ctx, src_coedge.to_node_id(), new_coedge.to_node_id());
        ctx.coedges.insert(src_coedge, new_coedge);
        bind_item(
            ctx,
            ItemId::from_node(src_coedge.to_node_id()),
            ItemId::from_node(new_coedge.to_node_id()),
        );
    }
    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.wires.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );
    new_id
}

fn ensure_pcurves_for_face(
    ctx: &mut GraphCopyContext<'_>,
    src_face: FaceId,
    new_face: FaceId,
) {
    let wire_refs = ctx.src().face_relations(src_face).wire_ref_ids.clone();
    for wire_ref in wire_refs {
        if !wire_ref.is_valid_in(ctx.src().nb_wire_refs()) {
            continue;
        }
        let src_wire = ctx.src().wire_ref(wire_ref).child_wire_id;
        if !src_wire.is_valid_in(ctx.src().nb(NodeKind::Wire)) {
            continue;
        }
        let coedges = ctx.src().wire_relations(src_wire).coedge_ids.clone();
        for src_coedge in coedges {
            if !src_coedge.is_valid_in(ctx.src().nb(NodeKind::CoEdge)) {
                continue;
            }
            let coedge = *ctx.src().coedge(src_coedge);
            if coedge.face_id != src_face {
                continue;
            }
            let Some(&new_coedge) = ctx.coedges.get(&src_coedge) else {
                continue;
            };
            if coedge.curve2d_rep_id.is_valid_in(ctx.src().nb_coedge_curves2d())
                && !ctx.src().is_rep_removed(
                    super::rep_id::RepKind::CoEdgeCurve2D,
                    coedge.curve2d_rep_id.index,
                )
            {
                let (curve, param_first, param_last) = {
                    let use_rec = ctx.src().coedge_curve2d_rep(coedge.curve2d_rep_id);
                    (
                        copy_pcurve(use_rec.curve.as_ref(), ctx.geom_pol),
                        use_rec.param_first,
                        use_rec.param_last,
                    )
                };
                if let Some(curve) = curve {
                    ctx.dst()
                        .bind_coedge_curve2d(new_coedge, curve, param_first, param_last);
                }
            }
            ctx.dst().coedge_mut(new_coedge).face_id = new_face;
            if ctx.mesh_pol != MeshPolicy::Drop
                && coedge
                    .polygon2d_rep_id
                    .is_valid_in(ctx.src().nb_coedge_polygons2d())
                && !ctx.src().is_rep_removed(
                    super::rep_id::RepKind::CoEdgePolygon2D,
                    coedge.polygon2d_rep_id.index,
                )
            {
                let poly = ctx
                    .src()
                    .coedge_polygon2d_rep(coedge.polygon2d_rep_id)
                    .polygon
                    .clone();
                if let Some(poly) = poly {
                    ctx.dst().bind_coedge_polygon2d(new_coedge, poly);
                }
            }
            if ctx.mesh_pol != MeshPolicy::Drop
                && coedge
                    .polygon_on_tri_rep_id
                    .is_valid_in(ctx.src().nb_coedge_polygons_on_tri())
                && !ctx.src().is_rep_removed(
                    super::rep_id::RepKind::CoEdgePolygonOnTri,
                    coedge.polygon_on_tri_rep_id.index,
                )
            {
                let poly = ctx
                    .src()
                    .coedge_polygon_on_tri_rep(coedge.polygon_on_tri_rep_id)
                    .polygon
                    .clone();
                if let Some(poly) = poly {
                    ctx.dst().bind_coedge_polygon_on_tri(new_coedge, poly);
                }
            }
        }
    }
}

/// `ensureFace` (`cxx:610-665`).
pub fn ensure_face(ctx: &mut GraphCopyContext<'_>, src_id: FaceId) -> FaceId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Face)) {
        return FaceId::invalid();
    }
    if let Some(&existing) = ctx.faces.get(&src_id) {
        return existing;
    }
    let face = *ctx.src().face(src_id);
    let mut new_def = FaceDef::default();
    new_def.tolerance = face.tolerance;
    let new_id = ctx.dst().append_face(new_def);
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());

    let wire_refs = ctx.src().face_relations(src_id).wire_ref_ids.clone();
    for wire_ref in wire_refs {
        if !wire_ref.is_valid_in(ctx.src().nb_wire_refs()) {
            continue;
        }
        let wr = *ctx.src().wire_ref(wire_ref);
        let new_wire = ensure_wire(ctx, wr.child_wire_id);
        let new_ref = ctx
            .dst()
            .attach_wire_to_face(new_id, new_wire, wr.orientation);
        let _ = ctx
            .dst()
            .allocate_ref_uid(super::ref_id::RefKind::Wire, new_ref.index);
        set_removed_ref(ctx, wire_ref.to_ref_id(), new_ref.to_ref_id());
        bind_item(
            ctx,
            ItemId::from_ref(wire_ref.to_ref_id()),
            ItemId::from_ref(new_ref.to_ref_id()),
        );
    }

    if face.surface_rep_id.is_valid_in(ctx.src().nb_face_surfaces())
        && !ctx
            .src()
            .is_rep_removed(super::rep_id::RepKind::FaceSurface, face.surface_rep_id.index)
    {
        let surf = {
            let use_rec = ctx.src().face_surface_rep(face.surface_rep_id);
            copy_surface(use_rec.surface.as_ref(), ctx.geom_pol)
        };
        if let Some(surf) = surf {
            ctx.dst().bind_face_surface(new_id, surf);
        }
    }
    if ctx.mesh_pol != MeshPolicy::Drop
        && face
            .triangulation_rep_id
            .is_valid_in(ctx.src().nb_face_triangulations())
        && !ctx.src().is_rep_removed(
            super::rep_id::RepKind::FaceTriangulation,
            face.triangulation_rep_id.index,
        )
    {
        let tri = ctx
            .src()
            .face_triangulation_rep(face.triangulation_rep_id)
            .triangulation
            .clone();
        if let Some(tri) = tri {
            ctx.dst().bind_face_triangulation(new_id, tri);
        }
    }

    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.faces.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );
    ensure_pcurves_for_face(ctx, src_id, new_id);
    new_id
}

/// `ensureShell` (`cxx:669-694`).
pub fn ensure_shell(ctx: &mut GraphCopyContext<'_>, src_id: ShellId) -> ShellId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Shell)) {
        return ShellId::invalid();
    }
    if let Some(&existing) = ctx.shells.get(&src_id) {
        return existing;
    }
    let new_id = ctx.dst().append_shell(ShellDef::default());
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());
    let face_refs = ctx.src().shell_relations(src_id).face_ref_ids.clone();
    for face_ref in face_refs {
        if !face_ref.is_valid_in(ctx.src().nb_face_refs()) {
            continue;
        }
        let fr = *ctx.src().face_ref(face_ref);
        let new_face = ensure_face(ctx, fr.child_face_id);
        let new_ref = ctx
            .dst()
            .attach_face_to_shell(new_id, new_face, fr.orientation);
        let _ = ctx
            .dst()
            .allocate_ref_uid(super::ref_id::RefKind::Face, new_ref.index);
        set_removed_ref(ctx, face_ref.to_ref_id(), new_ref.to_ref_id());
        bind_item(
            ctx,
            ItemId::from_ref(face_ref.to_ref_id()),
            ItemId::from_ref(new_ref.to_ref_id()),
        );
    }
    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.shells.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );
    new_id
}

/// `ensureSolid` (`cxx:699-724`).
pub fn ensure_solid(ctx: &mut GraphCopyContext<'_>, src_id: SolidId) -> SolidId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Solid)) {
        return SolidId::invalid();
    }
    if let Some(&existing) = ctx.solids.get(&src_id) {
        return existing;
    }
    let new_id = ctx.dst().append_solid(SolidDef::default());
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());
    let shell_refs = ctx.src().solid_relations(src_id).shell_ref_ids.clone();
    for shell_ref in shell_refs {
        if !shell_ref.is_valid_in(ctx.src().nb_shell_refs()) {
            continue;
        }
        let sr = *ctx.src().shell_ref(shell_ref);
        let new_shell = ensure_shell(ctx, sr.child_shell_id);
        let new_ref = ctx
            .dst()
            .attach_shell_to_solid(new_id, new_shell, sr.orientation);
        let _ = ctx
            .dst()
            .allocate_ref_uid(super::ref_id::RefKind::Shell, new_ref.index);
        set_removed_ref(ctx, shell_ref.to_ref_id(), new_ref.to_ref_id());
        bind_item(
            ctx,
            ItemId::from_ref(shell_ref.to_ref_id()),
            ItemId::from_ref(new_ref.to_ref_id()),
        );
    }
    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.solids.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );
    new_id
}

/// `ensureCompound` (`cxx:773-811`).
pub fn ensure_compound(ctx: &mut GraphCopyContext<'_>, src_id: CompoundId) -> CompoundId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Compound)) {
        return CompoundId::invalid();
    }
    if let Some(&existing) = ctx.compounds.get(&src_id) {
        return existing;
    }
    // Pre-bind before children so cyclic compounds terminate (`cxx:785-791`).
    let new_id = ctx.dst().append_compound(CompoundDef::default());
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());
    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.compounds.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );

    let child_refs = ctx.src().compound_relations(src_id).child_ref_ids.clone();
    for child_ref in child_refs {
        if !child_ref.is_valid_in(ctx.src().nb_child_refs()) {
            continue;
        }
        let cr = ctx.src().child_ref(child_ref).clone();
        let src_child = cr.child_node_id;
        ensure_node(ctx, src_child);
        let mapped = mapped_node(ctx, src_child);
        if !mapped.is_valid() {
            continue;
        }
        // Editor CompoundOps::Append uses identity location (`cxx:1640-1641`).
        let new_ref = ctx.dst().attach_child_to_compound(
            new_id,
            mapped,
            TopLocLocation::identity(),
            cr.orientation,
        );
        let _ = ctx
            .dst()
            .allocate_ref_uid(super::ref_id::RefKind::Child, new_ref.index);
        set_removed_ref(ctx, child_ref.to_ref_id(), new_ref.to_ref_id());
        bind_item(
            ctx,
            ItemId::from_ref(child_ref.to_ref_id()),
            ItemId::from_ref(new_ref.to_ref_id()),
        );
    }
    new_id
}

/// `ensureCompSolid` (`cxx:815-851`).
pub fn ensure_compsolid(ctx: &mut GraphCopyContext<'_>, src_id: CompSolidId) -> CompSolidId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::CompSolid)) {
        return CompSolidId::invalid();
    }
    if let Some(&existing) = ctx.compsolids.get(&src_id) {
        return existing;
    }
    let solid_refs = ctx.src().compsolid_relations(src_id).solid_ref_ids.clone();
    let mut new_solids = Vec::with_capacity(solid_refs.len());
    for solid_ref in &solid_refs {
        if !solid_ref.is_valid_in(ctx.src().nb_solid_refs()) {
            new_solids.push(SolidId::invalid());
            continue;
        }
        let src_solid = ctx.src().solid_ref(*solid_ref).child_solid_id;
        new_solids.push(ensure_solid(ctx, src_solid));
    }

    // CompSolidOps::Add attaches with default Forward orientation (`cxx:1668-1669`).
    let new_id = ctx.dst().append_compsolid(CompSolidDef::default());
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());
    for &solid_id in &new_solids {
        if !solid_id.is_valid() {
            continue;
        }
        let new_ref = ctx.dst().attach_solid_to_compsolid(
            new_id,
            solid_id,
            ParityOrientation::forward(),
        );
        let _ = ctx
            .dst()
            .allocate_ref_uid(super::ref_id::RefKind::Solid, new_ref.index);
    }
    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.compsolids.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );

    let dst_refs = ctx.dst().compsolid_relations(new_id).solid_ref_ids.clone();
    let nb = solid_refs.len().min(dst_refs.len());
    for i in 0..nb {
        set_removed_ref(ctx, solid_refs[i].to_ref_id(), dst_refs[i].to_ref_id());
        bind_item(
            ctx,
            ItemId::from_ref(solid_refs[i].to_ref_id()),
            ItemId::from_ref(dst_refs[i].to_ref_id()),
        );
    }
    new_id
}

/// `ensureOccurrenceRef` (`cxx:855-878`).
pub fn ensure_occurrence_ref(
    ctx: &mut GraphCopyContext<'_>,
    src_ref_id: OccurrenceRefId,
    dst_parent_product: ProductId,
) -> OccurrenceRefId {
    if let Some(&existing) = ctx.occurrence_refs.get(&src_ref_id) {
        return existing;
    }
    if !src_ref_id.is_valid_in(ctx.src().nb_occurrence_refs()) {
        return OccurrenceRefId::invalid();
    }
    let src_ref = ctx.src().occurrence_ref(src_ref_id).clone();
    let new_occ = if src_ref
        .child_occurrence_id
        .is_valid_in(ctx.src().nb(NodeKind::Occurrence))
    {
        ensure_occurrence(ctx, src_ref.child_occurrence_id)
    } else {
        OccurrenceId::invalid()
    };
    let new_id = ctx.dst().attach_occurrence_to_product(
        dst_parent_product,
        new_occ,
        src_ref.local_location.clone(),
    );
    let _ = ctx
        .dst()
        .allocate_ref_uid(super::ref_id::RefKind::Occurrence, new_id.index);
    ctx.occurrence_refs.insert(src_ref_id, new_id);
    bind_item(
        ctx,
        ItemId::from_ref(src_ref_id.to_ref_id()),
        ItemId::from_ref(new_id.to_ref_id()),
    );
    set_removed_ref(ctx, src_ref_id.to_ref_id(), new_id.to_ref_id());
    new_id
}

/// `ensureOccurrence` (`cxx:883-903`).
pub fn ensure_occurrence(ctx: &mut GraphCopyContext<'_>, src_id: OccurrenceId) -> OccurrenceId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Occurrence)) {
        return OccurrenceId::invalid();
    }
    if let Some(&existing) = ctx.occurrences.get(&src_id) {
        return existing;
    }
    let src_child = ctx.src().occurrence(src_id).child_node_id;
    let new_id = ctx.dst().append_occurrence(OccurrenceDef::default());
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());
    ctx.occurrences.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );
    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    if src_child.is_valid() {
        ensure_node(ctx, src_child);
        let mapped = mapped_node(ctx, src_child);
        ctx.dst().occurrence_mut(new_id).child_node_id = mapped;
    }
    new_id
}

/// `ensureProduct` (`cxx:907-927`).
pub fn ensure_product(ctx: &mut GraphCopyContext<'_>, src_id: ProductId) -> ProductId {
    if !src_id.is_valid_in(ctx.src().nb(NodeKind::Product)) {
        return ProductId::invalid();
    }
    if let Some(&existing) = ctx.products.get(&src_id) {
        return existing;
    }
    // Pre-bind before refs so assembly cycles short-circuit (`cxx:915-918`).
    let new_id = ctx.dst().append_product(ProductDef::default());
    let _ = ctx.dst().allocate_node_uid(new_id.to_node_id());
    set_removed_node(ctx, src_id.to_node_id(), new_id.to_node_id());
    ctx.products.insert(src_id, new_id);
    bind_item(
        ctx,
        ItemId::from_node(src_id.to_node_id()),
        ItemId::from_node(new_id.to_node_id()),
    );

    let occ_refs = ctx
        .src()
        .product_relations(src_id)
        .occurrence_ref_ids
        .clone();
    for src_ref in occ_refs {
        let _ = ensure_occurrence_ref(ctx, src_ref, new_id);
    }
    new_id
}

/// `ensureNode` (`cxx:729-769`).
pub fn ensure_node(ctx: &mut GraphCopyContext<'_>, src: NodeId) {
    match src.kind {
        NodeKind::Vertex => {
            ensure_vertex(ctx, VertexId::new(src.index));
        }
        NodeKind::Edge => {
            ensure_edge(ctx, EdgeId::new(src.index));
        }
        NodeKind::Wire => {
            ensure_wire(ctx, WireId::new(src.index));
        }
        NodeKind::Face => {
            ensure_face(ctx, FaceId::new(src.index));
        }
        NodeKind::Shell => {
            ensure_shell(ctx, ShellId::new(src.index));
        }
        NodeKind::Solid => {
            ensure_solid(ctx, SolidId::new(src.index));
        }
        NodeKind::Compound => {
            ensure_compound(ctx, CompoundId::new(src.index));
        }
        NodeKind::CompSolid => {
            ensure_compsolid(ctx, CompSolidId::new(src.index));
        }
        NodeKind::Product => {
            ensure_product(ctx, ProductId::new(src.index));
        }
        NodeKind::Occurrence => {
            ensure_occurrence(ctx, OccurrenceId::new(src.index));
        }
        _ => {}
    }
}

pub fn mapped_node(ctx: &GraphCopyContext<'_>, src: NodeId) -> NodeId {
    match src.kind {
        NodeKind::Vertex => ctx
            .vertices
            .get(&VertexId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::Edge => ctx
            .edges
            .get(&EdgeId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::CoEdge => ctx
            .coedges
            .get(&CoEdgeId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::Wire => ctx
            .wires
            .get(&WireId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::Face => ctx
            .faces
            .get(&FaceId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::Shell => ctx
            .shells
            .get(&ShellId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::Solid => ctx
            .solids
            .get(&SolidId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::Compound => ctx
            .compounds
            .get(&CompoundId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::CompSolid => ctx
            .compsolids
            .get(&CompSolidId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::Product => ctx
            .products
            .get(&ProductId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
        NodeKind::Occurrence => ctx
            .occurrences
            .get(&OccurrenceId::new(src.index))
            .map(|id| id.to_node_id())
            .unwrap_or_default(),
    }
}

/// Non-empty target / ensure* Perform arm (`cxx:1299-1391`) topology subset.
pub fn perform_ensure_append(
    source: &BRepGraph,
    target: &mut BRepGraph,
    geom_policy: GeomPolicy,
    mesh_policy: MeshPolicy,
    cache_policy: CachePolicy,
) -> bool {
    let mut ctx = GraphCopyContext::new(source, target, geom_policy, mesh_policy);
    for i in 0..ctx.src().nb(NodeKind::Vertex) {
        ensure_vertex(&mut ctx, VertexId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::Edge) {
        ensure_edge(&mut ctx, EdgeId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::Wire) {
        ensure_wire(&mut ctx, WireId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::Face) {
        ensure_face(&mut ctx, FaceId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::Shell) {
        ensure_shell(&mut ctx, ShellId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::Solid) {
        ensure_solid(&mut ctx, SolidId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::Compound) {
        ensure_compound(&mut ctx, CompoundId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::CompSolid) {
        ensure_compsolid(&mut ctx, CompSolidId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::Product) {
        ensure_product(&mut ctx, ProductId::new(i));
    }
    for i in 0..ctx.src().nb(NodeKind::Occurrence) {
        ensure_occurrence(&mut ctx, OccurrenceId::new(i));
    }

    // Root product list (`cxx:1351-1378`).
    if !ctx.products.is_empty() {
        let nb_occ = ctx.dst().nb(NodeKind::Occurrence);
        let mut referenced = std::collections::HashSet::new();
        for i in 0..nb_occ {
            let occ_id = OccurrenceId::new(i);
            if ctx.dst().is_node_removed(occ_id.to_node_id()) {
                continue;
            }
            let child = ctx.dst().occurrence(occ_id).child_node_id;
            if child.kind == NodeKind::Product {
                let prod = ProductId::new(child.index);
                if prod.is_valid_in(ctx.dst().nb(NodeKind::Product)) {
                    referenced.insert(prod);
                }
            }
        }
        let nb_prod = ctx.dst().nb(NodeKind::Product);
        for i in 0..nb_prod {
            let prod = ProductId::new(i);
            if ctx.dst().is_node_removed(prod.to_node_id()) {
                continue;
            }
            if !referenced.contains(&prod) {
                ctx.dst().append_document_root(prod);
            }
        }
    }

    // `RebuildDerivedRelationsPreservingActiveCounts` (`cxx:1028-1030`).
    ctx.dst()
        .rebuild_derived_relations_preserving_active_counts();

    let mapped_root = mapped_node(&ctx, source.root());
    let remap_map = ctx.item_remap.clone();
    let caches = if cache_policy == CachePolicy::CopyFresh {
        Some((
            source.cache_mesh().clone(),
            source.cache_derived_state().clone(),
        ))
    } else {
        None
    };
    drop(ctx);

    if mapped_root.is_valid() {
        target.set_root(mapped_root);
    }
    if let Some((mesh, derived)) = caches {
        let mut remap = CopyRemap::with_map(source, target, &remap_map, CopyMode::Copy);
        mesh.copy_fresh_to(&mut remap);
        derived.copy_fresh_to(&mut remap);
    }
    true
}
