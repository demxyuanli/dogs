//! Structural `Add` / `Append` mutators (`BRepGraph_EditorView.cxx`).
//!
//! Source: Vertex/Edge/Wire/Face/Shell/Solid/Compound `Add` and parent
//! `Append` (`cxx:1137-1635+`). Geometry Set* stay in `editor_setters.rs`;
//! SoftRemove cascade in `cascade.rs`.

use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_geom::{Curve, Surface};
use occt_core::toploc::TopLocLocation;

use super::definition::{
    CompoundDef, EdgeDef, FaceDef, ShellDef, SolidDef, VertexDef, WireDef,
};
use super::graph::BRepGraph;
use super::item_id::ItemId;
use super::node_id::{NodeId, NodeKind};
use super::parity_orientation::ParityOrientation;
use super::ref_id::{ChildRefId, FaceRefId, ShellRefId, WireRefId};
use super::storage::Storage;
use super::{
    CoEdgeId, CompoundId, EdgeId, FaceId, ShellId, SolidId, VertexId, WireId,
};

fn is_active_node(storage: &Storage, node: NodeId) -> bool {
    node.is_valid_in(storage.nb(node.kind)) && !storage.is_node_removed(node)
}

fn is_active_topology_node(storage: &Storage, node: NodeId) -> bool {
    is_active_node(storage, node) && node.kind.is_topology()
}

/// `EditorView::VertexOps::Add` (`cxx:1137-1150`).
impl super::editor_setters::VertexOps<'_> {
    pub fn add(&mut self, point: GpPnt, tolerance: f64) -> VertexId {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        let mut def = VertexDef::default();
        def.point = point;
        def.tolerance = tolerance;
        let vertex_id = storage.append_vertex(def);
        let _ = storage.allocate_node_uid(vertex_id.to_node_id());
        BRepGraph::mark_node_modified_parts(storage, layer_registry, vertex_id.to_node_id());
        vertex_id
    }
}

/// `EditorView::EdgeOps::Add` (`cxx:1154-1213`).
impl super::editor_setters::EdgeOps<'_> {
    pub fn add(
        &mut self,
        start_vtx: VertexId,
        end_vtx: VertexId,
        curve: Option<Arc<dyn Curve>>,
        first: f64,
        last: f64,
        tolerance: f64,
    ) -> EdgeId {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if start_vtx.is_valid() && !is_active_node(storage, start_vtx.to_node_id()) {
            return EdgeId::default();
        }
        if end_vtx.is_valid() && !is_active_node(storage, end_vtx.to_node_id()) {
            return EdgeId::default();
        }

        let mut def = EdgeDef::default();
        def.tolerance = tolerance;
        let edge_id = storage.append_edge(def);
        let _ = storage.allocate_node_uid(edge_id.to_node_id());

        if start_vtx.is_valid() {
            let start_ref = storage.append_vertex_ref_filled(
                start_vtx,
                ParityOrientation::forward(),
                edge_id,
            );
            let _ = storage.allocate_ref_uid(
                super::ref_id::RefKind::Vertex,
                start_ref.index,
            );
            storage.edge_mut(edge_id).start_vertex_ref_id = start_ref;
            storage.attach_edge_to_vertex(edge_id, start_vtx);
        }
        if end_vtx.is_valid() {
            let end_ref = storage.append_vertex_ref_filled(
                end_vtx,
                ParityOrientation::reversed(),
                edge_id,
            );
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Vertex, end_ref.index);
            storage.edge_mut(edge_id).end_vertex_ref_id = end_ref;
            storage.attach_edge_to_vertex(edge_id, end_vtx);
        }
        if let Some(curve) = curve {
            storage.bind_edge_curve3d(edge_id, curve, first, last);
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
        edge_id
    }
}

/// `EditorView::WireOps::Add` (`cxx:1389-1429`) and empty-wire convenience.
impl super::editor_refs::WireOps<'_> {
    /// Empty wire (`cxx:1393-1399` when coedge list is empty).
    pub fn add_empty(&mut self) -> WireId {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        let wire_id = storage.append_wire(WireDef::default());
        let _ = storage.allocate_node_uid(wire_id.to_node_id());
        BRepGraph::mark_node_modified_parts(storage, layer_registry, wire_id.to_node_id());
        wire_id
    }

    /// `Add(theCoEdgeIds)` (`cxx:1389-1429`): binds unbound coedges into a new
    /// wire in the given order when they form a connected chain.
    pub fn add_from_coedges(&mut self, coedge_ids: &[CoEdgeId]) -> WireId {
        if coedge_ids.is_empty() {
            return self.add_empty();
        }

        let BRepGraph { storage, layer_registry, .. } = self.graph;
        for &coedge_id in coedge_ids {
            if !is_active_node(storage, coedge_id.to_node_id()) {
                return WireId::default();
            }
            let parent = storage.coedge(coedge_id).parent_wire_id;
            if parent.is_valid() {
                return WireId::default();
            }
        }

        let wire_id = storage.append_wire(WireDef::default());
        let _ = storage.allocate_node_uid(wire_id.to_node_id());
        for &coedge_id in coedge_ids {
            storage.coedge_mut(coedge_id).parent_wire_id = wire_id;
            storage.wire_relations[wire_id.index as usize]
                .coedge_ids
                .push(coedge_id);
            let edge_id = storage.coedge(coedge_id).child_edge_id;
            if edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
                super::relations::append_unique_id(
                    &mut storage.edge_relations[edge_id.index as usize].coedge_ids,
                    coedge_id,
                );
                BRepGraph::mark_node_modified_parts(storage, layer_registry, edge_id.to_node_id());
            }
            BRepGraph::mark_node_modified_parts(storage, layer_registry, coedge_id.to_node_id());
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, wire_id.to_node_id());
        wire_id
    }
}

/// `EditorView::FaceOps::Add` / `Append` (`cxx:1433-1516`).
impl super::editor_setters::FaceOps<'_> {
    pub fn add(
        &mut self,
        surface: Option<Arc<dyn Surface>>,
        outer_wire: WireId,
        inner_wires: &[WireId],
        tolerance: f64,
    ) -> FaceId {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if outer_wire.is_valid() && !is_active_node(storage, outer_wire.to_node_id()) {
            return FaceId::default();
        }
        for &w in inner_wires {
            if w.is_valid() && !is_active_node(storage, w.to_node_id()) {
                return FaceId::default();
            }
        }

        let mut def = FaceDef::default();
        def.tolerance = tolerance;
        let face_id = storage.append_face(def);
        let _ = storage.allocate_node_uid(face_id.to_node_id());
        if let Some(surface) = surface {
            storage.bind_face_surface(face_id, surface);
        }
        if outer_wire.is_valid() {
            let wire_ref =
                storage.attach_wire_to_face(face_id, outer_wire, ParityOrientation::forward());
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Wire, wire_ref.index);
        }
        for &w in inner_wires {
            if !w.is_valid() {
                continue;
            }
            let wire_ref =
                storage.attach_wire_to_face(face_id, w, ParityOrientation::forward());
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Wire, wire_ref.index);
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, face_id.to_node_id());
        face_id
    }

    /// `FaceOps::Append` wire (`cxx:1489-1516`).
    pub fn append_wire(
        &mut self,
        face_id: FaceId,
        wire_id: WireId,
        orientation: ParityOrientation,
    ) -> WireRefId {
        let item = ItemId::from_node(face_id.to_node_id());
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !is_active_node(storage, face_id.to_node_id())
            || !is_active_node(storage, wire_id.to_node_id())
            || storage.is_owned(item)
            || storage.is_guarded(item)
        {
            return WireRefId::default();
        }
        let wire_ref = storage.attach_wire_to_face(face_id, wire_id, orientation);
        let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Wire, wire_ref.index);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, wire_ref.to_ref_id());
        wire_ref
    }
}

/// `EditorView::ShellOps::Add` / `Append` (`cxx:1520-1567`).
impl super::editor_refs::ShellOps<'_> {
    pub fn add(&mut self) -> ShellId {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        let shell_id = storage.append_shell(ShellDef::default());
        let _ = storage.allocate_node_uid(shell_id.to_node_id());
        BRepGraph::mark_node_modified_parts(storage, layer_registry, shell_id.to_node_id());
        shell_id
    }

    pub fn append_face(
        &mut self,
        shell_id: ShellId,
        face_id: FaceId,
        orientation: ParityOrientation,
    ) -> FaceRefId {
        let item = ItemId::from_node(shell_id.to_node_id());
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !is_active_node(storage, shell_id.to_node_id())
            || !is_active_node(storage, face_id.to_node_id())
            || storage.is_owned(item)
            || storage.is_guarded(item)
        {
            return FaceRefId::default();
        }
        let face_ref = storage.attach_face_to_shell(shell_id, face_id, orientation);
        let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Face, face_ref.index);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, face_ref.to_ref_id());
        face_ref
    }
}

/// `EditorView::SolidOps::Add` / `Append` (`cxx:1533-1592`).
impl super::editor_refs::SolidOps<'_> {
    pub fn add(&mut self) -> SolidId {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        let solid_id = storage.append_solid(SolidDef::default());
        let _ = storage.allocate_node_uid(solid_id.to_node_id());
        BRepGraph::mark_node_modified_parts(storage, layer_registry, solid_id.to_node_id());
        solid_id
    }

    pub fn append_shell(
        &mut self,
        solid_id: SolidId,
        shell_id: ShellId,
        orientation: ParityOrientation,
    ) -> ShellRefId {
        let item = ItemId::from_node(solid_id.to_node_id());
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !is_active_node(storage, solid_id.to_node_id())
            || !is_active_node(storage, shell_id.to_node_id())
            || storage.is_owned(item)
            || storage.is_guarded(item)
        {
            return ShellRefId::default();
        }
        let shell_ref = storage.attach_shell_to_solid(solid_id, shell_id, orientation);
        let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Shell, shell_ref.index);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, shell_ref.to_ref_id());
        shell_ref
    }
}

/// `EditorView::CompoundOps` (`cxx:1596-1635+`).
pub struct CompoundOps<'a> {
    pub(crate) graph: &'a mut BRepGraph,
}

impl<'a> CompoundOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `CompoundOps::Add` (`cxx:1596-1620`).
    pub fn add(&mut self, children: &[NodeId]) -> CompoundId {
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        for &child in children {
            if !is_active_topology_node(storage, child) {
                return CompoundId::default();
            }
        }
        let compound_id = storage.append_compound(CompoundDef::default());
        let _ = storage.allocate_node_uid(compound_id.to_node_id());
        for &child in children {
            let child_ref = storage.attach_child_to_compound(
                compound_id,
                child,
                TopLocLocation::identity(),
                ParityOrientation::forward(),
            );
            let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Child, child_ref.index);
        }
        BRepGraph::mark_node_modified_parts(storage, layer_registry, compound_id.to_node_id());
        compound_id
    }

    /// `CompoundOps::Append` (`cxx:1624-1635+`).
    pub fn append(
        &mut self,
        compound_id: CompoundId,
        child: NodeId,
        orientation: ParityOrientation,
    ) -> ChildRefId {
        let item = ItemId::from_node(compound_id.to_node_id());
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if !is_active_node(storage, compound_id.to_node_id())
            || !is_active_topology_node(storage, child)
            || storage.is_owned(item)
            || storage.is_guarded(item)
        {
            return ChildRefId::default();
        }
        let child_ref = storage.attach_child_to_compound(
            compound_id,
            child,
            TopLocLocation::identity(),
            orientation,
        );
        let _ = storage.allocate_ref_uid(super::ref_id::RefKind::Child, child_ref.index);
        BRepGraph::mark_ref_modified_parts(storage, layer_registry, child_ref.to_ref_id());
        child_ref
    }

    /// `CompoundOps::ReplaceChild` (`EditorView.cxx:4886-4899`).
    pub fn replace_child(&mut self, child_ref: ChildRefId, new_child: NodeId) {
        let storage = self.graph.storage();
        if !child_ref.is_valid_in(storage.nb_child_refs()) {
            return;
        }
        let parent = storage.child_ref(child_ref).parent_compound_id;
        let item = ItemId::from_node(parent.to_node_id());
        let unlocked = {
            let gen = super::editor::EditorGen::new(self.graph);
            gen.require_unlocked(item) && gen.require_no_active_guard(item)
        };
        if !unlocked {
            return;
        }
        super::editor::EditorGen::new(self.graph).set_child_ref_child_node_id(child_ref, new_child);
    }
}

/// `EditorView::ProductOps` mutation subset.
pub struct ProductOps<'a> {
    graph: &'a mut BRepGraph,
}

impl<'a> ProductOps<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `AppendDocumentRoot` (`EditorView.cxx:1752-1776`).
    pub fn append_document_root(&mut self, product_id: super::ProductId) {
        let storage = self.graph.storage();
        if !product_id.is_valid_in(storage.nb(NodeKind::Product))
            || storage.is_node_removed(product_id.to_node_id())
        {
            return;
        }
        let item = ItemId::from_node(product_id.to_node_id());
        let unlocked = {
            let gen = super::editor::EditorGen::new(self.graph);
            gen.require_unlocked(item) && gen.require_no_active_guard(item)
        };
        if !unlocked {
            return;
        }
        let BRepGraph { storage, layer_registry, .. } = self.graph;
        if storage.root_product_ids.iter().any(|p| *p == product_id) {
            return;
        }
        storage.root_product_ids.push(product_id);
        BRepGraph::mark_node_modified_parts(storage, layer_registry, product_id.to_node_id());
    }
}

impl super::editor::EditorGen<'_> {
    /// `Editor().Compounds()`.
    pub fn compounds(&mut self) -> CompoundOps<'_> {
        CompoundOps::new(self.graph)
    }

    /// `Editor().Products()`.
    pub fn products(&mut self) -> ProductOps<'_> {
        ProductOps::new(self.graph)
    }
}
