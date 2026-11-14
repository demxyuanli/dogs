//! `BRepGraph_SupplementEditor` — mutation facade for LayerTopoSupplement.
//!
//! Source: `BRepGraph_SupplementEditor.hxx` / `.cxx` (`Attach` `:51-64`,
//! typed AttachTo* `:68-134`, `RemoveAttachment` `:138-143`).

use crate::shape::TopoShape;

use super::graph::BRepGraph;
use super::layer_topo_supplement::AttachmentKind;
use super::node_id::{
    CompSolidId, CompoundId, EdgeId, FaceId, NodeId, NodeKind, ShellId, SolidId, VertexId,
};

/// `BRepGraph_SupplementEditor` (`hxx:21`).
pub struct SupplementEditor<'a> {
    graph: &'a mut BRepGraph,
}

impl<'a> SupplementEditor<'a> {
    pub(crate) fn new(graph: &'a mut BRepGraph) -> Self {
        Self { graph }
    }

    /// `Attach` (`cxx:51-64`).
    pub fn attach(&mut self, owner: NodeId, kind: AttachmentKind, shape: &TopoShape) -> u64 {
        if !is_valid_supplement_owner(self.graph, owner) || shape.is_null() {
            return 0;
        }
        self.graph
            .layer_topo_supplement_mut()
            .add_attachment(owner, kind, shape)
    }

    /// `AttachToVertex` (`cxx:68-74`).
    pub fn attach_to_vertex(
        &mut self,
        vertex: VertexId,
        shape: &TopoShape,
        kind: AttachmentKind,
    ) -> u64 {
        self.attach(vertex.to_node_id(), kind, shape)
    }

    /// `AttachToEdge` (`cxx:78-84`).
    pub fn attach_to_edge(
        &mut self,
        edge: EdgeId,
        shape: &TopoShape,
        kind: AttachmentKind,
    ) -> u64 {
        self.attach(edge.to_node_id(), kind, shape)
    }

    /// `AttachToFace` (`cxx:88-94`).
    pub fn attach_to_face(
        &mut self,
        face: FaceId,
        shape: &TopoShape,
        kind: AttachmentKind,
    ) -> u64 {
        self.attach(face.to_node_id(), kind, shape)
    }

    /// `AttachToSolid` (`cxx:98-104`).
    pub fn attach_to_solid(
        &mut self,
        solid: SolidId,
        shape: &TopoShape,
        kind: AttachmentKind,
    ) -> u64 {
        self.attach(solid.to_node_id(), kind, shape)
    }

    /// `AttachToCompSolid` (`cxx:108-114`).
    pub fn attach_to_compsolid(
        &mut self,
        compsolid: CompSolidId,
        shape: &TopoShape,
        kind: AttachmentKind,
    ) -> u64 {
        self.attach(compsolid.to_node_id(), kind, shape)
    }

    /// `AttachToShell` (`cxx:118-124`).
    pub fn attach_to_shell(
        &mut self,
        shell: ShellId,
        shape: &TopoShape,
        kind: AttachmentKind,
    ) -> u64 {
        self.attach(shell.to_node_id(), kind, shape)
    }

    /// `AttachToCompound` (`cxx:128-134`).
    pub fn attach_to_compound(
        &mut self,
        compound: CompoundId,
        shape: &TopoShape,
        kind: AttachmentKind,
    ) -> u64 {
        self.attach(compound.to_node_id(), kind, shape)
    }

    /// `RemoveAttachment` (`cxx:138-143`).
    pub fn remove_attachment(&mut self, uid: u64) -> bool {
        self.graph.layer_topo_supplement_mut().remove_attachment(uid)
    }
}

fn is_valid_supplement_owner(graph: &BRepGraph, owner: NodeId) -> bool {
    if !owner.is_valid() {
        return false;
    }
    match owner.kind {
        NodeKind::Vertex
        | NodeKind::Edge
        | NodeKind::Face
        | NodeKind::Shell
        | NodeKind::Solid
        | NodeKind::CompSolid
        | NodeKind::Compound => {}
        NodeKind::Wire | NodeKind::CoEdge | NodeKind::Product | NodeKind::Occurrence => {
            return false;
        }
    }
    !graph.topo().gen().is_removed(owner)
}
