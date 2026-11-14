//! `BRepGraph::TopoView` — read-only topology / adjacency / geometry queries.
//!
//! Source: `BRepGraph_TopoView.hxx` / `.cxx`.

mod kind_ops;

pub use kind_ops::{
    CoEdgeOps, CompSolidOps, CompoundOps, EdgeOps, FaceOps, OccurrenceOps, ProductOps, ShellOps,
    SolidOps, VertexOps, WireOps,
};

use super::definition::BaseDef;
use super::graph::BRepGraph;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::{ChildRefId, OccurrenceRefId};

/// `BRepGraph::TopoView` (`TopoView.hxx:59`).
pub struct TopoView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> TopoView<'a> {
    pub(crate) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    /// `Topo().Faces()`.
    pub fn faces(&self) -> FaceOps<'a> {
        FaceOps::new(self.graph)
    }

    /// `Topo().Edges()`.
    pub fn edges(&self) -> EdgeOps<'a> {
        EdgeOps::new(self.graph)
    }

    /// `Topo().Vertices()`.
    pub fn vertices(&self) -> VertexOps<'a> {
        VertexOps::new(self.graph)
    }

    /// `Topo().Wires()`.
    pub fn wires(&self) -> WireOps<'a> {
        WireOps::new(self.graph)
    }

    /// `Topo().Shells()`.
    pub fn shells(&self) -> ShellOps<'a> {
        ShellOps::new(self.graph)
    }

    /// `Topo().Solids()`.
    pub fn solids(&self) -> SolidOps<'a> {
        SolidOps::new(self.graph)
    }

    /// `Topo().CoEdges()`.
    pub fn coedges(&self) -> CoEdgeOps<'a> {
        CoEdgeOps::new(self.graph)
    }

    /// `Topo().Compounds()`.
    pub fn compounds(&self) -> CompoundOps<'a> {
        CompoundOps::new(self.graph)
    }

    /// `Topo().CompSolids()`.
    pub fn compsolids(&self) -> CompSolidOps<'a> {
        CompSolidOps::new(self.graph)
    }

    /// `Topo().Products()`.
    pub fn products(&self) -> ProductOps<'a> {
        ProductOps::new(self.graph)
    }

    /// `Topo().Occurrences()`.
    pub fn occurrences(&self) -> OccurrenceOps<'a> {
        OccurrenceOps::new(self.graph)
    }

    /// `Topo().Gen()`.
    pub fn gen(&self) -> GenOps<'a> {
        GenOps {
            graph: self.graph,
        }
    }

    /// `Topo().Geometry()`.
    pub fn geometry(&self) -> GeometryOps<'a> {
        GeometryOps {
            graph: self.graph,
        }
    }
}

/// `TopoView::GenOps` (`hxx:589`, `cxx:977-1080`).
pub struct GenOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> GenOps<'a> {
    /// `Gen().TopoEntity` (`cxx:977-981` via `BRepGraph::topoEntity` `:223-279`).
    ///
    /// Returns `None` when the id is invalid or out of range. Soft-removed
    /// nodes still yield a definition (matches `topoEntity` cxx; hxx comment
    /// mentioning soft-remove is not applied in that helper).
    pub fn topo_entity(&self, id: NodeId) -> Option<&'a BaseDef> {
        self.graph.storage().base_def(id)
    }

    /// `Gen().CompoundRefIds` (`cxx:985-989`).
    pub fn compound_ref_ids(&self, child: NodeId) -> &'a [ChildRefId] {
        self.graph.storage().compound_refs_of_node(child)
    }

    /// `Gen().OccurrenceRefIds` (`cxx:993-997`).
    pub fn occurrence_ref_ids(&self, child: NodeId) -> &'a [OccurrenceRefId] {
        self.graph.storage().occurrence_refs_of_node(child)
    }

    /// `Gen().HasCompoundParents` (`cxx:1001-1004`).
    pub fn has_compound_parents(&self, node: NodeId) -> bool {
        self.graph.storage().has_compound_parent(node)
    }

    /// `Gen().HasOccurrenceParents` (`cxx:1008-1011`).
    pub fn has_occurrence_parents(&self, node: NodeId) -> bool {
        self.graph.storage().has_occurrence_parent(node)
    }

    /// `Gen().NbNodes` (`cxx:1015-1021`).
    pub fn nb_nodes(&self) -> u32 {
        self.graph.storage().nb_nodes()
    }

    /// `Gen().Nb(Kind)` (`cxx:1025-1055`).
    pub fn nb(&self, kind: NodeKind) -> u32 {
        self.graph.storage().nb(kind)
    }

    /// `Gen().IsValid` (`cxx:1059-1066`).
    pub fn is_valid(&self, node: NodeId) -> bool {
        node.is_valid() && node.index < self.nb(node.kind)
    }

    /// `Gen().IsActive` (`cxx:1070-1073`).
    pub fn is_active(&self, node: NodeId) -> bool {
        self.is_valid(node) && !self.graph.storage().is_node_removed(node)
    }

    /// `Gen().IsRemoved` (`cxx:1077-1080`) — invalid or soft-removed.
    pub fn is_removed(&self, node: NodeId) -> bool {
        !self.is_valid(node) || self.graph.storage().is_node_removed(node)
    }
}

/// `TopoView::GeometryOps` (`hxx:645`, `cxx:935-973`).
pub struct GeometryOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> GeometryOps<'a> {
    /// `Geometry().NbFaceSurfaces` (`cxx:935-938`).
    pub fn nb_face_surfaces(&self) -> u32 {
        self.graph.storage().nb_face_surfaces()
    }

    /// `Geometry().NbEdgeCurves3D` (`cxx:942-945`).
    pub fn nb_edge_curves3d(&self) -> u32 {
        self.graph.storage().nb_edge_curves3d()
    }

    /// `Geometry().NbCoEdgeCurves2D` (`cxx:949-952`).
    pub fn nb_coedge_curves2d(&self) -> u32 {
        self.graph.storage().nb_coedge_curves2d()
    }

    /// `Geometry().NbActiveFaceSurfaces` (`cxx:956-959`).
    pub fn nb_active_face_surfaces(&self) -> u32 {
        self.graph.storage().nb_active_face_surfaces()
    }

    /// `Geometry().NbActiveEdgeCurves3D` (`cxx:963-966`).
    pub fn nb_active_edge_curves3d(&self) -> u32 {
        self.graph.storage().nb_active_edge_curves3d()
    }

    /// `Geometry().NbActiveCoEdgeCurves2D` (`cxx:970-973`).
    pub fn nb_active_coedge_curves2d(&self) -> u32 {
        self.graph.storage().nb_active_coedge_curves2d()
    }
}
