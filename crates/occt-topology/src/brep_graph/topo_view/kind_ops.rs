//! Per-kind `TopoView::*Ops` (`BRepGraph_TopoView.cxx:50-931`).

use std::sync::Arc;

use occt_core::poly::Triangulation;
use occt_core::toploc::TopLocLocation;
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use super::super::definition::{
    CoEdgeDef, CompSolidDef, CompoundDef, EdgeDef, FaceDef, OccurrenceDef, ProductDef, ShellDef,
    SolidDef, VertexDef, WireDef,
};
use super::super::graph::BRepGraph;
use super::super::node_id::{NodeId, NodeKind};
use super::super::relations::{
    CompSolidRelations, CompoundRelations, EdgeRelations, FaceRelations, OccurrenceRelations,
    ProductRelations, ShellRelations, SolidRelations, VertexRelations, WireRelations,
};
use super::super::rep_id::RepKind;
use super::super::reverse_iterator::{FacesOfEdge, WiresOfEdge};
use super::super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};

/// `TopoView::FaceOps` (`hxx:63`, `cxx:50-116`).
pub struct FaceOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> FaceOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    /// `Faces().Nb` (`cxx:50-53`).
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Face)
    }

    /// `Faces().NbActive` (`cxx:57-60`).
    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Face)
    }

    /// `Faces().StartId`.
    pub fn start_id(&self) -> FaceId {
        FaceId::start()
    }

    /// `Faces().EndId`.
    pub fn end_id(&self) -> FaceId {
        FaceId::new(self.nb())
    }

    /// `Faces().Definition` (`cxx:64-68`).
    pub fn definition(&self, face: FaceId) -> &'a FaceDef {
        &self.graph.storage().faces[face.index as usize]
    }

    /// `Faces().Relations` (`cxx:72-76`).
    pub fn relations(&self, face: FaceId) -> &'a FaceRelations {
        self.graph.storage().face_relations(face)
    }

    /// `Faces().Surface` (`cxx:80-96`).
    pub fn surface(&self, face: FaceId) -> Option<Arc<dyn Surface>> {
        let storage = self.graph.storage();
        if !face.is_valid_in(storage.nb(NodeKind::Face))
            || storage.is_node_removed(face.to_node_id())
        {
            return None;
        }
        let def = storage.face(face);
        if !def.surface_rep_id.is_valid_in(storage.nb_face_surfaces())
            || storage.is_rep_removed(RepKind::FaceSurface, def.surface_rep_id.index)
        {
            return None;
        }
        storage.face_surface_rep(def.surface_rep_id).surface.clone()
    }

    /// `Faces().ActiveTriangulation` (`cxx:100-116`).
    pub fn active_triangulation(&self, face: FaceId) -> Option<Arc<Triangulation>> {
        let storage = self.graph.storage();
        if !face.is_valid_in(storage.nb(NodeKind::Face))
            || storage.is_node_removed(face.to_node_id())
        {
            return None;
        }
        let def = storage.face(face);
        if !def
            .triangulation_rep_id
            .is_valid_in(storage.nb_face_triangulations())
            || storage.is_rep_removed(RepKind::FaceTriangulation, def.triangulation_rep_id.index)
        {
            return None;
        }
        storage
            .face_triangulation_rep(def.triangulation_rep_id)
            .triangulation
            .clone()
    }
}

/// `TopoView::EdgeOps` (`hxx:112`, `cxx:120-268`).
pub struct EdgeOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> EdgeOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    /// `Edges().Nb` (`cxx:120-123`).
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Edge)
    }

    /// `Edges().NbActive` (`cxx:127-130`).
    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Edge)
    }

    /// `Edges().StartId`.
    pub fn start_id(&self) -> EdgeId {
        EdgeId::start()
    }

    /// `Edges().EndId`.
    pub fn end_id(&self) -> EdgeId {
        EdgeId::new(self.nb())
    }

    /// `Edges().Definition` (`cxx:134-138`).
    pub fn definition(&self, edge: EdgeId) -> &'a EdgeDef {
        &self.graph.storage().edges[edge.index as usize]
    }

    /// `Edges().Relations` (`cxx:142-146`).
    pub fn relations(&self, edge: EdgeId) -> &'a EdgeRelations {
        self.graph.storage().edge_relations(edge)
    }

    /// `Edges().WiresOf` (`cxx:213-216`).
    pub fn wires_of(&self, edge: EdgeId) -> WiresOfEdge<'a> {
        WiresOfEdge::new(self.graph, edge)
    }

    /// `Edges().WiresOf` with start index (`cxx:220-224`).
    pub fn wires_of_from(&self, edge: EdgeId, start_index: u32) -> WiresOfEdge<'a> {
        WiresOfEdge::from_index(self.graph, edge, start_index)
    }

    /// `Edges().FacesOf` (`cxx:228-231`).
    pub fn faces_of(&self, edge: EdgeId) -> FacesOfEdge<'a> {
        FacesOfEdge::new(self.graph, edge)
    }

    /// `Edges().FacesOf` with start index (`cxx:235-239`).
    pub fn faces_of_from(&self, edge: EdgeId, start_index: u32) -> FacesOfEdge<'a> {
        FacesOfEdge::from_index(self.graph, edge, start_index)
    }

    /// `Edges().NbFaces` (`cxx:150-209`).
    pub fn nb_faces(&self, edge: EdgeId) -> u32 {
        let storage = self.graph.storage();
        if !edge.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(edge.to_node_id())
            || storage.nb_active(NodeKind::Face) == 0
        {
            return 0;
        }
        let coedges = &storage.edge_relations(edge).coedge_ids;
        if coedges.is_empty() {
            return 0;
        }
        let mut seen: Vec<FaceId> = Vec::with_capacity(coedges.len().min(32));
        for &coedge_id in coedges {
            if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
                || storage.is_node_removed(coedge_id.to_node_id())
            {
                continue;
            }
            let face = storage.coedge(coedge_id).face_id;
            if !face.is_valid_in(storage.nb(NodeKind::Face))
                || storage.is_node_removed(face.to_node_id())
            {
                continue;
            }
            if seen.iter().any(|f| *f == face) {
                continue;
            }
            seen.push(face);
        }
        seen.len() as u32
    }

    /// `Edges().CoEdges` (`cxx:243-249`).
    pub fn coedges(&self, edge: EdgeId) -> &'a [CoEdgeId] {
        let storage = self.graph.storage();
        if edge.is_valid_in(storage.nb(NodeKind::Edge)) {
            storage.edge_relations(edge).coedge_ids.as_slice()
        } else {
            &[]
        }
    }

    /// `Edges().Curve3D` (`cxx:253-268`).
    pub fn curve3d(&self, edge: EdgeId) -> Option<Arc<dyn Curve>> {
        let storage = self.graph.storage();
        if !edge.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(edge.to_node_id())
        {
            return None;
        }
        let def = storage.edge(edge);
        if !def.curve3d_rep_id.is_valid_in(storage.nb_edge_curves3d())
            || storage.is_rep_removed(RepKind::EdgeCurve3D, def.curve3d_rep_id.index)
        {
            return None;
        }
        storage.edge_curve3d_rep(def.curve3d_rep_id).curve.clone()
    }
}

/// `TopoView::VertexOps` (`hxx:191`, `cxx:272-309`).
pub struct VertexOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> VertexOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Vertex)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Vertex)
    }

    pub fn start_id(&self) -> VertexId {
        VertexId::start()
    }

    pub fn end_id(&self) -> VertexId {
        VertexId::new(self.nb())
    }

    pub fn definition(&self, vertex: VertexId) -> &'a VertexDef {
        &self.graph.storage().vertices[vertex.index as usize]
    }

    pub fn relations(&self, vertex: VertexId) -> &'a VertexRelations {
        self.graph.storage().vertex_relations(vertex)
    }

    /// `Vertices().Edges` (`cxx:302-309`).
    pub fn edges(&self, vertex: VertexId) -> &'a [EdgeId] {
        let storage = self.graph.storage();
        if vertex.is_valid_in(storage.nb(NodeKind::Vertex)) {
            storage.vertex_relations(vertex).edge_ids.as_slice()
        } else {
            &[]
        }
    }
}

/// `TopoView::WireOps` (`hxx:233`, `cxx:313-339`).
pub struct WireOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> WireOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Wire)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Wire)
    }

    pub fn start_id(&self) -> WireId {
        WireId::start()
    }

    pub fn end_id(&self) -> WireId {
        WireId::new(self.nb())
    }

    pub fn definition(&self, wire: WireId) -> &'a WireDef {
        &self.graph.storage().wires[wire.index as usize]
    }

    pub fn relations(&self, wire: WireId) -> &'a WireRelations {
        self.graph.storage().wire_relations(wire)
    }
}

/// `TopoView::ShellOps` (`hxx:270`, `cxx:343-369`).
pub struct ShellOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> ShellOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Shell)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Shell)
    }

    pub fn start_id(&self) -> ShellId {
        ShellId::start()
    }

    pub fn end_id(&self) -> ShellId {
        ShellId::new(self.nb())
    }

    pub fn definition(&self, shell: ShellId) -> &'a ShellDef {
        &self.graph.storage().shells[shell.index as usize]
    }

    pub fn relations(&self, shell: ShellId) -> &'a ShellRelations {
        self.graph.storage().shell_relations(shell)
    }
}

/// `TopoView::SolidOps` (`hxx:307`, `cxx:373-399`).
pub struct SolidOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> SolidOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Solid)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Solid)
    }

    pub fn start_id(&self) -> SolidId {
        SolidId::start()
    }

    pub fn end_id(&self) -> SolidId {
        SolidId::new(self.nb())
    }

    pub fn definition(&self, solid: SolidId) -> &'a SolidDef {
        &self.graph.storage().solids[solid.index as usize]
    }

    pub fn relations(&self, solid: SolidId) -> &'a SolidRelations {
        self.graph.storage().solid_relations(solid)
    }
}

/// `TopoView::CoEdgeOps` (`hxx:344`, `cxx:403-511`).
pub struct CoEdgeOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> CoEdgeOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::CoEdge)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::CoEdge)
    }

    pub fn start_id(&self) -> CoEdgeId {
        CoEdgeId::start()
    }

    pub fn end_id(&self) -> CoEdgeId {
        CoEdgeId::new(self.nb())
    }

    pub fn definition(&self, coedge: CoEdgeId) -> &'a CoEdgeDef {
        &self.graph.storage().coedges[coedge.index as usize]
    }

    /// `CoEdges().Edge` (`cxx:425-447`).
    pub fn edge(&self, coedge: CoEdgeId) -> EdgeId {
        let storage = self.graph.storage();
        if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return EdgeId::invalid();
        }
        if storage.is_node_removed(coedge.to_node_id()) {
            return EdgeId::invalid();
        }
        let child = storage.coedge(coedge).child_edge_id;
        if !child.is_valid_in(storage.nb(NodeKind::Edge)) {
            return EdgeId::invalid();
        }
        if storage.is_node_removed(child.to_node_id()) {
            return EdgeId::invalid();
        }
        child
    }

    /// `CoEdges().Face` (`cxx:451-473`).
    pub fn face(&self, coedge: CoEdgeId) -> FaceId {
        let storage = self.graph.storage();
        if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            return FaceId::invalid();
        }
        if storage.is_node_removed(coedge.to_node_id()) {
            return FaceId::invalid();
        }
        let face = storage.coedge(coedge).face_id;
        if !face.is_valid_in(storage.nb(NodeKind::Face)) {
            return FaceId::invalid();
        }
        if storage.is_node_removed(face.to_node_id()) {
            return FaceId::invalid();
        }
        face
    }

    /// `CoEdges().Wire` (`cxx:477-491`).
    pub fn wire(&self, coedge: CoEdgeId) -> WireId {
        let storage = self.graph.storage();
        if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge.to_node_id())
        {
            return WireId::invalid();
        }
        let wire = storage.coedge(coedge).parent_wire_id;
        if !wire.is_valid_in(storage.nb(NodeKind::Wire))
            || storage.is_node_removed(wire.to_node_id())
        {
            return WireId::invalid();
        }
        wire
    }

    /// `CoEdges().Curve2D` (`cxx:495-511`).
    pub fn curve2d(&self, coedge: CoEdgeId) -> Option<Arc<dyn Curve2d>> {
        let storage = self.graph.storage();
        if !coedge.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge.to_node_id())
        {
            return None;
        }
        let def = storage.coedge(coedge);
        if !def.curve2d_rep_id.is_valid_in(storage.nb_coedge_curves2d())
            || storage.is_rep_removed(RepKind::CoEdgeCurve2D, def.curve2d_rep_id.index)
        {
            return None;
        }
        storage.coedge_curve2d_rep(def.curve2d_rep_id).curve.clone()
    }
}

/// `TopoView::CompoundOps` (`hxx:394`, `cxx:515-541`).
pub struct CompoundOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> CompoundOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Compound)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Compound)
    }

    pub fn start_id(&self) -> CompoundId {
        CompoundId::start()
    }

    pub fn end_id(&self) -> CompoundId {
        CompoundId::new(self.nb())
    }

    pub fn definition(&self, compound: CompoundId) -> &'a CompoundDef {
        &self.graph.storage().compounds[compound.index as usize]
    }

    pub fn relations(&self, compound: CompoundId) -> &'a CompoundRelations {
        self.graph.storage().compound_relations(compound)
    }
}

/// `TopoView::CompSolidOps` (`hxx:431`, `cxx:545-571`).
pub struct CompSolidOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> CompSolidOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::CompSolid)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::CompSolid)
    }

    pub fn start_id(&self) -> CompSolidId {
        CompSolidId::start()
    }

    pub fn end_id(&self) -> CompSolidId {
        CompSolidId::new(self.nb())
    }

    pub fn definition(&self, compsolid: CompSolidId) -> &'a CompSolidDef {
        &self.graph.storage().compsolids[compsolid.index as usize]
    }

    pub fn relations(&self, compsolid: CompSolidId) -> &'a CompSolidRelations {
        self.graph.storage().compsolid_relations(compsolid)
    }
}

/// `TopoView::ProductOps` (`hxx:468`, `cxx:575-816`).
pub struct ProductOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> ProductOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Product)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Product)
    }

    pub fn start_id(&self) -> ProductId {
        ProductId::start()
    }

    pub fn end_id(&self) -> ProductId {
        ProductId::new(self.nb())
    }

    pub fn definition(&self, product: ProductId) -> &'a ProductDef {
        &self.graph.storage().products[product.index as usize]
    }

    pub fn relations(&self, product: ProductId) -> &'a ProductRelations {
        self.graph.storage().product_relations(product)
    }

    /// `Products().ShapeRoot` (`cxx:605-645`).
    pub fn shape_root(&self, product: ProductId) -> NodeId {
        let storage = self.graph.storage();
        if !product.is_valid_in(storage.nb(NodeKind::Product)) {
            return NodeId::default();
        }
        if storage.is_node_removed(product.to_node_id()) {
            return NodeId::default();
        }
        for &ref_id in &storage.product_relations(product).occurrence_ref_ids {
            if storage.is_ref_removed(ref_id.to_ref_id()) {
                continue;
            }
            let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
            if storage.is_node_removed(occ_id.to_node_id()) {
                continue;
            }
            let child = storage.occurrence(occ_id).child_node_id;
            if !child.is_valid() || child.kind.is_assembly() {
                continue;
            }
            if storage.base_def(child).is_some() && !storage.is_node_removed(child) {
                return child;
            }
        }
        NodeId::default()
    }

    /// `Products().IsAssembly` (`cxx:647-679`).
    pub fn is_assembly(&self, product: ProductId) -> bool {
        let storage = self.graph.storage();
        if !product.is_valid_in(storage.nb(NodeKind::Product))
            || storage.is_node_removed(product.to_node_id())
        {
            return false;
        }
        for &ref_id in &storage.product_relations(product).occurrence_ref_ids {
            if storage.is_ref_removed(ref_id.to_ref_id()) {
                continue;
            }
            let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
            if storage.is_node_removed(occ_id.to_node_id()) {
                continue;
            }
            if storage.occurrence(occ_id).child_node_id.kind == NodeKind::Product {
                return true;
            }
        }
        false
    }

    /// `Products().IsPart` (`cxx:683-716`).
    pub fn is_part(&self, product: ProductId) -> bool {
        let storage = self.graph.storage();
        if !product.is_valid_in(storage.nb(NodeKind::Product))
            || storage.is_node_removed(product.to_node_id())
        {
            return false;
        }
        for &ref_id in &storage.product_relations(product).occurrence_ref_ids {
            if storage.is_ref_removed(ref_id.to_ref_id()) {
                continue;
            }
            let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
            if storage.is_node_removed(occ_id.to_node_id()) {
                continue;
            }
            let child = storage.occurrence(occ_id).child_node_id;
            if child.is_valid() && !child.kind.is_assembly() {
                return true;
            }
        }
        false
    }

    /// `Products().ShapeRootNode` (`cxx:720-754`).
    pub fn shape_root_node(&self, product: ProductId) -> NodeId {
        let storage = self.graph.storage();
        if !product.is_valid_in(storage.nb(NodeKind::Product))
            || storage.is_node_removed(product.to_node_id())
        {
            return NodeId::default();
        }
        for &ref_id in &storage.product_relations(product).occurrence_ref_ids {
            if storage.is_ref_removed(ref_id.to_ref_id()) {
                continue;
            }
            let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
            if storage.is_node_removed(occ_id.to_node_id()) {
                continue;
            }
            let child = storage.occurrence(occ_id).child_node_id;
            if child.is_valid() && !child.kind.is_assembly() {
                return child;
            }
        }
        NodeId::default()
    }

    /// `Products().NbComponents` (`cxx:758-781`).
    ///
    /// Inlines `RefsOccurrenceOfProduct` by walking active occurrence refs.
    pub fn nb_components(&self, product: ProductId) -> u32 {
        let storage = self.graph.storage();
        if !product.is_valid_in(storage.nb(NodeKind::Product))
            || storage.is_node_removed(product.to_node_id())
        {
            return 0;
        }
        let mut count = 0u32;
        for &ref_id in &storage.product_relations(product).occurrence_ref_ids {
            if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
            if occ_id.is_valid_in(storage.nb(NodeKind::Occurrence))
                && !storage.is_node_removed(occ_id.to_node_id())
            {
                count += 1;
            }
        }
        count
    }

    /// `Products().Component` (`cxx:785-816`).
    pub fn component(&self, product: ProductId, component_idx: i32) -> OccurrenceId {
        let storage = self.graph.storage();
        if !product.is_valid_in(storage.nb(NodeKind::Product)) || component_idx < 0 {
            return OccurrenceId::invalid();
        }
        if storage.is_node_removed(product.to_node_id()) {
            return OccurrenceId::invalid();
        }
        let mut active_index = 0i32;
        for &ref_id in &storage.product_relations(product).occurrence_ref_ids {
            if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let occ_id = storage.occurrence_ref(ref_id).child_occurrence_id;
            if !occ_id.is_valid_in(storage.nb(NodeKind::Occurrence))
                || storage.is_node_removed(occ_id.to_node_id())
            {
                continue;
            }
            if active_index == component_idx {
                return occ_id;
            }
            active_index += 1;
        }
        OccurrenceId::invalid()
    }
}

/// `TopoView::OccurrenceOps` (`hxx:535`, `cxx:820-931`).
pub struct OccurrenceOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> OccurrenceOps<'a> {
    pub(super) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    pub fn nb(&self) -> u32 {
        self.graph.storage().nb(NodeKind::Occurrence)
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active(NodeKind::Occurrence)
    }

    pub fn start_id(&self) -> OccurrenceId {
        OccurrenceId::start()
    }

    pub fn end_id(&self) -> OccurrenceId {
        OccurrenceId::new(self.nb())
    }

    pub fn definition(&self, occurrence: OccurrenceId) -> &'a OccurrenceDef {
        &self.graph.storage().occurrences[occurrence.index as usize]
    }

    pub fn relations(&self, occurrence: OccurrenceId) -> &'a OccurrenceRelations {
        self.graph.storage().occurrence_relations(occurrence)
    }

    /// `Occurrences().Product` (`cxx:850-875`).
    pub fn product(&self, occurrence: OccurrenceId) -> ProductId {
        let storage = self.graph.storage();
        if !occurrence.is_valid_in(storage.nb(NodeKind::Occurrence)) {
            return ProductId::invalid();
        }
        if storage.is_node_removed(occurrence.to_node_id()) {
            return ProductId::invalid();
        }
        let child = storage.occurrence(occurrence).child_node_id;
        if !child.is_valid() || child.kind != NodeKind::Product {
            return ProductId::invalid();
        }
        let product_id = ProductId::from_node_id(child);
        if !product_id.is_valid_in(storage.nb(NodeKind::Product))
            || storage.is_node_removed(product_id.to_node_id())
        {
            return ProductId::invalid();
        }
        product_id
    }

    /// `Occurrences().ParentProduct` (`cxx:879-907`).
    pub fn parent_product(&self, occurrence: OccurrenceId) -> ProductId {
        let storage = self.graph.storage();
        if !occurrence.is_valid_in(storage.nb(NodeKind::Occurrence)) {
            return ProductId::invalid();
        }
        if storage.is_node_removed(occurrence.to_node_id()) {
            return ProductId::invalid();
        }
        for &ref_id in &storage.occurrence_relations(occurrence).parent_occurrence_ref_ids {
            if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            let parent = storage.occurrence_ref(ref_id).parent_product_id;
            if parent.is_valid_in(storage.nb(NodeKind::Product))
                && !storage.is_node_removed(parent.to_node_id())
            {
                return parent;
            }
        }
        ProductId::invalid()
    }

    /// `Occurrences().OccurrenceLocation` (`cxx:911-931`).
    pub fn occurrence_location(&self, occurrence: OccurrenceId) -> TopLocLocation {
        let storage = self.graph.storage();
        if !occurrence.is_valid_in(storage.nb(NodeKind::Occurrence)) {
            return TopLocLocation::identity();
        }
        for &ref_id in &storage.occurrence_relations(occurrence).parent_occurrence_ref_ids {
            if !ref_id.is_valid_in(storage.nb_occurrence_refs())
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                continue;
            }
            return storage.occurrence_ref(ref_id).local_location.clone();
        }
        TopLocLocation::identity()
    }
}
