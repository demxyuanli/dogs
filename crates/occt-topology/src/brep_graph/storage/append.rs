//! Append and typed accessors for BRepGraphInc_Storage definitions and refs.

use super::super::definition::{
    CoEdgeDef, CompSolidDef, CompoundDef, EdgeDef, FaceDef, OccurrenceDef, ProductDef, ShellDef,
    SolidDef, VertexDef, WireDef,
};
use super::super::ref_id::{
    ChildRefId, FaceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::super::reference::{
    ChildRef, FaceRef, ShellRef, SolidRef, VertexRef, WireRef,
};
use super::super::relations::{
    CompSolidRelations, CompoundRelations, EdgeRelations, FaceRelations, OccurrenceRelations,
    ProductRelations, ShellRelations, SolidRelations, VertexRelations, WireRelations,
};
use super::super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};
use super::Storage;

impl Storage {
    pub fn append_vertex(&mut self, def: VertexDef) -> VertexId {
        let id = VertexId::new(self.vertices.len() as u32);
        self.vertices.push(def);
        self.vertex_relations.push(VertexRelations::default());
        id
    }

    pub fn append_edge(&mut self, def: EdgeDef) -> EdgeId {
        let id = EdgeId::new(self.edges.len() as u32);
        self.edges.push(def);
        self.edge_relations.push(EdgeRelations::default());
        id
    }

    pub fn append_coedge(&mut self, def: CoEdgeDef) -> CoEdgeId {
        let id = CoEdgeId::new(self.coedges.len() as u32);
        self.coedges.push(def);
        id
    }

    pub fn append_wire(&mut self, def: WireDef) -> WireId {
        let id = WireId::new(self.wires.len() as u32);
        self.wires.push(def);
        self.wire_relations.push(WireRelations::default());
        id
    }

    pub fn append_face(&mut self, def: FaceDef) -> FaceId {
        let id = FaceId::new(self.faces.len() as u32);
        self.faces.push(def);
        self.face_relations.push(FaceRelations::default());
        id
    }

    pub fn append_shell(&mut self, def: ShellDef) -> ShellId {
        let id = ShellId::new(self.shells.len() as u32);
        self.shells.push(def);
        self.shell_relations.push(ShellRelations::default());
        id
    }

    pub fn append_solid(&mut self, def: SolidDef) -> SolidId {
        let id = SolidId::new(self.solids.len() as u32);
        self.solids.push(def);
        self.solid_relations.push(SolidRelations::default());
        id
    }

    pub fn append_compound(&mut self, def: CompoundDef) -> CompoundId {
        let id = CompoundId::new(self.compounds.len() as u32);
        self.compounds.push(def);
        self.compound_relations.push(CompoundRelations::default());
        id
    }

    pub fn append_compsolid(&mut self, def: CompSolidDef) -> CompSolidId {
        let id = CompSolidId::new(self.compsolids.len() as u32);
        self.compsolids.push(def);
        self.compsolid_relations.push(CompSolidRelations::default());
        id
    }

    pub fn append_product(&mut self, def: ProductDef) -> ProductId {
        let id = ProductId::new(self.products.len() as u32);
        self.products.push(def);
        self.product_relations.push(ProductRelations::default());
        id
    }

    pub fn append_occurrence(&mut self, def: OccurrenceDef) -> OccurrenceId {
        let id = OccurrenceId::new(self.occurrences.len() as u32);
        self.occurrences.push(def);
        self.occurrence_relations.push(OccurrenceRelations::default());
        id
    }

    pub fn append_vertex_ref(&mut self) -> VertexRefId {
        let id = VertexRefId::new(self.vertex_refs.len() as u32);
        self.vertex_refs.push(VertexRef::default());
        id
    }

    pub fn append_wire_ref(&mut self) -> WireRefId {
        let id = WireRefId::new(self.wire_refs.len() as u32);
        self.wire_refs.push(WireRef::default());
        id
    }

    pub fn append_face_ref(&mut self) -> FaceRefId {
        let id = FaceRefId::new(self.face_refs.len() as u32);
        self.face_refs.push(FaceRef::default());
        id
    }

    pub fn append_shell_ref(&mut self) -> ShellRefId {
        let id = ShellRefId::new(self.shell_refs.len() as u32);
        self.shell_refs.push(ShellRef::default());
        id
    }

    pub fn append_solid_ref(&mut self) -> SolidRefId {
        let id = SolidRefId::new(self.solid_refs.len() as u32);
        self.solid_refs.push(SolidRef::default());
        id
    }

    pub fn append_child_ref(&mut self) -> ChildRefId {
        let id = ChildRefId::new(self.child_refs.len() as u32);
        self.child_refs.push(ChildRef::default());
        id
    }

    pub fn vertex_ref(&self, id: VertexRefId) -> &VertexRef {
        &self.vertex_refs[id.index as usize]
    }

    pub fn wire_ref(&self, id: WireRefId) -> &WireRef {
        &self.wire_refs[id.index as usize]
    }

    pub fn face_ref(&self, id: FaceRefId) -> &FaceRef {
        &self.face_refs[id.index as usize]
    }

    pub fn shell_ref(&self, id: ShellRefId) -> &ShellRef {
        &self.shell_refs[id.index as usize]
    }

    pub fn solid_ref(&self, id: SolidRefId) -> &SolidRef {
        &self.solid_refs[id.index as usize]
    }

    pub fn child_ref(&self, id: ChildRefId) -> &ChildRef {
        &self.child_refs[id.index as usize]
    }

    pub fn coedge(&self, id: CoEdgeId) -> &CoEdgeDef {
        &self.coedges[id.index as usize]
    }

    pub fn edge(&self, id: EdgeId) -> &EdgeDef {
        &self.edges[id.index as usize]
    }

    pub fn edge_mut(&mut self, id: EdgeId) -> &mut EdgeDef {
        &mut self.edges[id.index as usize]
    }

    pub fn vertex(&self, id: VertexId) -> &VertexDef {
        &self.vertices[id.index as usize]
    }

    pub fn vertex_mut(&mut self, id: VertexId) -> &mut VertexDef {
        &mut self.vertices[id.index as usize]
    }

    pub fn face_relations(&self, id: FaceId) -> &FaceRelations {
        &self.face_relations[id.index as usize]
    }

    pub fn wire_relations(&self, id: WireId) -> &WireRelations {
        &self.wire_relations[id.index as usize]
    }

    pub fn edge_relations(&self, id: EdgeId) -> &EdgeRelations {
        &self.edge_relations[id.index as usize]
    }

    pub fn shell_relations(&self, id: ShellId) -> &ShellRelations {
        &self.shell_relations[id.index as usize]
    }

    pub fn solid_relations(&self, id: SolidId) -> &SolidRelations {
        &self.solid_relations[id.index as usize]
    }

    pub fn compound_relations(&self, id: CompoundId) -> &CompoundRelations {
        &self.compound_relations[id.index as usize]
    }

    pub fn compsolid_relations(&self, id: CompSolidId) -> &CompSolidRelations {
        &self.compsolid_relations[id.index as usize]
    }
}
