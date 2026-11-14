//! Wire order, Attach*, and product/document-root helpers for Storage.

use occt_core::toploc::TopLocLocation;

use super::super::definition::{CoEdgeDef, OccurrenceDef, ProductDef};
use super::super::node_id::{NodeId, NodeKind};
use super::super::parity_orientation::ParityOrientation;
use super::super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::super::reference::OccurrenceRef;
use super::super::relations::{append_unique_id, ProductRelations};
use super::super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};
use super::Storage;

impl Storage {
    pub fn set_wire_coedges(&mut self, wire_id: WireId, ordered: Vec<CoEdgeId>) {
        if !wire_id.is_valid_in(self.nb(NodeKind::Wire)) {
            return;
        }
        self.wire_relations[wire_id.index as usize].coedge_ids = ordered;
    }

    /// `ReverseWireCoEdges` (`Storage.cxx:2643-2663`).
    pub fn reverse_wire_coedges(&mut self, wire_id: WireId) {
        if !wire_id.is_valid_in(self.nb(NodeKind::Wire)) {
            return;
        }
        let refs = &mut self.wire_relations[wire_id.index as usize].coedge_ids;
        let nb = refs.len();
        if nb < 2 {
            return;
        }
        let mut i = 0;
        let mut j = nb - 1;
        while i < j {
            refs.swap(i, j);
            i += 1;
            j -= 1;
        }
    }

    /// `CanonicalizeWireCoEdgeOrderStatus` (`Storage.cxx:1896-1914`).
    pub fn canonicalize_wire_coedge_order_status(
        &mut self,
        wire_id: WireId,
    ) -> super::super::wire_order::WireCoEdgeOrderStatus {
        use super::super::wire_order::{build_coedge_order, WireCoEdgeOrderStatus};
        if !wire_id.is_valid_in(self.nb(NodeKind::Wire)) {
            return WireCoEdgeOrderStatus::InvalidInput;
        }
        let current = self.wire_relations(wire_id).coedge_ids.clone();
        let (status, ordered) = build_coedge_order(self, wire_id, &current);
        if matches!(
            status,
            WireCoEdgeOrderStatus::Reordered
                | WireCoEdgeOrderStatus::ToleranceOrdered
                | WireCoEdgeOrderStatus::Partial
        ) {
            self.set_wire_coedges(wire_id, ordered);
        }
        status
    }

    /// `AppendVertexRef` + field fill (`Populate.cxx:203-214`).
    pub fn append_vertex_ref_filled(
        &mut self,
        vertex_id: VertexId,
        orientation: ParityOrientation,
        parent_edge_id: EdgeId,
    ) -> VertexRefId {
        let id = self.append_vertex_ref();
        let entry = &mut self.vertex_refs[id.index as usize];
        entry.child_vertex_id = vertex_id;
        entry.parent_edge_id = parent_edge_id;
        entry.orientation = orientation;
        id
    }

    /// `CreateCoEdgeUse` (`cxx:1927-1944`).
    pub fn create_coedge_use(
        &mut self,
        parent_wire_id: WireId,
        child_edge_id: EdgeId,
        face_id: FaceId,
        orientation: ParityOrientation,
    ) -> CoEdgeId {
        let mut def = CoEdgeDef::default();
        def.parent_wire_id = parent_wire_id;
        def.child_edge_id = child_edge_id;
        def.face_id = face_id;
        def.orientation = orientation;
        let coedge_id = self.append_coedge(def);
        self.wire_relations[parent_wire_id.index as usize]
            .coedge_ids
            .push(coedge_id);
        append_unique_id(
            &mut self.edge_relations[child_edge_id.index as usize].coedge_ids,
            coedge_id,
        );
        coedge_id
    }

    /// `AttachEdgeToVertex` (`cxx:1948-1956`).
    pub fn attach_edge_to_vertex(&mut self, edge_id: EdgeId, vertex_id: VertexId) {
        if !edge_id.is_valid_in(self.nb(NodeKind::Edge))
            || !vertex_id.is_valid_in(self.nb(NodeKind::Vertex))
        {
            return;
        }
        append_unique_id(
            &mut self.vertex_relations[vertex_id.index as usize].edge_ids,
            edge_id,
        );
    }

    /// `AttachWireToFace` (`cxx:1960-1973`).
    pub fn attach_wire_to_face(
        &mut self,
        parent_face_id: FaceId,
        child_wire_id: WireId,
        orientation: ParityOrientation,
    ) -> WireRefId {
        let ref_id = self.append_wire_ref();
        {
            let entry = &mut self.wire_refs[ref_id.index as usize];
            entry.parent_face_id = parent_face_id;
            entry.child_wire_id = child_wire_id;
            entry.orientation = orientation;
        }
        self.face_relations[parent_face_id.index as usize]
            .wire_ref_ids
            .push(ref_id);
        append_unique_id(
            &mut self.wire_relations[child_wire_id.index as usize].parent_wire_ref_ids,
            ref_id,
        );
        ref_id
    }

    /// `AttachFaceToShell` (`cxx:1977-1990`).
    pub fn attach_face_to_shell(
        &mut self,
        parent_shell_id: ShellId,
        child_face_id: FaceId,
        orientation: ParityOrientation,
    ) -> FaceRefId {
        let ref_id = self.append_face_ref();
        {
            let entry = &mut self.face_refs[ref_id.index as usize];
            entry.parent_shell_id = parent_shell_id;
            entry.child_face_id = child_face_id;
            entry.orientation = orientation;
        }
        self.shell_relations[parent_shell_id.index as usize]
            .face_ref_ids
            .push(ref_id);
        append_unique_id(
            &mut self.face_relations[child_face_id.index as usize].parent_face_ref_ids,
            ref_id,
        );
        ref_id
    }

    /// `AttachShellToSolid` (`cxx:1994-2007`).
    pub fn attach_shell_to_solid(
        &mut self,
        parent_solid_id: SolidId,
        child_shell_id: ShellId,
        orientation: ParityOrientation,
    ) -> ShellRefId {
        let ref_id = self.append_shell_ref();
        {
            let entry = &mut self.shell_refs[ref_id.index as usize];
            entry.parent_solid_id = parent_solid_id;
            entry.child_shell_id = child_shell_id;
            entry.orientation = orientation;
        }
        self.solid_relations[parent_solid_id.index as usize]
            .shell_ref_ids
            .push(ref_id);
        append_unique_id(
            &mut self.shell_relations[child_shell_id.index as usize].parent_shell_ref_ids,
            ref_id,
        );
        ref_id
    }

    /// `AttachSolidToCompSolid` (`cxx:2011-2024`).
    pub fn attach_solid_to_compsolid(
        &mut self,
        parent_compsolid_id: CompSolidId,
        child_solid_id: SolidId,
        orientation: ParityOrientation,
    ) -> SolidRefId {
        let ref_id = self.append_solid_ref();
        {
            let entry = &mut self.solid_refs[ref_id.index as usize];
            entry.parent_compsolid_id = parent_compsolid_id;
            entry.child_solid_id = child_solid_id;
            entry.orientation = orientation;
        }
        self.compsolid_relations[parent_compsolid_id.index as usize]
            .solid_ref_ids
            .push(ref_id);
        append_unique_id(
            &mut self.solid_relations[child_solid_id.index as usize].parent_solid_ref_ids,
            ref_id,
        );
        ref_id
    }

    /// `AttachChildToCompound` (`cxx:2028-2040`).
    pub fn attach_child_to_compound(
        &mut self,
        parent_compound_id: CompoundId,
        child_node_id: NodeId,
        location: TopLocLocation,
        orientation: ParityOrientation,
    ) -> ChildRefId {
        let ref_id = self.append_child_ref();
        {
            let entry = &mut self.child_refs[ref_id.index as usize];
            entry.parent_compound_id = parent_compound_id;
            entry.child_node_id = child_node_id;
            entry.local_location = location;
            entry.orientation = orientation;
        }
        self.compound_relations[parent_compound_id.index as usize]
            .child_ref_ids
            .push(ref_id);
        if child_node_id.is_valid() {
            self.bind_compound_child_ref(child_node_id, ref_id);
        }
        ref_id
    }

    pub fn append_occurrence_ref(&mut self) -> OccurrenceRefId {
        let id = OccurrenceRefId::new(self.occurrence_refs.len() as u32);
        self.occurrence_refs.push(OccurrenceRef::default());
        id
    }

    pub fn occurrence_ref(&self, id: OccurrenceRefId) -> &OccurrenceRef {
        &self.occurrence_refs[id.index as usize]
    }

    pub fn product_relations(&self, id: ProductId) -> &ProductRelations {
        &self.product_relations[id.index as usize]
    }

    pub fn occurrence(&self, id: OccurrenceId) -> &OccurrenceDef {
        &self.occurrences[id.index as usize]
    }

    pub fn occurrence_mut(&mut self, id: OccurrenceId) -> &mut OccurrenceDef {
        &mut self.occurrences[id.index as usize]
    }

    /// `AttachOccurrenceToProduct` (`Storage.cxx:2051-2074`).
    pub fn attach_occurrence_to_product(
        &mut self,
        parent_product_id: ProductId,
        child_occurrence_id: OccurrenceId,
        location: TopLocLocation,
    ) -> OccurrenceRefId {
        let ref_id = self.append_occurrence_ref();
        {
            let entry = &mut self.occurrence_refs[ref_id.index as usize];
            entry.parent_product_id = parent_product_id;
            entry.child_occurrence_id = child_occurrence_id;
            entry.local_location = location;
        }
        self.product_relations[parent_product_id.index as usize]
            .occurrence_ref_ids
            .push(ref_id);
        if child_occurrence_id.is_valid_in(self.nb(NodeKind::Occurrence)) {
            append_unique_id(
                &mut self.occurrence_relations[child_occurrence_id.index as usize]
                    .parent_occurrence_ref_ids,
                ref_id,
            );
            let child_node = self.occurrence(child_occurrence_id).child_node_id;
            if child_node.is_valid() {
                self.bind_occurrence_child_ref(child_node, ref_id);
            }
        }
        ref_id
    }

    /// `AppendDocumentRoot` (`EditorView.cxx:1752-1776`).
    pub fn append_document_root(&mut self, product_id: ProductId) {
        if !product_id.is_valid_in(self.nb(NodeKind::Product)) {
            return;
        }
        if self.root_product_ids.iter().any(|p| *p == product_id) {
            return;
        }
        self.root_product_ids.push(product_id);
    }

    /// `TopoView::Products().ShapeRoot` (`TopoView.cxx:605-644`).
    pub fn product_shape_root(&self, product_id: ProductId) -> NodeId {
        if !product_id.is_valid_in(self.nb(NodeKind::Product)) {
            return NodeId::default();
        }
        for &ref_id in &self.product_relations(product_id).occurrence_ref_ids {
            let occ_id = self.occurrence_ref(ref_id).child_occurrence_id;
            if !occ_id.is_valid_in(self.nb(NodeKind::Occurrence)) {
                continue;
            }
            let child = self.occurrence(occ_id).child_node_id;
            if !child.is_valid() {
                continue;
            }
            // Skip assembly kinds (Product / Occurrence).
            if matches!(child.kind, NodeKind::Product | NodeKind::Occurrence) {
                continue;
            }
            if child.is_valid_in(self.nb(child.kind)) {
                return child;
            }
        }
        NodeId::default()
    }

    /// `ProductOps::Add(shapeRoot, placement)` without UID/lock (`EditorView.cxx:1705-1734`).
    pub fn add_product_for_shape_root(
        &mut self,
        shape_root: NodeId,
        placement: TopLocLocation,
    ) -> ProductId {
        if !shape_root.is_valid() || !shape_root.is_valid_in(self.nb(shape_root.kind)) {
            return ProductId::invalid();
        }
        if matches!(
            shape_root.kind,
            NodeKind::Product | NodeKind::Occurrence | NodeKind::CoEdge
        ) {
            return ProductId::invalid();
        }
        let product_id = self.append_product(ProductDef::default());
        let mut occ_def = OccurrenceDef::default();
        occ_def.child_node_id = shape_root;
        let occ_id = self.append_occurrence(occ_def);
        let _ = self.attach_occurrence_to_product(product_id, occ_id, placement);
        product_id
    }

}
