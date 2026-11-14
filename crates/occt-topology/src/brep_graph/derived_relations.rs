//! Rebuild derived parent / back-pointer relation tables.
//!
//! Source: `BRepGraphInc_Storage::rebuildDerivedRelationsInternal`
//! (`Storage.cxx:1060-1401`). `RebuildDerivedRelationsPreservingActiveCounts`
//! passes `theRecountActiveCounts = false` (`:1028-1030`). HasCompoundParent /
//! HasOccurrenceParent bitsets are derived from reverse maps on demand and are
//! not stored separately.

use super::node_id::NodeKind;
use super::storage::Storage;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, ProductId, ShellId, SolidId, WireId,
};

fn prepare_relation_table<T: Default>(table: &mut Vec<T>, count: u32) {
    let need = count as usize;
    if table.len() < need {
        table.resize_with(need, T::default);
    } else if table.len() > need {
        table.truncate(need);
    }
}

impl Storage {
    /// `RebuildDerivedRelations` (`cxx:1021-1024`) — also recounts NbActive.
    pub fn rebuild_derived_relations(&mut self) {
        self.rebuild_derived_relations_internal(true);
    }

    /// `RebuildDerivedRelationsPreservingActiveCounts` (`cxx:1028-1030`).
    pub fn rebuild_derived_relations_preserving_active_counts(&mut self) {
        self.rebuild_derived_relations_internal(false);
    }

    /// `rebuildDerivedRelationsInternal` (`cxx:1060-1401`).
    fn rebuild_derived_relations_internal(&mut self, recount_active: bool) {
        let nb_vertex = self.nb(NodeKind::Vertex);
        let nb_edge = self.nb(NodeKind::Edge);
        let nb_wire = self.nb(NodeKind::Wire);
        let nb_face = self.nb(NodeKind::Face);
        let nb_shell = self.nb(NodeKind::Shell);
        let nb_solid = self.nb(NodeKind::Solid);
        let nb_compound = self.nb(NodeKind::Compound);
        let nb_compsolid = self.nb(NodeKind::CompSolid);
        let nb_product = self.nb(NodeKind::Product);
        let nb_occurrence = self.nb(NodeKind::Occurrence);
        prepare_relation_table(&mut self.vertex_relations, nb_vertex);
        prepare_relation_table(&mut self.edge_relations, nb_edge);
        prepare_relation_table(&mut self.wire_relations, nb_wire);
        prepare_relation_table(&mut self.face_relations, nb_face);
        prepare_relation_table(&mut self.shell_relations, nb_shell);
        prepare_relation_table(&mut self.solid_relations, nb_solid);
        prepare_relation_table(&mut self.compound_relations, nb_compound);
        prepare_relation_table(&mut self.compsolid_relations, nb_compsolid);
        prepare_relation_table(&mut self.product_relations, nb_product);
        prepare_relation_table(&mut self.occurrence_relations, nb_occurrence);

        for i in 0..nb_vertex {
            self.vertex_relations[i as usize].edge_ids.clear();
        }
        for i in 0..nb_edge {
            self.edge_relations[i as usize].coedge_ids.clear();
        }
        for i in 0..nb_wire {
            self.wire_relations[i as usize].parent_wire_ref_ids.clear();
        }
        for i in 0..nb_face {
            self.face_relations[i as usize].parent_face_ref_ids.clear();
        }
        for i in 0..nb_shell {
            self.shell_relations[i as usize].parent_shell_ref_ids.clear();
        }
        for i in 0..nb_solid {
            self.solid_relations[i as usize].parent_solid_ref_ids.clear();
        }
        for i in 0..nb_occurrence {
            self.occurrence_relations[i as usize]
                .parent_occurrence_ref_ids
                .clear();
        }
        self.node_to_compounds.clear();
        self.node_to_occurrences.clear();

        self.prune_owner_relation_lists();
        self.rebuild_vertex_edge_backrefs();
        self.rebuild_edge_coedge_backrefs();
        self.rebuild_parent_ref_backrefs();
        self.rebuild_node_parent_reverse_indexes();

        // NbActive is derived from soft-remove counts (`nb_active`); optional
        // RecountActiveCounts is a no-op for this snapshot.
        let _ = recount_active;
    }

    /// Prune forward owner lists (`cxx:1130-1191`).
    fn prune_owner_relation_lists(&mut self) {
        for i in 0..self.nb(NodeKind::Wire) {
            let wire_id = WireId::new(i);
            let wire_removed = self.is_node_removed(wire_id.to_node_id());
            let nb_coedges = self.nb(NodeKind::CoEdge);
            let ids = self.wire_relations[i as usize].coedge_ids.clone();
            let mut kept = Vec::with_capacity(ids.len());
            for coedge_id in ids {
                if !wire_removed
                    && coedge_id.is_valid_in(nb_coedges)
                    && !self.is_node_removed(coedge_id.to_node_id())
                    && self.coedge(coedge_id).parent_wire_id == wire_id
                {
                    kept.push(coedge_id);
                }
            }
            self.wire_relations[i as usize].coedge_ids = kept;
        }
        for i in 0..self.nb(NodeKind::Face) {
            let face_id = FaceId::new(i);
            let face_removed = self.is_node_removed(face_id.to_node_id());
            let nb_refs = self.nb_wire_refs();
            let ids = self.face_relations[i as usize].wire_ref_ids.clone();
            let mut kept = Vec::with_capacity(ids.len());
            for ref_id in ids {
                if !face_removed
                    && ref_id.is_valid_in(nb_refs)
                    && !self.is_ref_removed(ref_id.to_ref_id())
                    && self.wire_ref(ref_id).parent_face_id == face_id
                {
                    kept.push(ref_id);
                }
            }
            self.face_relations[i as usize].wire_ref_ids = kept;
        }
        for i in 0..self.nb(NodeKind::Shell) {
            let shell_id = ShellId::new(i);
            let shell_removed = self.is_node_removed(shell_id.to_node_id());
            let nb_refs = self.nb_face_refs();
            let ids = self.shell_relations[i as usize].face_ref_ids.clone();
            let mut kept = Vec::with_capacity(ids.len());
            for ref_id in ids {
                if !shell_removed
                    && ref_id.is_valid_in(nb_refs)
                    && !self.is_ref_removed(ref_id.to_ref_id())
                    && self.face_ref(ref_id).parent_shell_id == shell_id
                {
                    kept.push(ref_id);
                }
            }
            self.shell_relations[i as usize].face_ref_ids = kept;
        }
        for i in 0..self.nb(NodeKind::Solid) {
            let solid_id = SolidId::new(i);
            let solid_removed = self.is_node_removed(solid_id.to_node_id());
            let nb_refs = self.nb_shell_refs();
            let ids = self.solid_relations[i as usize].shell_ref_ids.clone();
            let mut kept = Vec::with_capacity(ids.len());
            for ref_id in ids {
                if !solid_removed
                    && ref_id.is_valid_in(nb_refs)
                    && !self.is_ref_removed(ref_id.to_ref_id())
                    && self.shell_ref(ref_id).parent_solid_id == solid_id
                {
                    kept.push(ref_id);
                }
            }
            self.solid_relations[i as usize].shell_ref_ids = kept;
        }
        for i in 0..self.nb(NodeKind::CompSolid) {
            let cs_id = CompSolidId::new(i);
            let cs_removed = self.is_node_removed(cs_id.to_node_id());
            let nb_refs = self.nb_solid_refs();
            let ids = self.compsolid_relations[i as usize].solid_ref_ids.clone();
            let mut kept = Vec::with_capacity(ids.len());
            for ref_id in ids {
                if !cs_removed
                    && ref_id.is_valid_in(nb_refs)
                    && !self.is_ref_removed(ref_id.to_ref_id())
                    && self.solid_ref(ref_id).parent_compsolid_id == cs_id
                {
                    kept.push(ref_id);
                }
            }
            self.compsolid_relations[i as usize].solid_ref_ids = kept;
        }
        for i in 0..self.nb(NodeKind::Compound) {
            let compound_id = CompoundId::new(i);
            let compound_removed = self.is_node_removed(compound_id.to_node_id());
            let nb_refs = self.nb_child_refs();
            let ids = self.compound_relations[i as usize].child_ref_ids.clone();
            let mut kept = Vec::with_capacity(ids.len());
            for ref_id in ids {
                if !compound_removed
                    && ref_id.is_valid_in(nb_refs)
                    && !self.is_ref_removed(ref_id.to_ref_id())
                    && self.child_ref(ref_id).parent_compound_id == compound_id
                {
                    kept.push(ref_id);
                }
            }
            self.compound_relations[i as usize].child_ref_ids = kept;
        }
        for i in 0..self.nb(NodeKind::Product) {
            let product_id = ProductId::new(i);
            let product_removed = self.is_node_removed(product_id.to_node_id());
            let nb_refs = self.nb_occurrence_refs();
            let ids = self.product_relations[i as usize]
                .occurrence_ref_ids
                .clone();
            let mut kept = Vec::with_capacity(ids.len());
            for ref_id in ids {
                if !product_removed
                    && ref_id.is_valid_in(nb_refs)
                    && !self.is_ref_removed(ref_id.to_ref_id())
                    && self.occurrence_ref(ref_id).parent_product_id == product_id
                {
                    kept.push(ref_id);
                }
            }
            self.product_relations[i as usize].occurrence_ref_ids = kept;
        }
    }

    /// Edge -> vertex backrefs (`cxx:1193-1219`).
    fn rebuild_vertex_edge_backrefs(&mut self) {
        for i in 0..self.nb(NodeKind::Edge) {
            let edge_id = EdgeId::new(i);
            if self.is_node_removed(edge_id.to_node_id()) {
                continue;
            }
            let edge = *self.edge(edge_id);
            for ref_id in [edge.start_vertex_ref_id, edge.end_vertex_ref_id] {
                if !ref_id.is_valid_in(self.nb_vertex_refs())
                    || self.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let vertex_id = self.vertex_ref(ref_id).child_vertex_id;
                if vertex_id.is_valid_in(self.nb(NodeKind::Vertex))
                    && !self.is_node_removed(vertex_id.to_node_id())
                {
                    self.vertex_relations[vertex_id.index as usize]
                        .edge_ids
                        .push(edge_id);
                }
            }
        }
    }

    /// CoEdge -> edge backrefs (`cxx:1221-1233`).
    fn rebuild_edge_coedge_backrefs(&mut self) {
        for i in 0..self.nb(NodeKind::CoEdge) {
            let coedge_id = CoEdgeId::new(i);
            if self.is_node_removed(coedge_id.to_node_id()) {
                continue;
            }
            let edge_id = self.coedge(coedge_id).child_edge_id;
            if edge_id.is_valid_in(self.nb(NodeKind::Edge))
                && !self.is_node_removed(edge_id.to_node_id())
            {
                self.edge_relations[edge_id.index as usize]
                    .coedge_ids
                    .push(coedge_id);
            }
        }
    }

    /// Parent-ref backrefs for wire/face/shell/solid/occurrence (`cxx:1235-1371`).
    fn rebuild_parent_ref_backrefs(&mut self) {
        for i in 0..self.nb(NodeKind::Face) {
            let face_id = FaceId::new(i);
            if self.is_node_removed(face_id.to_node_id()) {
                continue;
            }
            let wire_refs = self.face_relations(face_id).wire_ref_ids.clone();
            for ref_id in wire_refs {
                if !ref_id.is_valid_in(self.nb_wire_refs())
                    || self.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let wire_id = self.wire_ref(ref_id).child_wire_id;
                if wire_id.is_valid_in(self.nb(NodeKind::Wire))
                    && !self.is_node_removed(wire_id.to_node_id())
                {
                    self.wire_relations[wire_id.index as usize]
                        .parent_wire_ref_ids
                        .push(ref_id);
                }
            }
        }
        for i in 0..self.nb(NodeKind::Shell) {
            let shell_id = ShellId::new(i);
            if self.is_node_removed(shell_id.to_node_id()) {
                continue;
            }
            let face_refs = self.shell_relations(shell_id).face_ref_ids.clone();
            for ref_id in face_refs {
                if !ref_id.is_valid_in(self.nb_face_refs())
                    || self.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let face_id = self.face_ref(ref_id).child_face_id;
                if face_id.is_valid_in(self.nb(NodeKind::Face))
                    && !self.is_node_removed(face_id.to_node_id())
                {
                    self.face_relations[face_id.index as usize]
                        .parent_face_ref_ids
                        .push(ref_id);
                }
            }
        }
        for i in 0..self.nb(NodeKind::Solid) {
            let solid_id = SolidId::new(i);
            if self.is_node_removed(solid_id.to_node_id()) {
                continue;
            }
            let shell_refs = self.solid_relations(solid_id).shell_ref_ids.clone();
            for ref_id in shell_refs {
                if !ref_id.is_valid_in(self.nb_shell_refs())
                    || self.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let shell_id = self.shell_ref(ref_id).child_shell_id;
                if shell_id.is_valid_in(self.nb(NodeKind::Shell))
                    && !self.is_node_removed(shell_id.to_node_id())
                {
                    self.shell_relations[shell_id.index as usize]
                        .parent_shell_ref_ids
                        .push(ref_id);
                }
            }
        }
        for i in 0..self.nb(NodeKind::CompSolid) {
            let cs_id = CompSolidId::new(i);
            if self.is_node_removed(cs_id.to_node_id()) {
                continue;
            }
            let solid_refs = self.compsolid_relations(cs_id).solid_ref_ids.clone();
            for ref_id in solid_refs {
                if !ref_id.is_valid_in(self.nb_solid_refs())
                    || self.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let solid_id = self.solid_ref(ref_id).child_solid_id;
                if solid_id.is_valid_in(self.nb(NodeKind::Solid))
                    && !self.is_node_removed(solid_id.to_node_id())
                {
                    self.solid_relations[solid_id.index as usize]
                        .parent_solid_ref_ids
                        .push(ref_id);
                }
            }
        }
        for i in 0..self.nb(NodeKind::Product) {
            let product_id = ProductId::new(i);
            if self.is_node_removed(product_id.to_node_id()) {
                continue;
            }
            let occ_refs = self
                .product_relations(product_id)
                .occurrence_ref_ids
                .clone();
            for ref_id in occ_refs {
                if !ref_id.is_valid_in(self.nb_occurrence_refs())
                    || self.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let occ_id = self.occurrence_ref(ref_id).child_occurrence_id;
                if occ_id.is_valid_in(self.nb(NodeKind::Occurrence))
                    && !self.is_node_removed(occ_id.to_node_id())
                {
                    self.occurrence_relations[occ_id.index as usize]
                        .parent_occurrence_ref_ids
                        .push(ref_id);
                }
            }
        }
    }
}
