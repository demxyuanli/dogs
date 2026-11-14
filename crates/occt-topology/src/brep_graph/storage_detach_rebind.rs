//! Detach / rebind / mark-modified subset of BRepGraphInc_Storage.
//!
//! Source: BRepGraphInc_Storage.cxx Detach* / Rebind* / markRefModified.

use super::node_id::{NodeId, NodeKind};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, RefId, RefKind, ShellRefId, SolidRefId, VertexRefId,
    WireRefId,
};
use super::rep_id::{
    CoEdgeCurve2DRepId, CoEdgePolygon2DRepId, CoEdgePolygonOnTriRepId, RepKind,
};
use super::relations::append_unique_id;
use super::storage::{erase_relation_id, Storage};
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};

impl Storage {
    /// `ReplaceCoEdgeUseWithPair` (`Storage.cxx:2106-2159`).
    pub fn replace_coedge_use_with_pair(
        &mut self,
        parent_wire_id: WireId,
        old_coedge_id: CoEdgeId,
        new_first: CoEdgeId,
        new_second: CoEdgeId,
    ) -> bool {
        if !parent_wire_id.is_valid_in(self.nb(NodeKind::Wire))
            || !old_coedge_id.is_valid_in(self.nb(NodeKind::CoEdge))
            || !new_first.is_valid_in(self.nb(NodeKind::CoEdge))
            || !new_second.is_valid_in(self.nb(NodeKind::CoEdge))
        {
            return false;
        }
        let pos = {
            let wire_coedges = &self.wire_relations[parent_wire_id.index as usize].coedge_ids;
            match wire_coedges.iter().position(|&id| id == old_coedge_id) {
                Some(p) => p,
                None => return false,
            }
        };
        self.coedge_mut(new_first).parent_wire_id = parent_wire_id;
        self.coedge_mut(new_second).parent_wire_id = parent_wire_id;

        let old_edge = self.coedge(old_coedge_id).child_edge_id;
        if old_edge.is_valid_in(self.nb(NodeKind::Edge)) {
            erase_relation_id(
                &mut self.edge_relations[old_edge.index as usize].coedge_ids,
                old_coedge_id,
            );
        }
        let wire_coedges = &mut self.wire_relations[parent_wire_id.index as usize].coedge_ids;
        wire_coedges[pos] = new_first;
        wire_coedges.insert(pos + 1, new_second);

        for ce in [new_first, new_second] {
            let edge_id = self.coedge(ce).child_edge_id;
            if edge_id.is_valid_in(self.nb(NodeKind::Edge)) {
                append_unique_id(
                    &mut self.edge_relations[edge_id.index as usize].coedge_ids,
                    ce,
                );
            }
        }
        true
    }

    /// `DetachCoEdgeUse` (`cxx:2079-2101`).
    pub fn detach_coedge_use(&mut self, parent_wire_id: WireId, coedge_id: CoEdgeId) -> bool {
        if !parent_wire_id.is_valid_in(self.nb(NodeKind::Wire))
            || !coedge_id.is_valid_in(self.nb(NodeKind::CoEdge))
        {
            return false;
        }
        let edge_id = self.coedge(coedge_id).child_edge_id;
        let erased = erase_relation_id(
            &mut self.wire_relations[parent_wire_id.index as usize].coedge_ids,
            coedge_id,
        );
        if !erased {
            return false;
        }
        if edge_id.is_valid_in(self.nb(NodeKind::Edge)) {
            erase_relation_id(
                &mut self.edge_relations[edge_id.index as usize].coedge_ids,
                coedge_id,
            );
        }
        true
    }

    /// `DetachWireFromFace` (`cxx:2163-2185`).
    pub fn detach_wire_from_face(&mut self, parent_face_id: FaceId, ref_id: WireRefId) -> bool {
        if !parent_face_id.is_valid_in(self.nb(NodeKind::Face))
            || !ref_id.is_valid_in(self.nb_wire_refs())
        {
            return false;
        }
        let child_wire_id = self.wire_ref(ref_id).child_wire_id;
        let erased = erase_relation_id(
            &mut self.face_relations[parent_face_id.index as usize].wire_ref_ids,
            ref_id,
        );
        if !erased {
            return false;
        }
        if child_wire_id.is_valid_in(self.nb(NodeKind::Wire)) {
            erase_relation_id(
                &mut self.wire_relations[child_wire_id.index as usize].parent_wire_ref_ids,
                ref_id,
            );
            if !self.wire_has_face_use(child_wire_id, parent_face_id) {
                self.clear_wire_face_context(child_wire_id, parent_face_id);
            }
        }
        true
    }

    /// `DetachFaceFromShell` (`cxx:2190-2204`).
    pub fn detach_face_from_shell(&mut self, parent_shell_id: ShellId, ref_id: FaceRefId) -> bool {
        if !parent_shell_id.is_valid_in(self.nb(NodeKind::Shell))
            || !ref_id.is_valid_in(self.nb_face_refs())
        {
            return false;
        }
        let child_face_id = self.face_ref(ref_id).child_face_id;
        let erased = erase_relation_id(
            &mut self.shell_relations[parent_shell_id.index as usize].face_ref_ids,
            ref_id,
        );
        if child_face_id.is_valid_in(self.nb(NodeKind::Face)) {
            erase_relation_id(
                &mut self.face_relations[child_face_id.index as usize].parent_face_ref_ids,
                ref_id,
            );
        }
        erased
    }

    /// `DetachShellFromSolid` (`cxx:2209-2223`).
    pub fn detach_shell_from_solid(
        &mut self,
        parent_solid_id: SolidId,
        ref_id: ShellRefId,
    ) -> bool {
        if !parent_solid_id.is_valid_in(self.nb(NodeKind::Solid))
            || !ref_id.is_valid_in(self.nb_shell_refs())
        {
            return false;
        }
        let child_shell_id = self.shell_ref(ref_id).child_shell_id;
        let erased = erase_relation_id(
            &mut self.solid_relations[parent_solid_id.index as usize].shell_ref_ids,
            ref_id,
        );
        if child_shell_id.is_valid_in(self.nb(NodeKind::Shell)) {
            erase_relation_id(
                &mut self.shell_relations[child_shell_id.index as usize].parent_shell_ref_ids,
                ref_id,
            );
        }
        erased
    }

    /// `DetachSolidFromCompSolid` (`cxx:2228+`).
    pub fn detach_solid_from_compsolid(
        &mut self,
        parent_compsolid_id: CompSolidId,
        ref_id: SolidRefId,
    ) -> bool {
        if !parent_compsolid_id.is_valid_in(self.nb(NodeKind::CompSolid))
            || !ref_id.is_valid_in(self.nb_solid_refs())
        {
            return false;
        }
        let child_solid_id = self.solid_ref(ref_id).child_solid_id;
        let erased = erase_relation_id(
            &mut self.compsolid_relations[parent_compsolid_id.index as usize].solid_ref_ids,
            ref_id,
        );
        if child_solid_id.is_valid_in(self.nb(NodeKind::Solid)) {
            erase_relation_id(
                &mut self.solid_relations[child_solid_id.index as usize].parent_solid_ref_ids,
                ref_id,
            );
        }
        erased
    }

    /// `DetachChildFromCompound` (`cxx:2248-2271`).
    pub fn detach_child_from_compound(
        &mut self,
        parent_compound_id: CompoundId,
        ref_id: ChildRefId,
    ) -> bool {
        if !parent_compound_id.is_valid_in(self.nb(NodeKind::Compound))
            || !ref_id.is_valid_in(self.nb_child_refs())
        {
            return false;
        }
        let child_node = self.child_ref(ref_id).child_node_id;
        let erased = erase_relation_id(
            &mut self.compound_relations[parent_compound_id.index as usize].child_ref_ids,
            ref_id,
        );
        if erased && child_node.is_valid() {
            self.unbind_compound_child_ref(child_node, ref_id);
        }
        erased
    }

    /// `DetachOccurrenceFromProduct` (`cxx:2275-2308`).
    pub fn detach_occurrence_from_product(
        &mut self,
        parent_product_id: ProductId,
        ref_id: OccurrenceRefId,
    ) -> bool {
        if !parent_product_id.is_valid_in(self.nb(NodeKind::Product))
            || !ref_id.is_valid_in(self.nb_occurrence_refs())
        {
            return false;
        }
        let child_occ = self.occurrence_ref(ref_id).child_occurrence_id;
        let child_node = if child_occ.is_valid_in(self.nb(NodeKind::Occurrence)) {
            self.occurrence(child_occ).child_node_id
        } else {
            NodeId::default()
        };
        let erased = erase_relation_id(
            &mut self.product_relations[parent_product_id.index as usize].occurrence_ref_ids,
            ref_id,
        );
        if child_occ.is_valid_in(self.nb(NodeKind::Occurrence)) {
            erase_relation_id(
                &mut self.occurrence_relations[child_occ.index as usize]
                    .parent_occurrence_ref_ids,
                ref_id,
            );
        }
        if erased && child_node.is_valid() {
            self.unbind_occurrence_child_ref(child_node, ref_id);
        }
        erased
    }

    /// `RebindCoEdgeEdge` (`cxx:2451-2471`).
    pub fn rebind_coedge_edge(
        &mut self,
        coedge_id: CoEdgeId,
        old_edge: EdgeId,
        new_edge: EdgeId,
    ) {
        if old_edge == new_edge || !coedge_id.is_valid_in(self.nb(NodeKind::CoEdge)) {
            return;
        }
        if old_edge.is_valid_in(self.nb(NodeKind::Edge)) {
            erase_relation_id(
                &mut self.edge_relations[old_edge.index as usize].coedge_ids,
                coedge_id,
            );
        }
        if new_edge.is_valid_in(self.nb(NodeKind::Edge)) {
            append_unique_id(
                &mut self.edge_relations[new_edge.index as usize].coedge_ids,
                coedge_id,
            );
        }
    }

    /// `BRepGraph::markRefModified` storage half (`cxx:704-834`).
    ///
    /// Returns parent nodes that were `mark_node_modified`. Immediate
    /// `DispatchRefModified` / parent `DispatchNodeModified` are applied by
    /// `BRepGraph::mark_ref_modified` (`graph.rs`).
    pub(crate) fn mark_ref_modified(&mut self, ref_id: RefId) -> Vec<NodeId> {
        let mut parent_nodes = Vec::new();
        if !ref_id.is_valid() {
            return parent_nodes;
        }

        if !self.is_ref_removed(ref_id) {
            if self.deferred_mode {
                self.deferred_ref_modified.push(ref_id);
            }
            // `DispatchRefModified` (`cxx:718-721`) — `BRepGraph::mark_ref_modified`.
        }

        match ref_id.kind {
            RefKind::Vertex => {
                let vref = VertexRefId::new(ref_id.index);
                if !vref.is_valid_in(self.nb_vertex_refs()) {
                    return parent_nodes;
                }
                let vertex_id = self.vertex_ref(vref).child_vertex_id;
                if !vertex_id.is_valid_in(self.nb(NodeKind::Vertex)) {
                    return parent_nodes;
                }
                let edge_ids = self.vertex_relations[vertex_id.index as usize]
                    .edge_ids
                    .clone();
                for edge_id in edge_ids {
                    if !edge_id.is_valid_in(self.nb(NodeKind::Edge))
                        || self.is_node_removed(edge_id.to_node_id())
                    {
                        continue;
                    }
                    let edge = self.edge(edge_id);
                    if edge.start_vertex_ref_id == vref || edge.end_vertex_ref_id == vref {
                        let node = edge_id.to_node_id();
                        self.mark_node_modified(node);
                        parent_nodes.push(node);
                    }
                }
            }
            RefKind::Wire => {
                let wref = WireRefId::new(ref_id.index);
                if wref.is_valid_in(self.nb_wire_refs()) {
                    let face = self.wire_ref(wref).parent_face_id;
                    if face.is_valid_in(self.nb(NodeKind::Face))
                        && !self.is_node_removed(face.to_node_id())
                    {
                        let node = face.to_node_id();
                        self.mark_node_modified(node);
                        parent_nodes.push(node);
                    }
                }
            }
            RefKind::Face => {
                let fref = FaceRefId::new(ref_id.index);
                if fref.is_valid_in(self.nb_face_refs()) {
                    let shell = self.face_ref(fref).parent_shell_id;
                    if shell.is_valid_in(self.nb(NodeKind::Shell))
                        && !self.is_node_removed(shell.to_node_id())
                    {
                        let node = shell.to_node_id();
                        self.mark_node_modified(node);
                        parent_nodes.push(node);
                    }
                }
            }
            RefKind::Shell => {
                let sref = ShellRefId::new(ref_id.index);
                if sref.is_valid_in(self.nb_shell_refs()) {
                    let solid = self.shell_ref(sref).parent_solid_id;
                    if solid.is_valid_in(self.nb(NodeKind::Solid))
                        && !self.is_node_removed(solid.to_node_id())
                    {
                        let node = solid.to_node_id();
                        self.mark_node_modified(node);
                        parent_nodes.push(node);
                    }
                }
            }
            RefKind::Solid => {
                let sref = SolidRefId::new(ref_id.index);
                if sref.is_valid_in(self.nb_solid_refs()) {
                    let cs = self.solid_ref(sref).parent_compsolid_id;
                    if cs.is_valid_in(self.nb(NodeKind::CompSolid))
                        && !self.is_node_removed(cs.to_node_id())
                    {
                        let node = cs.to_node_id();
                        self.mark_node_modified(node);
                        parent_nodes.push(node);
                    }
                }
            }
            RefKind::Child => {
                let cref = ChildRefId::new(ref_id.index);
                if cref.is_valid_in(self.nb_child_refs()) {
                    let compound = self.child_ref(cref).parent_compound_id;
                    if compound.is_valid_in(self.nb(NodeKind::Compound))
                        && !self.is_node_removed(compound.to_node_id())
                    {
                        let node = compound.to_node_id();
                        self.mark_node_modified(node);
                        parent_nodes.push(node);
                    }
                }
            }
            RefKind::Occurrence => {
                let oref = OccurrenceRefId::new(ref_id.index);
                if oref.is_valid_in(self.nb_occurrence_refs()) {
                    let product = self.occurrence_ref(oref).parent_product_id;
                    if product.is_valid_in(self.nb(NodeKind::Product))
                        && !self.is_node_removed(product.to_node_id())
                    {
                        let node = product.to_node_id();
                        self.mark_node_modified(node);
                        parent_nodes.push(node);
                    }
                }
            }
        }
        parent_nodes
    }

    /// `RebindVertexRef` (`Storage.cxx:2406-2447`).
    pub fn rebind_vertex_ref(
        &mut self,
        ref_id: VertexRefId,
        old_vertex: VertexId,
        new_vertex: VertexId,
    ) {
        if old_vertex == new_vertex || !ref_id.is_valid_in(self.nb_vertex_refs()) {
            return;
        }
        let (current_child, edge_id) = {
            let entry = &self.vertex_refs[ref_id.index as usize];
            (entry.child_vertex_id, entry.parent_edge_id)
        };
        if current_child != old_vertex {
            return;
        }
        if !edge_id.is_valid_in(self.nb(NodeKind::Edge)) || self.is_node_removed(edge_id.to_node_id())
        {
            return;
        }
        self.vertex_refs[ref_id.index as usize].child_vertex_id = new_vertex;

        let start_ref = self.edge(edge_id).start_vertex_ref_id;
        let end_ref = self.edge(edge_id).end_vertex_ref_id;
        let targets = |storage: &Storage, other: VertexRefId, vertex: VertexId| -> bool {
            if !other.is_valid_in(storage.nb_vertex_refs())
                || other == ref_id
                || storage.is_ref_removed(other.to_ref_id())
            {
                return false;
            }
            storage.vertex_ref(other).child_vertex_id == vertex
        };
        if old_vertex.is_valid_in(self.nb(NodeKind::Vertex))
            && !targets(self, start_ref, old_vertex)
            && !targets(self, end_ref, old_vertex)
        {
            erase_relation_id(
                &mut self.vertex_relations[old_vertex.index as usize].edge_ids,
                edge_id,
            );
        }
        if new_vertex.is_valid_in(self.nb(NodeKind::Vertex)) {
            append_unique_id(
                &mut self.vertex_relations[new_vertex.index as usize].edge_ids,
                edge_id,
            );
        }
    }

    /// `RebindWireRef` (`Storage.cxx:2475-2499`).
    pub fn rebind_wire_ref(&mut self, ref_id: WireRefId, old_wire: WireId, new_wire: WireId) {
        if old_wire == new_wire || !ref_id.is_valid_in(self.nb_wire_refs()) {
            return;
        }
        let parent_face = self.wire_ref(ref_id).parent_face_id;
        if old_wire.is_valid_in(self.nb(NodeKind::Wire)) {
            erase_relation_id(
                &mut self.wire_relations[old_wire.index as usize].parent_wire_ref_ids,
                ref_id,
            );
            if parent_face.is_valid_in(self.nb(NodeKind::Face))
                && !self.wire_has_face_use(old_wire, parent_face)
            {
                self.clear_wire_face_context(old_wire, parent_face);
            }
        }
        if new_wire.is_valid_in(self.nb(NodeKind::Wire)) && !self.is_ref_removed(ref_id.to_ref_id())
        {
            append_unique_id(
                &mut self.wire_relations[new_wire.index as usize].parent_wire_ref_ids,
                ref_id,
            );
        }
    }

    /// `RebindFaceRef` (`Storage.cxx:2503-2519`).
    pub fn rebind_face_ref(&mut self, ref_id: FaceRefId, old_face: FaceId, new_face: FaceId) {
        if old_face == new_face || !ref_id.is_valid_in(self.nb_face_refs()) {
            return;
        }
        if old_face.is_valid_in(self.nb(NodeKind::Face)) {
            erase_relation_id(
                &mut self.face_relations[old_face.index as usize].parent_face_ref_ids,
                ref_id,
            );
        }
        if new_face.is_valid_in(self.nb(NodeKind::Face)) && !self.is_ref_removed(ref_id.to_ref_id())
        {
            append_unique_id(
                &mut self.face_relations[new_face.index as usize].parent_face_ref_ids,
                ref_id,
            );
        }
    }

    /// `RebindShellRef` (`Storage.cxx:2523-2539`).
    pub fn rebind_shell_ref(
        &mut self,
        ref_id: ShellRefId,
        old_shell: ShellId,
        new_shell: ShellId,
    ) {
        if old_shell == new_shell || !ref_id.is_valid_in(self.nb_shell_refs()) {
            return;
        }
        if old_shell.is_valid_in(self.nb(NodeKind::Shell)) {
            erase_relation_id(
                &mut self.shell_relations[old_shell.index as usize].parent_shell_ref_ids,
                ref_id,
            );
        }
        if new_shell.is_valid_in(self.nb(NodeKind::Shell)) && !self.is_ref_removed(ref_id.to_ref_id())
        {
            append_unique_id(
                &mut self.shell_relations[new_shell.index as usize].parent_shell_ref_ids,
                ref_id,
            );
        }
    }

    /// `RebindSolidRef` (`Storage.cxx:2543-2559`).
    pub fn rebind_solid_ref(
        &mut self,
        ref_id: SolidRefId,
        old_solid: SolidId,
        new_solid: SolidId,
    ) {
        if old_solid == new_solid || !ref_id.is_valid_in(self.nb_solid_refs()) {
            return;
        }
        if old_solid.is_valid_in(self.nb(NodeKind::Solid)) {
            erase_relation_id(
                &mut self.solid_relations[old_solid.index as usize].parent_solid_ref_ids,
                ref_id,
            );
        }
        if new_solid.is_valid_in(self.nb(NodeKind::Solid)) && !self.is_ref_removed(ref_id.to_ref_id())
        {
            append_unique_id(
                &mut self.solid_relations[new_solid.index as usize].parent_solid_ref_ids,
                ref_id,
            );
        }
    }

    /// `RebindOccurrenceRef` parent-occurrence arm (`Storage.cxx:2592-2633`).
    pub fn rebind_occurrence_ref(
        &mut self,
        ref_id: OccurrenceRefId,
        old_occurrence: OccurrenceId,
        new_occurrence: OccurrenceId,
    ) {
        if old_occurrence == new_occurrence || !ref_id.is_valid_in(self.nb_occurrence_refs()) {
            return;
        }
        let old_child = if old_occurrence.is_valid_in(self.nb(NodeKind::Occurrence)) {
            self.occurrence(old_occurrence).child_node_id
        } else {
            NodeId::default()
        };
        if old_occurrence.is_valid_in(self.nb(NodeKind::Occurrence)) {
            erase_relation_id(
                &mut self.occurrence_relations[old_occurrence.index as usize]
                    .parent_occurrence_ref_ids,
                ref_id,
            );
            if old_child.is_valid() {
                self.unbind_occurrence_child_ref(old_child, ref_id);
            }
        }
        if new_occurrence.is_valid_in(self.nb(NodeKind::Occurrence))
            && !self.is_ref_removed(ref_id.to_ref_id())
        {
            append_unique_id(
                &mut self.occurrence_relations[new_occurrence.index as usize]
                    .parent_occurrence_ref_ids,
                ref_id,
            );
            let new_child = self.occurrence(new_occurrence).child_node_id;
            if new_child.is_valid() {
                self.bind_occurrence_child_ref(new_child, ref_id);
            }
        }
    }

    pub fn rebind_vertex_edge(
        &mut self,
        old_vertex: VertexId,
        new_vertex: VertexId,
        edge_id: EdgeId,
        excluding_ref: VertexRefId,
    ) {
        if old_vertex == new_vertex || !edge_id.is_valid_in(self.nb(NodeKind::Edge)) {
            return;
        }
        if self.is_node_removed(edge_id.to_node_id()) {
            return;
        }

        let start_ref = self.edge(edge_id).start_vertex_ref_id;
        let end_ref = self.edge(edge_id).end_vertex_ref_id;

        let mut rebind_ref = |ref_id: VertexRefId| {
            if !ref_id.is_valid_in(self.nb_vertex_refs())
                || ref_id == excluding_ref
                || self.is_ref_removed(ref_id.to_ref_id())
            {
                return;
            }
            let entry = &mut self.vertex_refs[ref_id.index as usize];
            if entry.child_vertex_id == old_vertex {
                entry.child_vertex_id = new_vertex;
            }
        };
        rebind_ref(start_ref);
        rebind_ref(end_ref);

        let targets = |storage: &Storage, ref_id: VertexRefId, vertex: VertexId| -> bool {
            if !ref_id.is_valid_in(storage.nb_vertex_refs())
                || ref_id == excluding_ref
                || storage.is_ref_removed(ref_id.to_ref_id())
            {
                return false;
            }
            storage.vertex_ref(ref_id).child_vertex_id == vertex
        };

        if old_vertex.is_valid_in(self.nb(NodeKind::Vertex))
            && !targets(self, start_ref, old_vertex)
            && !targets(self, end_ref, old_vertex)
        {
            erase_relation_id(
                &mut self.vertex_relations[old_vertex.index as usize].edge_ids,
                edge_id,
            );
        }
        if new_vertex.is_valid_in(self.nb(NodeKind::Vertex))
            && (targets(self, start_ref, new_vertex) || targets(self, end_ref, new_vertex))
        {
            append_unique_id(
                &mut self.vertex_relations[new_vertex.index as usize].edge_ids,
                edge_id,
            );
        }
    }

    fn wire_has_face_use(&self, wire_id: WireId, face_id: FaceId) -> bool {
        if !wire_id.is_valid_in(self.nb(NodeKind::Wire))
            || !face_id.is_valid_in(self.nb(NodeKind::Face))
        {
            return false;
        }
        for &wire_ref_id in &self.wire_relations(wire_id).parent_wire_ref_ids {
            if wire_ref_id.is_valid_in(self.nb_wire_refs())
                && !self.is_ref_removed(wire_ref_id.to_ref_id())
                && self.wire_ref(wire_ref_id).parent_face_id == face_id
            {
                return true;
            }
        }
        false
    }

    fn clear_wire_face_context(&mut self, wire_id: WireId, face_id: FaceId) {
        if !wire_id.is_valid_in(self.nb(NodeKind::Wire))
            || !face_id.is_valid_in(self.nb(NodeKind::Face))
        {
            return;
        }
        let coedge_ids = self.wire_relations(wire_id).coedge_ids.clone();
        for coedge_id in coedge_ids {
            if !coedge_id.is_valid_in(self.nb(NodeKind::CoEdge))
                || self.is_node_removed(coedge_id.to_node_id())
                || self.coedge(coedge_id).face_id != face_id
            {
                continue;
            }
            let coedge = self.coedge_mut(coedge_id);
            if coedge.curve2d_rep_id.is_valid() {
                let rid = coedge.curve2d_rep_id;
                coedge.curve2d_rep_id = CoEdgeCurve2DRepId::invalid();
                self.mark_rep_removed(RepKind::CoEdgeCurve2D, rid.index);
            }
            let coedge = self.coedge_mut(coedge_id);
            if coedge.polygon2d_rep_id.is_valid() {
                let rid = coedge.polygon2d_rep_id;
                coedge.polygon2d_rep_id = CoEdgePolygon2DRepId::invalid();
                self.mark_rep_removed(RepKind::CoEdgePolygon2D, rid.index);
            }
            let coedge = self.coedge_mut(coedge_id);
            if coedge.polygon_on_tri_rep_id.is_valid() {
                let rid = coedge.polygon_on_tri_rep_id;
                coedge.polygon_on_tri_rep_id = CoEdgePolygonOnTriRepId::invalid();
                self.mark_rep_removed(RepKind::CoEdgePolygonOnTri, rid.index);
            }
            self.coedge_mut(coedge_id).face_id = FaceId::invalid();
        }
    }
}
