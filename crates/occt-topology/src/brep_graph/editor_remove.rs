//! Structural `Remove*` mutators (`BRepGraph_EditorView.cxx:4138+`).
//!
//! `RemoveChild` / `RemoveFace` / `RemoveWire` / `RemoveShell` /
//! `RemoveSolid` delegate through `RemoveRef(parent, ref, prune=true)`
//! (`detachOrderedParentRef` at `cxx:520-545`).

use super::editor::validate_relations;
use super::item_id::ItemId;
use super::node_id::NodeKind;
use super::ref_id::{ChildRefId, FaceRefId, ShellRefId, SolidRefId, WireRefId};
use super::{CompoundId, CompSolidId, FaceId, ShellId, SolidId};

fn is_active_node(
    storage: &super::storage::Storage,
    node: super::node_id::NodeId,
) -> bool {
    node.is_valid_in(storage.nb(node.kind)) && !storage.is_node_removed(node)
}

impl super::editor_add::CompoundOps<'_> {
    /// `CompoundOps::RemoveChild` (`cxx:4138-4183`).
    pub fn remove_child(&mut self, compound_id: CompoundId, child_ref: ChildRefId) -> bool {
        let storage = &self.graph.storage;
        if !compound_id.is_valid_in(storage.nb(NodeKind::Compound))
            || !child_ref.is_valid_in(storage.nb_child_refs())
            || !is_active_node(storage, compound_id.to_node_id())
        {
            return false;
        }
        if storage.is_ref_removed(child_ref.to_ref_id()) {
            return false;
        }
        let refs = &storage.compound_relations(compound_id).child_ref_ids;
        if !refs.iter().any(|r| *r == child_ref) {
            return false;
        }
        let child = storage.child_ref(child_ref).child_node_id;
        if !child.is_valid() || !is_active_node(storage, child) {
            return false;
        }
        let ok = super::editor::EditorGen::new(self.graph).remove_ref_from_parent(
            compound_id.to_node_id(),
            child_ref.to_ref_id(),
            true,
        );
        if !ok {
            return false;
        }
        self.graph.mark_node_modified(compound_id.to_node_id());
        let _ = validate_relations(&self.graph.storage);
        true
    }
}

impl super::editor_refs::ShellOps<'_> {
    /// `ShellOps::RemoveFace` (`cxx:4430-4475`).
    pub fn remove_face(&mut self, shell_id: ShellId, face_ref: FaceRefId) -> bool {
        let storage = &self.graph.storage;
        if !shell_id.is_valid_in(storage.nb(NodeKind::Shell))
            || !face_ref.is_valid_in(storage.nb_face_refs())
            || !is_active_node(storage, shell_id.to_node_id())
        {
            return false;
        }
        if storage.is_ref_removed(face_ref.to_ref_id()) {
            return false;
        }
        let refs = &storage.shell_relations(shell_id).face_ref_ids;
        if !refs.iter().any(|r| *r == face_ref) {
            return false;
        }
        let child = storage.face_ref(face_ref).child_face_id;
        if !child.is_valid() || !is_active_node(storage, child.to_node_id()) {
            return false;
        }
        let ok = super::editor::EditorGen::new(self.graph).remove_ref_from_parent(
            shell_id.to_node_id(),
            face_ref.to_ref_id(),
            true,
        );
        if !ok {
            return false;
        }
        self.graph.mark_node_modified(shell_id.to_node_id());
        let _ = validate_relations(&self.graph.storage);
        true
    }
}

impl super::editor_setters::FaceOps<'_> {
    /// `FaceOps::RemoveWire` (`cxx:4479+`).
    pub fn remove_wire(&mut self, face_id: FaceId, wire_ref: WireRefId) -> bool {
        let storage = &self.graph.storage;
        if !face_id.is_valid_in(storage.nb(NodeKind::Face))
            || !wire_ref.is_valid_in(storage.nb_wire_refs())
            || !is_active_node(storage, face_id.to_node_id())
        {
            return false;
        }
        if storage.is_ref_removed(wire_ref.to_ref_id()) {
            return false;
        }
        let refs = &storage.face_relations(face_id).wire_ref_ids;
        if !refs.iter().any(|r| *r == wire_ref) {
            return false;
        }
        let child = storage.wire_ref(wire_ref).child_wire_id;
        if !child.is_valid() || !is_active_node(storage, child.to_node_id()) {
            return false;
        }
        let ok = super::editor::EditorGen::new(self.graph).remove_ref_from_parent(
            face_id.to_node_id(),
            wire_ref.to_ref_id(),
            true,
        );
        if !ok {
            return false;
        }
        self.graph.mark_node_modified(face_id.to_node_id());
        let _ = validate_relations(&self.graph.storage);
        true
    }
}

impl super::editor_refs::SolidOps<'_> {
    /// `SolidOps::RemoveShell` (`cxx` sibling of RemoveFace).
    pub fn remove_shell(&mut self, solid_id: SolidId, shell_ref: ShellRefId) -> bool {
        let storage = &self.graph.storage;
        if !solid_id.is_valid_in(storage.nb(NodeKind::Solid))
            || !shell_ref.is_valid_in(storage.nb_shell_refs())
            || !is_active_node(storage, solid_id.to_node_id())
        {
            return false;
        }
        if storage.is_ref_removed(shell_ref.to_ref_id()) {
            return false;
        }
        let refs = &storage.solid_relations(solid_id).shell_ref_ids;
        if !refs.iter().any(|r| *r == shell_ref) {
            return false;
        }
        let child = storage.shell_ref(shell_ref).child_shell_id;
        if !child.is_valid() || !is_active_node(storage, child.to_node_id()) {
            return false;
        }
        let ok = super::editor::EditorGen::new(self.graph).remove_ref_from_parent(
            solid_id.to_node_id(),
            shell_ref.to_ref_id(),
            true,
        );
        if !ok {
            return false;
        }
        self.graph.mark_node_modified(solid_id.to_node_id());
        let _ = validate_relations(&self.graph.storage);
        true
    }
}

/// `CompSolidOps::RemoveSolid` (`cxx` sibling).
pub struct CompSolidOps<'a> {
    pub(crate) graph: &'a mut super::graph::BRepGraph,
}

impl<'a> CompSolidOps<'a> {
    pub(crate) fn new(graph: &'a mut super::graph::BRepGraph) -> Self {
        Self { graph }
    }

    pub fn remove_solid(&mut self, compsolid_id: CompSolidId, solid_ref: SolidRefId) -> bool {
        let storage = &self.graph.storage;
        if !compsolid_id.is_valid_in(storage.nb(NodeKind::CompSolid))
            || !solid_ref.is_valid_in(storage.nb_solid_refs())
            || !is_active_node(storage, compsolid_id.to_node_id())
        {
            return false;
        }
        if storage.is_ref_removed(solid_ref.to_ref_id()) {
            return false;
        }
        let refs = &storage.compsolid_relations(compsolid_id).solid_ref_ids;
        if !refs.iter().any(|r| *r == solid_ref) {
            return false;
        }
        let child = storage.solid_ref(solid_ref).child_solid_id;
        if !child.is_valid() || !is_active_node(storage, child.to_node_id()) {
            return false;
        }
        let ok = super::editor::EditorGen::new(self.graph).remove_ref_from_parent(
            compsolid_id.to_node_id(),
            solid_ref.to_ref_id(),
            true,
        );
        if !ok {
            return false;
        }
        self.graph.mark_node_modified(compsolid_id.to_node_id());
        let _ = validate_relations(&self.graph.storage);
        true
    }

    /// `CompSolidOps::ReplaceSolid` (`EditorView.cxx:4903-4916`).
    pub fn replace_solid(
        &mut self,
        solid_ref: SolidRefId,
        new_solid: SolidId,
    ) {
        let storage = self.graph.storage();
        if !solid_ref.is_valid_in(storage.nb_solid_refs()) {
            return;
        }
        let parent = storage.solid_ref(solid_ref).parent_compsolid_id;
        let item = ItemId::from_node(parent.to_node_id());
        let unlocked = {
            let gen = super::editor::EditorGen::new(self.graph);
            gen.require_unlocked(item) && gen.require_no_active_guard(item)
        };
        if !unlocked {
            return;
        }
        super::editor::EditorGen::new(self.graph)
            .solids()
            .set_ref_child_solid_id(solid_ref, new_solid);
    }
}

impl super::editor::EditorGen<'_> {
    /// `Editor().CompSolids()`.
    pub fn compsolids(&mut self) -> CompSolidOps<'_> {
        CompSolidOps::new(self.graph)
    }
}
