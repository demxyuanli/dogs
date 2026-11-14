//! `myNodeToCompounds` / `myNodeToOccurrences` reverse indexes.
//!
//! Source: `BRepGraphInc_Storage` (`ChangeCompoundRefsOfNodeInternal` `:1004`,
//! `ChangeOccurrenceRefsOfNodeInternal` `:1012`, rebuild arms `:1301-1371`,
//! `RebindOccurrenceChild` `:2313-2348`).

use super::node_id::{NodeId, NodeKind};
use super::ref_id::{ChildRefId, OccurrenceRefId};
use super::relations::append_unique_id;
use super::storage::Storage;
use super::{CompoundId, OccurrenceId, ProductId};

fn erase_relation_id<T: PartialEq>(ids: &mut Vec<T>, id: T) -> bool {
    if let Some(pos) = ids.iter().position(|x| *x == id) {
        ids.remove(pos);
        true
    } else {
        false
    }
}

impl Storage {
    /// `ChangeCompoundRefsOfNodeInternal` (`cxx:1004-1008`).
    pub(crate) fn compound_refs_of_node_mut(
        &mut self,
        node: NodeId,
    ) -> &mut Vec<ChildRefId> {
        self.node_to_compounds.entry(node).or_default()
    }

    /// Lookup compound child-refs that point at `node`.
    pub fn compound_refs_of_node(&self, node: NodeId) -> &[ChildRefId] {
        self.node_to_compounds
            .get(&node)
            .map(|v| v.as_slice())
            .unwrap_or(&[])
    }

    /// `ChangeOccurrenceRefsOfNodeInternal` (`cxx:1012-1017`).
    pub(crate) fn occurrence_refs_of_node_mut(
        &mut self,
        node: NodeId,
    ) -> &mut Vec<OccurrenceRefId> {
        self.node_to_occurrences.entry(node).or_default()
    }

    /// Lookup occurrence-refs whose occurrence child is `node`.
    pub fn occurrence_refs_of_node(&self, node: NodeId) -> &[OccurrenceRefId] {
        self.node_to_occurrences
            .get(&node)
            .map(|v| v.as_slice())
            .unwrap_or(&[])
    }

    pub(crate) fn bind_compound_child_ref(&mut self, child: NodeId, ref_id: ChildRefId) {
        if !child.is_valid() {
            return;
        }
        append_unique_id(self.compound_refs_of_node_mut(child), ref_id);
    }

    pub(crate) fn unbind_compound_child_ref(&mut self, child: NodeId, ref_id: ChildRefId) {
        if !child.is_valid() {
            return;
        }
        if let Some(refs) = self.node_to_compounds.get_mut(&child) {
            erase_relation_id(refs, ref_id);
            if refs.is_empty() {
                self.node_to_compounds.remove(&child);
            }
        }
    }

    pub(crate) fn bind_occurrence_child_ref(
        &mut self,
        child: NodeId,
        ref_id: OccurrenceRefId,
    ) {
        if !child.is_valid() {
            return;
        }
        append_unique_id(self.occurrence_refs_of_node_mut(child), ref_id);
    }

    pub(crate) fn unbind_occurrence_child_ref(
        &mut self,
        child: NodeId,
        ref_id: OccurrenceRefId,
    ) {
        if !child.is_valid() {
            return;
        }
        if let Some(refs) = self.node_to_occurrences.get_mut(&child) {
            erase_relation_id(refs, ref_id);
            if refs.is_empty() {
                self.node_to_occurrences.remove(&child);
            }
        }
    }

    /// `RebindChildRef` (`Storage.cxx:2563-2588`).
    ///
    /// Updates `myNodeToCompounds`. `HasCompoundParent` is derived on demand
    /// from the reverse map (`derived_relations.rs`), so no separate bitset.
    pub fn rebind_child_ref(
        &mut self,
        ref_id: ChildRefId,
        old_child: NodeId,
        new_child: NodeId,
    ) {
        if old_child == new_child || !ref_id.is_valid_in(self.nb_child_refs()) {
            return;
        }
        if old_child.is_valid() {
            self.unbind_compound_child_ref(old_child, ref_id);
        }
        if new_child.is_valid() && !self.is_ref_removed(ref_id.to_ref_id()) {
            self.bind_compound_child_ref(new_child, ref_id);
        }
    }

    /// `HasCompoundParent` (`Storage.cxx:840+`) — non-empty reverse map.
    pub fn has_compound_parent(&self, node: NodeId) -> bool {
        !self.compound_refs_of_node(node).is_empty()
    }

    /// `HasOccurrenceParent` — non-empty occurrence reverse map.
    pub fn has_occurrence_parent(&self, node: NodeId) -> bool {
        !self.occurrence_refs_of_node(node).is_empty()
    }

    /// `RebindOccurrenceChild` (`cxx:2313-2348`).
    pub fn rebind_occurrence_child(
        &mut self,
        occurrence: OccurrenceId,
        old_child: NodeId,
        new_child: NodeId,
    ) {
        if old_child == new_child || !occurrence.is_valid_in(self.nb(NodeKind::Occurrence)) {
            return;
        }
        let nb = self.nb_occurrence_refs();
        for i in 0..nb {
            let ref_id = OccurrenceRefId::new(i);
            if self.is_ref_removed(ref_id.to_ref_id()) {
                continue;
            }
            if self.occurrence_ref(ref_id).child_occurrence_id != occurrence {
                continue;
            }
            if old_child.is_valid() {
                self.unbind_occurrence_child_ref(old_child, ref_id);
            }
            if new_child.is_valid() {
                self.bind_occurrence_child_ref(new_child, ref_id);
            }
        }
    }

    /// Rebuild `myNodeToCompounds` / `myNodeToOccurrences` from active refs
    /// (`rebuildDerivedRelationsInternal` compound/product arms `:1301-1371`).
    ///
    /// Called from `rebuild_derived_relations_preserving_active_counts` after
    /// parent/back-pointer tables are refreshed; also usable alone to refresh
    /// the two reverse indexes maintained incrementally by Attach*/Detach*.
    pub fn rebuild_node_parent_reverse_indexes(&mut self) {
        self.node_to_compounds.clear();
        self.node_to_occurrences.clear();

        let nb_compounds = self.nb(NodeKind::Compound);
        for i in 0..nb_compounds {
            let compound_id = CompoundId::new(i);
            if self.is_node_removed(compound_id.to_node_id()) {
                continue;
            }
            let child_refs = self.compound_relations(compound_id).child_ref_ids.clone();
            for ref_id in child_refs {
                if !ref_id.is_valid_in(self.nb_child_refs())
                    || self.is_ref_removed(ref_id.to_ref_id())
                {
                    continue;
                }
                let child = self.child_ref(ref_id).child_node_id;
                if child.is_valid() && !self.is_node_removed(child) {
                    self.bind_compound_child_ref(child, ref_id);
                }
            }
        }

        let nb_products = self.nb(NodeKind::Product);
        for i in 0..nb_products {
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
                if !occ_id.is_valid_in(self.nb(NodeKind::Occurrence))
                    || self.is_node_removed(occ_id.to_node_id())
                {
                    continue;
                }
                let child = self.occurrence(occ_id).child_node_id;
                if child.is_valid() && !self.is_node_removed(child) {
                    self.bind_occurrence_child_ref(child, ref_id);
                }
            }
        }
    }
}
