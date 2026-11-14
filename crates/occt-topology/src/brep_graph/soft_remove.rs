//! Soft-remove bit-plane helpers for incidence storage.
//!
//! Source: `BRepGraphInc_Storage` RemovedFlags / MarkRemoved / IsRemoved
//! (`Storage.hxx:303-311`, `RepStore::IsRemoved` `:1843-1846`,
//! `MarkRemovedRef` `:3311-3350`).

use std::collections::HashSet;

use super::node_id::{NodeId, NodeKind, INVALID_INDEX};
use super::ref_id::{RefId, RefKind};
use super::rep_id::RepKind;

/// Soft-remove bookkeeping for nodes, refs, and geometry use-records.
#[derive(Clone, Debug, Default)]
pub struct SoftRemoveState {
    nodes: HashSet<(u8, u32)>,
    refs: HashSet<(u8, u32)>,
    reps: HashSet<(u8, u32)>,
}

impl SoftRemoveState {
    #[allow(dead_code)]
    pub fn clear(&mut self) {
        self.nodes.clear();
        self.refs.clear();
        self.reps.clear();
    }

    pub fn is_node_removed(&self, node: NodeId) -> bool {
        node.is_valid() && self.nodes.contains(&(node.kind as u8, node.index))
    }

    /// `MarkRemoved(NodeId)` — returns true if transitioned active -> removed.
    pub fn mark_node_removed(&mut self, node: NodeId) -> bool {
        if !node.is_valid() {
            return false;
        }
        self.nodes.insert((node.kind as u8, node.index))
    }

    pub fn is_ref_removed(&self, ref_id: RefId) -> bool {
        ref_id.is_valid() && self.refs.contains(&(ref_id.kind as u8, ref_id.index))
    }

    /// `MarkRemovedRef` — returns true if transitioned active -> removed.
    pub fn mark_ref_removed(&mut self, ref_id: RefId) -> bool {
        if !ref_id.is_valid() {
            return false;
        }
        self.refs.insert((ref_id.kind as u8, ref_id.index))
    }

    pub fn is_rep_removed(&self, kind: RepKind, index: u32) -> bool {
        index != INVALID_INDEX && self.reps.contains(&(kind as u8, index))
    }

    /// `MarkRemoved(RepId)` — returns true if transitioned active -> removed.
    pub fn mark_rep_removed(&mut self, kind: RepKind, index: u32) -> bool {
        if index == INVALID_INDEX {
            return false;
        }
        self.reps.insert((kind as u8, index))
    }

    /// `SetRemoved(RepId, false)` — reactivate a soft-removed use-record.
    pub fn clear_rep_removed(&mut self, kind: RepKind, index: u32) -> bool {
        if index == INVALID_INDEX {
            return false;
        }
        self.reps.remove(&(kind as u8, index))
    }

    pub fn nb_removed_nodes(&self, kind: NodeKind) -> u32 {
        let k = kind as u8;
        self.nodes.iter().filter(|(nk, _)| *nk == k).count() as u32
    }

    pub fn nb_removed_refs(&self, kind: RefKind) -> u32 {
        let k = kind as u8;
        self.refs.iter().filter(|(rk, _)| *rk == k).count() as u32
    }

    /// Soft-removed use-record count for `NbActive*` geometry reps.
    pub fn nb_removed_reps(&self, kind: RepKind) -> u32 {
        let k = kind as u8;
        self.reps.iter().filter(|(rk, _)| *rk == k).count() as u32
    }
}
