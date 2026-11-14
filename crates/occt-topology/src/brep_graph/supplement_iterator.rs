//! `BRepGraph_SupplementIterator` — iterate LayerTopoSupplement attachments.
//!
//! Source: `BRepGraph_SupplementIterator.hxx` / `.cxx` (`skipInvalid` `:18-37`).

use super::graph::BRepGraph;
use super::layer_topo_supplement::SupplementEntry;
use super::node_id::NodeId;

/// `BRepGraph_SupplementIterator` (`hxx:27`).
pub struct SupplementIterator<'a> {
    uids: &'a [u64],
    entries: &'a super::layer_topo_supplement::LayerTopoSupplement,
    index: usize,
    entry: Option<&'a SupplementEntry>,
}

impl<'a> SupplementIterator<'a> {
    /// `BRepGraph_SupplementIterator(graph, owner)` (`hxx:33-38`).
    pub fn new(graph: &'a BRepGraph, owner: NodeId) -> Self {
        let layer = graph.layer_topo_supplement();
        let uids = layer.attached_to(owner);
        let mut it = Self {
            uids,
            entries: layer,
            index: 0,
            entry: None,
        };
        it.skip_invalid();
        it
    }

    /// `More()` (`hxx:41-44`).
    pub fn more(&self) -> bool {
        self.entry.is_some() && self.index < self.uids.len()
    }

    /// `Next()` (`hxx:47-51`).
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_invalid();
    }

    /// `Uid()` (`hxx:54`).
    pub fn uid(&self) -> u64 {
        if self.more() {
            self.uids[self.index]
        } else {
            0
        }
    }

    /// `Value()` (`hxx:57`).
    pub fn value(&self) -> &SupplementEntry {
        self.entry.expect("SupplementIterator::Value without More")
    }

    /// `skipInvalid` (`cxx:18-37`).
    fn skip_invalid(&mut self) {
        self.entry = None;
        while self.index < self.uids.len() {
            let uid = self.uids[self.index];
            if let Some(entry) = self.entries.find_by_uid(uid) {
                self.entry = Some(entry);
                return;
            }
            self.index += 1;
        }
    }
}
