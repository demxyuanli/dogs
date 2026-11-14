//! `BRepGraph_LayerHistory` — append-only modification history layer.
//!
//! Source: `BRepGraph_LayerHistory.hxx` / `.cxx`.
//! `AttachedGraph()` is treated as null (ItemUID dual-write from NodeId
//! paths is skipped, matching `itemUidOf(nullptr, ...)` at cxx:158-161).

mod absorb;
mod copy_to;
mod query;
mod record;

use std::collections::{HashMap, HashSet};

use super::copy_remap::CopyRemap;
use super::layer::{Layer, LAYER_HISTORY_GUID};
use super::layer_lock::OwnerId;
use super::node_id::NodeId;
use super::uid::{ItemUid, Uid};

pub use absorb::ShapeHistorySource;

/// Stable layer GUID string (`GetID`, cxx:222-226).
pub const LAYER_HISTORY_ID: &str = "7b6756a1-0f98-48b0-9985-c0ab41e38012";

/// Layer display name (`Name`, cxx:237-241).
pub const LAYER_HISTORY_NAME: &str = "History";

/// `BRepGraph_LayerHistory::Kind` (`hxx:55-61`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum HistoryKind {
    #[default]
    Modified = 0,
    Generated = 1,
    Deleted = 2,
    Replaced = 3,
}

/// `BRepGraph_LayerHistory::Event` (`hxx:64-85`).
#[derive(Debug, Clone, Default)]
pub struct HistoryEvent {
    pub operation_name: String,
    pub sequence_number: usize,
    pub record_kind: HistoryKind,
    pub mapping: HashMap<NodeId, Vec<NodeId>>,
    pub uid_mapping: HashMap<Uid, Vec<Uid>>,
    pub item_uid_mapping: HashMap<ItemUid, Vec<ItemUid>>,
    pub extra_info: String,
}

/// `BRepGraph_LayerHistory` (`hxx` / `cxx`).
#[derive(Debug, Clone)]
pub struct LayerHistory {
    records: Vec<HistoryEvent>,
    derived_to_originals: HashMap<NodeId, Vec<NodeId>>,
    original_to_modified: HashMap<NodeId, Vec<NodeId>>,
    original_to_generated: HashMap<NodeId, Vec<NodeId>>,
    deleted: HashSet<NodeId>,
    uid_original_to_modified: HashMap<Uid, Vec<Uid>>,
    uid_original_to_generated: HashMap<Uid, Vec<Uid>>,
    uid_known_inputs: HashSet<Uid>,
    uid_deleted: HashSet<Uid>,
    item_uid_original_to_modified: HashMap<ItemUid, Vec<ItemUid>>,
    item_uid_original_to_generated: HashMap<ItemUid, Vec<ItemUid>>,
    item_uid_known_inputs: HashSet<ItemUid>,
    item_uid_deleted: HashSet<ItemUid>,
    enabled: bool,
}

impl Default for LayerHistory {
    fn default() -> Self {
        Self::new()
    }
}

impl LayerHistory {
    /// `BRepGraph_LayerHistory()` (`cxx:203-218`).
    pub fn new() -> Self {
        Self {
            records: Vec::new(),
            derived_to_originals: HashMap::new(),
            original_to_modified: HashMap::new(),
            original_to_generated: HashMap::new(),
            deleted: HashSet::new(),
            uid_original_to_modified: HashMap::new(),
            uid_original_to_generated: HashMap::new(),
            uid_known_inputs: HashSet::new(),
            uid_deleted: HashSet::new(),
            item_uid_original_to_modified: HashMap::new(),
            item_uid_original_to_generated: HashMap::new(),
            item_uid_known_inputs: HashSet::new(),
            item_uid_deleted: HashSet::new(),
            enabled: true,
        }
    }

    /// `GetID` / `ID` (`cxx:222-233`).
    pub fn id() -> &'static str {
        LAYER_HISTORY_ID
    }

    /// `Name` (`cxx:237-241`).
    pub fn name() -> &'static str {
        LAYER_HISTORY_NAME
    }

    /// `NbRecords` (`cxx:1780-1783`).
    pub fn nb_records(&self) -> usize {
        self.records.len()
    }

    /// `Record(theRecordIdx)` (`cxx:1787-1790`).
    pub fn record_at(&self, record_idx: usize) -> &HistoryEvent {
        &self.records[record_idx]
    }

    /// `SetEnabled` (`cxx:1794-1802`).
    pub fn set_enabled(&mut self, val: bool) {
        if self.enabled == val {
            return;
        }
        self.enabled = val;
        // touch() — Layer base not ported; no-op.
    }

    /// `IsEnabled` (`cxx:1806-1809`).
    pub fn is_enabled(&self) -> bool {
        self.enabled
    }

    /// `Clear` (`cxx:1813-1829`).
    pub fn clear(&mut self) {
        self.records.clear();
        self.derived_to_originals.clear();
        self.original_to_modified.clear();
        self.original_to_generated.clear();
        self.deleted.clear();
        self.uid_original_to_modified.clear();
        self.uid_original_to_generated.clear();
        self.uid_known_inputs.clear();
        self.uid_deleted.clear();
        self.item_uid_original_to_modified.clear();
        self.item_uid_original_to_generated.clear();
        self.item_uid_known_inputs.clear();
        self.item_uid_deleted.clear();
        // touch() — Layer base not ported; no-op.
    }

    /// `InvalidateAll` (`cxx:755-758`).
    pub fn invalidate_all(&mut self) {
        self.clear();
    }

    /// `OnNodeRemoved` (`cxx:245-261`).
    pub fn on_node_removed(&mut self, node: NodeId) {
        if !self.enabled || !node.is_valid() {
            return;
        }
        self.record_deleted("Graph:RemoveNode", &[node]);
    }

    /// Rebuild all lookup caches from `records` (`cxx:265-396`).
    pub(crate) fn rebuild_caches(&mut self) {
        self.derived_to_originals.clear();
        self.original_to_modified.clear();
        self.original_to_generated.clear();
        self.deleted.clear();
        self.uid_original_to_modified.clear();
        self.uid_original_to_generated.clear();
        self.uid_known_inputs.clear();
        self.uid_deleted.clear();
        self.item_uid_original_to_modified.clear();
        self.item_uid_original_to_generated.clear();
        self.item_uid_known_inputs.clear();
        self.item_uid_deleted.clear();

        // Clone events so cache maps can be mutated without borrowing `records`.
        let records = self.records.clone();
        for record in &records {
            for (&original, replacements) in &record.mapping {
                if record.record_kind == HistoryKind::Deleted || replacements.is_empty() {
                    self.deleted.insert(original);
                    continue;
                }
                {
                    let fwd = helper_select_forward_mut(
                        record.record_kind,
                        &mut self.original_to_modified,
                        &mut self.original_to_generated,
                    );
                    for &derived in replacements {
                        if derived == original {
                            continue;
                        }
                        helper_append_unique_node(fwd.entry(original).or_default(), derived);
                    }
                }
                for &derived in replacements {
                    if derived == original {
                        continue;
                    }
                    helper_append_derived_origin(
                        &mut self.derived_to_originals,
                        derived,
                        original,
                    );
                }
                if record.record_kind == HistoryKind::Replaced {
                    self.deleted.insert(original);
                }
            }

            for (&original, replacements) in &record.uid_mapping {
                self.uid_known_inputs.insert(original);
                if record.record_kind == HistoryKind::Deleted || replacements.is_empty() {
                    self.uid_deleted.insert(original);
                    continue;
                }
                let fwd = helper_select_uid_forward_mut(
                    record.record_kind,
                    &mut self.uid_original_to_modified,
                    &mut self.uid_original_to_generated,
                );
                for &derived in replacements {
                    if derived != original {
                        helper_append_unique_uid(fwd.entry(original).or_default(), derived);
                    }
                }
                if record.record_kind == HistoryKind::Replaced {
                    self.uid_deleted.insert(original);
                }
            }

            for (&original, replacements) in &record.item_uid_mapping {
                self.item_uid_known_inputs.insert(original);
                if record.record_kind == HistoryKind::Deleted || replacements.is_empty() {
                    self.item_uid_deleted.insert(original);
                    continue;
                }
                let fwd = helper_select_item_uid_forward_mut(
                    record.record_kind,
                    &mut self.item_uid_original_to_modified,
                    &mut self.item_uid_original_to_generated,
                );
                for &derived in replacements {
                    if derived != original {
                        helper_append_item_uid_forward(fwd, original, derived);
                    }
                }
                if record.record_kind == HistoryKind::Replaced {
                    self.item_uid_deleted.insert(original);
                }
            }
        }
        // touch() — Layer base not ported; no-op.
    }
}

// --- anonymous-namespace helpers (`cxx:26-198`) ---

pub(crate) fn helper_select_forward_mut<'a>(
    kind: HistoryKind,
    modified: &'a mut HashMap<NodeId, Vec<NodeId>>,
    generated: &'a mut HashMap<NodeId, Vec<NodeId>>,
) -> &'a mut HashMap<NodeId, Vec<NodeId>> {
    if kind == HistoryKind::Generated {
        generated
    } else {
        modified
    }
}

pub(crate) fn helper_select_uid_forward_mut<'a>(
    kind: HistoryKind,
    modified: &'a mut HashMap<Uid, Vec<Uid>>,
    generated: &'a mut HashMap<Uid, Vec<Uid>>,
) -> &'a mut HashMap<Uid, Vec<Uid>> {
    if kind == HistoryKind::Generated {
        generated
    } else {
        modified
    }
}

pub(crate) fn helper_select_item_uid_forward_mut<'a>(
    kind: HistoryKind,
    modified: &'a mut HashMap<ItemUid, Vec<ItemUid>>,
    generated: &'a mut HashMap<ItemUid, Vec<ItemUid>>,
) -> &'a mut HashMap<ItemUid, Vec<ItemUid>> {
    if kind == HistoryKind::Generated {
        generated
    } else {
        modified
    }
}

pub(crate) fn helper_append_unique_uid(uids: &mut Vec<Uid>, uid: Uid) {
    if !uids.iter().any(|&seen| seen == uid) {
        uids.push(uid);
    }
}

pub(crate) fn helper_append_unique_item_uid(uids: &mut Vec<ItemUid>, uid: ItemUid) {
    if !uids.iter().any(|&seen| seen == uid) {
        uids.push(uid);
    }
}

pub(crate) fn helper_append_unique_node(nodes: &mut Vec<NodeId>, node: NodeId) {
    if !nodes.iter().any(|&seen| seen == node) {
        nodes.push(node);
    }
}

pub(crate) fn helper_append_derived_origin(
    map: &mut HashMap<NodeId, Vec<NodeId>>,
    derived: NodeId,
    original: NodeId,
) {
    if let Some(origins) = map.get_mut(&derived) {
        helper_append_unique_node(origins, original);
        return;
    }
    map.insert(derived, vec![original]);
}

pub(crate) fn helper_append_item_uid_forward(
    map: &mut HashMap<ItemUid, Vec<ItemUid>>,
    original: ItemUid,
    derived: ItemUid,
) {
    if let Some(list) = map.get_mut(&original) {
        helper_append_unique_item_uid(list, derived);
        return;
    }
    map.insert(original, vec![derived]);
}

impl Layer for LayerHistory {
    fn id(&self) -> OwnerId {
        LAYER_HISTORY_GUID
    }

    fn name(&self) -> &str {
        LAYER_HISTORY_NAME
    }

    fn clear(&mut self) {
        LayerHistory::clear(self);
    }

    fn invalidate_all(&mut self) {
        LayerHistory::invalidate_all(self);
    }

    fn on_node_removed(&mut self, node: NodeId) {
        LayerHistory::on_node_removed(self, node);
    }

    fn copy_to(&self, copy: &mut CopyRemap<'_>) {
        LayerHistory::copy_to(self, copy);
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn clone_box(&self) -> Box<dyn Layer> {
        Box::new(self.clone())
    }
}
