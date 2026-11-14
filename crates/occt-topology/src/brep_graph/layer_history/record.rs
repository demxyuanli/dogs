//! Record* APIs for `BRepGraph_LayerHistory`.
//!
//! Source: `BRepGraph_LayerHistory.cxx` Record / RecordBatch / RecordDeleted /
//! RecordReplaced* / RecordUid* / RecordItemUid* (`cxx:762-1302`).

use super::{
    helper_append_derived_origin, helper_append_item_uid_forward, helper_append_unique_item_uid,
    helper_append_unique_node, helper_append_unique_uid, helper_select_forward_mut,
    helper_select_item_uid_forward_mut, helper_select_uid_forward_mut, HistoryEvent, HistoryKind,
    LayerHistory,
};
use crate::brep_graph::node_id::NodeId;
use crate::brep_graph::uid::{ItemUid, Uid};

impl LayerHistory {
    /// `Record` (`cxx:762-867`).
    ///
    /// Empty replacements collapse to `Deleted` regardless of `kind`.
    /// AttachedGraph is null in this standalone port, so ItemUID dual-write
    /// from NodeId is skipped (`itemUidOf(nullptr)` at cxx:158-161 / 780-787).
    pub fn record(
        &mut self,
        op_label: &str,
        original: NodeId,
        replacements: &[NodeId],
        kind: HistoryKind,
    ) {
        if !self.enabled {
            return;
        }

        let record_kind = if replacements.is_empty() {
            HistoryKind::Deleted
        } else {
            kind
        };

        let mut event = HistoryEvent {
            operation_name: op_label.to_string(),
            sequence_number: self.records.len(),
            record_kind,
            ..Default::default()
        };
        event.mapping.insert(original, replacements.to_vec());
        self.records.push(event);

        if replacements.is_empty() {
            self.deleted.insert(original);
            // touch() no-op
            return;
        }

        debug_assert!(
            kind != HistoryKind::Deleted,
            "Record: use record_deleted() for deletions"
        );

        {
            let fwd = helper_select_forward_mut(
                kind,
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
            helper_append_derived_origin(&mut self.derived_to_originals, derived, original);
        }

        if kind == HistoryKind::Replaced {
            self.deleted.insert(original);
        }
        // touch() no-op
    }

    /// `RecordBatch` (`cxx:871-991`).
    pub fn record_batch(
        &mut self,
        op_label: &str,
        originals: &[NodeId],
        replacements: &[NodeId],
        extra_info: &str,
        kind: HistoryKind,
    ) {
        debug_assert_eq!(
            originals.len(),
            replacements.len(),
            "RecordBatch: mismatched array lengths"
        );
        debug_assert!(
            kind != HistoryKind::Deleted,
            "RecordBatch: use record_deleted() for deletions"
        );
        if !self.enabled || originals.is_empty() {
            return;
        }

        let nb_pairs = originals.len();
        let mut event = HistoryEvent {
            operation_name: op_label.to_string(),
            sequence_number: self.records.len(),
            record_kind: kind,
            extra_info: extra_info.to_string(),
            ..Default::default()
        };

        for a_pair_idx in 0..nb_pairs {
            let an_original = originals[a_pair_idx];
            let a_replacement = replacements[a_pair_idx];
            debug_assert!(
                !event.mapping.contains_key(&an_original),
                "RecordBatch: duplicate original node"
            );
            event.mapping.insert(an_original, vec![a_replacement]);
        }
        self.records.push(event);

        {
            let fwd = helper_select_forward_mut(
                kind,
                &mut self.original_to_modified,
                &mut self.original_to_generated,
            );
            for a_pair_idx in 0..nb_pairs {
                let an_original = originals[a_pair_idx];
                let a_replacement = replacements[a_pair_idx];
                if a_replacement == an_original {
                    continue;
                }
                helper_append_unique_node(fwd.entry(an_original).or_default(), a_replacement);
            }
        }
        for a_pair_idx in 0..nb_pairs {
            let an_original = originals[a_pair_idx];
            let a_replacement = replacements[a_pair_idx];
            if a_replacement == an_original {
                continue;
            }
            helper_append_derived_origin(
                &mut self.derived_to_originals,
                a_replacement,
                an_original,
            );
            if kind == HistoryKind::Replaced {
                self.deleted.insert(an_original);
            }
        }
        // touch() no-op
    }

    /// `RecordDeleted` (`cxx:995-1035`).
    pub fn record_deleted(&mut self, op_label: &str, deleted: &[NodeId]) {
        if !self.enabled || deleted.is_empty() {
            return;
        }

        let mut event = HistoryEvent {
            operation_name: op_label.to_string(),
            sequence_number: self.records.len(),
            record_kind: HistoryKind::Deleted,
            ..Default::default()
        };

        for &a_node in deleted {
            event.mapping.entry(a_node).or_default();
            self.deleted.insert(a_node);
            // AttachedGraph null: skip ItemUID dual-write (cxx:1020-1031).
        }
        self.records.push(event);
        // touch() no-op
    }

    /// `RecordReplaced` (`cxx:1039-1051`).
    pub fn record_replaced(&mut self, op_label: &str, original: NodeId, replacement: NodeId) {
        if !original.is_valid() || !replacement.is_valid() {
            return;
        }
        self.record(op_label, original, &[replacement], HistoryKind::Replaced);
    }

    /// `RecordReplacedBatch` (`cxx:1055-1066`).
    pub fn record_replaced_batch(
        &mut self,
        op_label: &str,
        originals: &[NodeId],
        replacements: &[NodeId],
        extra_info: &str,
    ) {
        self.record_batch(
            op_label,
            originals,
            replacements,
            extra_info,
            HistoryKind::Replaced,
        );
    }

    /// `RecordUid` (`cxx:1070-1154`).
    pub fn record_uid(
        &mut self,
        op_label: &str,
        original: Uid,
        replacements: &[Uid],
        kind: HistoryKind,
    ) {
        if !self.enabled || !original.is_valid() {
            return;
        }

        self.uid_known_inputs.insert(original);
        self.item_uid_known_inputs
            .insert(ItemUid::node(original.kind, original.counter));

        if replacements.is_empty() {
            self.record_deleted_uid(op_label, &[original]);
            return;
        }

        debug_assert!(
            kind != HistoryKind::Deleted,
            "RecordUid: use record_deleted_uid() for deletions"
        );

        let mut valid_replacements: Vec<Uid> = Vec::new();
        let mut valid_item_replacements: Vec<ItemUid> = Vec::new();
        for &a_derived in replacements {
            if a_derived.is_valid() {
                helper_append_unique_uid(&mut valid_replacements, a_derived);
                helper_append_unique_item_uid(
                    &mut valid_item_replacements,
                    ItemUid::node(a_derived.kind, a_derived.counter),
                );
            }
        }
        if valid_replacements.is_empty() {
            return;
        }

        let mut event = HistoryEvent {
            operation_name: op_label.to_string(),
            sequence_number: self.records.len(),
            record_kind: kind,
            ..Default::default()
        };
        event
            .uid_mapping
            .insert(original, valid_replacements.clone());
        event.item_uid_mapping.insert(
            ItemUid::node(original.kind, original.counter),
            valid_item_replacements.clone(),
        );
        self.records.push(event);

        {
            let fwd = helper_select_uid_forward_mut(
                kind,
                &mut self.uid_original_to_modified,
                &mut self.uid_original_to_generated,
            );
            for &a_derived in &valid_replacements {
                helper_append_unique_uid(fwd.entry(original).or_default(), a_derived);
            }
        }

        {
            let item_fwd = helper_select_item_uid_forward_mut(
                kind,
                &mut self.item_uid_original_to_modified,
                &mut self.item_uid_original_to_generated,
            );
            let original_item = ItemUid::node(original.kind, original.counter);
            for &a_derived in &valid_item_replacements {
                helper_append_item_uid_forward(item_fwd, original_item, a_derived);
            }
        }

        if kind == HistoryKind::Replaced {
            self.uid_deleted.insert(original);
            self.item_uid_deleted
                .insert(ItemUid::node(original.kind, original.counter));
        }
        // touch() no-op
    }

    /// `RecordDeletedUid` (`cxx:1158-1202`).
    pub fn record_deleted_uid(&mut self, op_label: &str, deleted: &[Uid]) {
        if !self.enabled || deleted.is_empty() {
            return;
        }

        let mut event = HistoryEvent {
            operation_name: op_label.to_string(),
            sequence_number: self.records.len(),
            record_kind: HistoryKind::Deleted,
            ..Default::default()
        };

        for &a_uid in deleted {
            if !a_uid.is_valid() {
                continue;
            }
            self.uid_known_inputs.insert(a_uid);
            self.uid_deleted.insert(a_uid);
            let item = ItemUid::node(a_uid.kind, a_uid.counter);
            self.item_uid_known_inputs.insert(item);
            self.item_uid_deleted.insert(item);
            event.uid_mapping.entry(a_uid).or_default();
            event.item_uid_mapping.entry(item).or_default();
        }

        if !event.uid_mapping.is_empty() || !event.item_uid_mapping.is_empty() {
            self.records.push(event);
            // touch() no-op
        }
    }

    /// `RecordItemUid` (`cxx:1206-1262`).
    pub fn record_item_uid(
        &mut self,
        op_label: &str,
        original: ItemUid,
        replacements: &[ItemUid],
        kind: HistoryKind,
    ) {
        if !self.enabled || !original.is_valid() {
            return;
        }

        self.item_uid_known_inputs.insert(original);

        if replacements.is_empty() {
            self.record_deleted_item_uid(op_label, &[original]);
            return;
        }

        debug_assert!(
            kind != HistoryKind::Deleted,
            "RecordItemUid: use record_deleted_item_uid() for deletions"
        );

        let mut valid_replacements: Vec<ItemUid> = Vec::new();
        for &a_derived in replacements {
            if a_derived.is_valid() {
                helper_append_unique_item_uid(&mut valid_replacements, a_derived);
            }
        }
        if valid_replacements.is_empty() {
            return;
        }

        let mut event = HistoryEvent {
            operation_name: op_label.to_string(),
            sequence_number: self.records.len(),
            record_kind: kind,
            ..Default::default()
        };
        event
            .item_uid_mapping
            .insert(original, valid_replacements.clone());
        self.records.push(event);

        let fwd = helper_select_item_uid_forward_mut(
            kind,
            &mut self.item_uid_original_to_modified,
            &mut self.item_uid_original_to_generated,
        );
        for &a_derived in &valid_replacements {
            helper_append_item_uid_forward(fwd, original, a_derived);
        }

        if kind == HistoryKind::Replaced {
            self.item_uid_deleted.insert(original);
        }
        // touch() no-op
    }

    /// `RecordDeletedItemUid` (`cxx:1266-1302`).
    pub fn record_deleted_item_uid(&mut self, op_label: &str, deleted: &[ItemUid]) {
        if !self.enabled || deleted.is_empty() {
            return;
        }

        let mut event = HistoryEvent {
            operation_name: op_label.to_string(),
            sequence_number: self.records.len(),
            record_kind: HistoryKind::Deleted,
            ..Default::default()
        };

        for &a_uid in deleted {
            if !a_uid.is_valid() {
                continue;
            }
            self.item_uid_known_inputs.insert(a_uid);
            self.item_uid_deleted.insert(a_uid);
            event.item_uid_mapping.entry(a_uid).or_default();
        }

        if !event.item_uid_mapping.is_empty() {
            self.records.push(event);
            // touch() no-op
        }
    }
}
