//! `BRepGraph_LayerHistory::CopyTo` (`cxx:400-751`).

use super::{helper_append_unique_item_uid, helper_append_unique_node, helper_append_unique_uid};
use super::{HistoryEvent, HistoryKind, LayerHistory};
use crate::brep_graph::copy_remap::CopyRemap;
use crate::brep_graph::item_id::ItemId;
use crate::brep_graph::node_id::NodeId;
use crate::brep_graph::uid::{ItemUid, Uid};

const COMPACT_REMAP_LABEL: &str = "Compact:Remap";

impl LayerHistory {
    /// `CopyTo` (`cxx:400-751`).
    pub fn copy_to(&self, copy: &mut CopyRemap<'_>) {
        if self.records.is_empty() {
            return;
        }
        if copy.is_compact() {
            self.copy_to_compact(copy);
        } else {
            self.copy_to_copy_mode(copy);
        }
    }

    /// Compact branch (`cxx:408-483`).
    fn copy_to_compact(&self, copy: &mut CopyRemap<'_>) {
        let enabled = self.enabled;
        let mut new_records: Vec<HistoryEvent> = Vec::with_capacity(self.records.len());

        for record in &self.records {
            if record.operation_name == COMPACT_REMAP_LABEL {
                continue;
            }

            let mut new_record = HistoryEvent {
                operation_name: record.operation_name.clone(),
                sequence_number: new_records.len(),
                record_kind: record.record_kind,
                extra_info: record.extra_info.clone(),
                ..Default::default()
            };

            for (&original, replacements) in &record.uid_mapping {
                new_record
                    .uid_mapping
                    .insert(original, replacements.clone());
            }
            for (&original, replacements) in &record.item_uid_mapping {
                new_record
                    .item_uid_mapping
                    .insert(original, replacements.clone());
            }

            for (&original, replacements) in &record.mapping {
                let new_original_item = copy.target_item(ItemId::from_node(original));
                if !new_original_item.is_node() {
                    continue;
                }
                let mut new_images: Vec<NodeId> = Vec::new();
                for &old_image in replacements {
                    let new_image_item = copy.target_item(ItemId::from_node(old_image));
                    if new_image_item.is_node() {
                        helper_append_unique_node(&mut new_images, new_image_item.node_id());
                    }
                }
                new_record
                    .mapping
                    .insert(new_original_item.node_id(), new_images);
            }

            if !new_record.mapping.is_empty()
                || !new_record.uid_mapping.is_empty()
                || !new_record.item_uid_mapping.is_empty()
            {
                new_records.push(new_record);
            }
        }

        let mut target = std::mem::take(copy.target_graph().layer_history_mut());
        target.set_enabled(true);
        target.records = new_records;
        target.rebuild_caches();
        target.set_enabled(enabled);
        *copy.target_graph().layer_history_mut() = target;
    }

    /// Copy (non-Compact) branch (`cxx:486-751`).
    fn copy_to_copy_mode(&self, copy: &mut CopyRemap<'_>) {
        let enabled = self.enabled;
        let mut target = std::mem::take(copy.target_graph().layer_history_mut());
        target.set_enabled(true);
        let mut has_raw_records_appended = false;

        for record in &self.records {
            if record.record_kind == HistoryKind::Deleted && !record.mapping.is_empty() {
                if self.append_raw_deleted_mapping(copy, &mut target, record) {
                    has_raw_records_appended = true;
                }
                continue;
            }

            if !record.item_uid_mapping.is_empty() {
                for (&original_uid, image_uids) in &record.item_uid_mapping {
                    let mut source_images: Vec<ItemId> = Vec::new();
                    for &uid in image_uids {
                        let source_image = copy.source_graph().uids().item_id_from(uid);
                        if source_image.is_valid() {
                            source_images.push(source_image);
                        }
                    }
                    replay_items(
                        copy,
                        &mut target,
                        &record.operation_name,
                        record.record_kind,
                        copy.source_graph().uids().item_id_from(original_uid),
                        original_uid,
                        &source_images,
                    );
                }
                continue;
            }

            if !record.uid_mapping.is_empty() {
                for (&original_uid, image_uids) in &record.uid_mapping {
                    if record.record_kind == HistoryKind::Deleted {
                        target.record_deleted_uid(&record.operation_name, &[original_uid]);
                        continue;
                    }

                    let mut source_images: Vec<ItemId> = Vec::new();
                    let mut target_image_uids: Vec<Uid> = Vec::new();
                    for &uid in image_uids {
                        let source_image = copy
                            .source_graph()
                            .uids()
                            .item_id_from(ItemUid::node(uid.kind, uid.counter));
                        if source_image.is_valid() {
                            source_images.push(source_image);
                            let target_image = copy.target_item(source_image);
                            if target_image.is_node() {
                                let target_uid = copy
                                    .target_graph_const()
                                    .uids()
                                    .of_node(target_image.node_id());
                                if target_uid.is_valid() {
                                    helper_append_unique_uid(&mut target_image_uids, target_uid);
                                }
                            }
                        }
                    }
                    if !target_image_uids.is_empty() {
                        target.record_uid(
                            &record.operation_name,
                            original_uid,
                            &target_image_uids,
                            record.record_kind,
                        );
                    }
                }
                continue;
            }

            for (&original, replacements) in &record.mapping {
                let mut source_images: Vec<ItemId> = Vec::new();
                for &node in replacements {
                    source_images.push(ItemId::from_node(node));
                }
                replay_items(
                    copy,
                    &mut target,
                    &record.operation_name,
                    record.record_kind,
                    ItemId::from_node(original),
                    ItemUid::invalid(),
                    &source_images,
                );
            }
        }

        if has_raw_records_appended {
            target.rebuild_caches();
        }
        target.set_enabled(enabled);
        *copy.target_graph().layer_history_mut() = target;
    }

    /// Deleted NodeId mapping raw-append path (`cxx:594-652`).
    fn append_raw_deleted_mapping(
        &self,
        copy: &CopyRemap<'_>,
        target: &mut LayerHistory,
        record: &HistoryEvent,
    ) -> bool {
        let _ = self;
        let mut new_record = HistoryEvent {
            operation_name: record.operation_name.clone(),
            sequence_number: target.records.len(),
            record_kind: record.record_kind,
            extra_info: record.extra_info.clone(),
            ..Default::default()
        };

        for (&original, replacements) in &record.mapping {
            let mut target_node = NodeId::default();
            let target_original = copy.target_item(ItemId::from_node(original));
            if target_original.is_node() {
                target_node = target_original.node_id();
            } else if copy
                .target_graph_const()
                .storage()
                .base_def(original)
                .is_some()
            {
                target_node = original;
            }
            if !target_node.is_valid() {
                continue;
            }

            let mut target_images: Vec<NodeId> = Vec::new();
            for &node in replacements {
                let target_image = copy.target_item(ItemId::from_node(node));
                if target_image.is_node() {
                    helper_append_unique_node(&mut target_images, target_image.node_id());
                }
            }
            new_record.mapping.insert(target_node, target_images);
        }

        if !record.item_uid_mapping.is_empty() {
            for (&key, value) in &record.item_uid_mapping {
                new_record.item_uid_mapping.insert(key, value.clone());
            }
        }

        if !new_record.mapping.is_empty() || !new_record.item_uid_mapping.is_empty() {
            target.records.push(new_record);
            return true;
        }
        false
    }
}

/// `replayItems` lambda (`cxx:495-590`).
fn replay_items(
    copy: &CopyRemap<'_>,
    target: &mut LayerHistory,
    operation_name: &str,
    kind: HistoryKind,
    source_original: ItemId,
    durable_original_uid: ItemUid,
    source_images: &[ItemId],
) {
    let target_original = copy.target_item(source_original);
    if !target_original.is_valid() {
        if kind == HistoryKind::Deleted {
            if source_original.is_node()
                && copy
                    .target_graph_const()
                    .storage()
                    .base_def(source_original.node_id())
                    .is_some()
            {
                target.record_deleted(operation_name, &[source_original.node_id()]);
            }
            if durable_original_uid.is_valid() {
                target.record_deleted_item_uid(operation_name, &[durable_original_uid]);
            }
        }
        return;
    }

    let mut target_image_uids: Vec<ItemUid> = Vec::new();
    let mut target_image_nodes: Vec<NodeId> = Vec::new();
    let mut are_all_items_nodes = target_original.is_node();
    for &source_image in source_images {
        let target_image = copy.target_item(source_image);
        if !target_image.is_valid() {
            continue;
        }
        let target_uid = copy.target_uid(target_image);
        if target_uid.is_valid() {
            helper_append_unique_item_uid(&mut target_image_uids, target_uid);
        }
        if are_all_items_nodes && target_image.is_node() {
            helper_append_unique_node(&mut target_image_nodes, target_image.node_id());
        } else {
            are_all_items_nodes = false;
        }
    }

    if kind == HistoryKind::Deleted {
        if target_original.is_node() {
            target.record_deleted(operation_name, &[target_original.node_id()]);
        }
        if durable_original_uid.is_valid() {
            target.record_deleted_item_uid(operation_name, &[durable_original_uid]);
        }
        return;
    }

    if target_image_uids.is_empty() {
        return;
    }

    if are_all_items_nodes {
        target.record(
            operation_name,
            target_original.node_id(),
            &target_image_nodes,
            kind,
        );
        return;
    }

    let target_original_uid = copy.target_uid(target_original);
    if target_original_uid.is_valid() {
        target.record_item_uid(operation_name, target_original_uid, &target_image_uids, kind);
    }
}
