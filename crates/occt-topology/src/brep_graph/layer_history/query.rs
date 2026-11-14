//! Find* / IsDeleted* / Deleted* query APIs for `BRepGraph_LayerHistory`.
//!
//! Source: `BRepGraph_LayerHistory.cxx` (`cxx:1491-1776`).

use std::collections::HashSet;

use super::{helper_append_unique_uid, LayerHistory};
use crate::brep_graph::graph::BRepGraph;
use crate::brep_graph::node_id::NodeId;
use crate::brep_graph::uid::{ItemUid, Uid};

impl LayerHistory {
    /// `FindOriginal` (`cxx:1491-1514`).
    pub fn find_original(&self, the_modified: NodeId) -> NodeId {
        let mut a_current = the_modified;
        let mut a_max_iter = self.derived_to_originals.len();
        while a_max_iter > 0 {
            let Some(an_origins) = self.derived_to_originals.get(&a_current) else {
                break;
            };
            if an_origins.is_empty() {
                break;
            }
            let an_original = an_origins[0];
            if an_original == a_current {
                break;
            }
            a_current = an_original;
            a_max_iter -= 1;
        }
        a_current
    }

    /// `FindDerived` (`cxx:1518-1561`).
    pub fn find_derived(&self, the_original: NodeId) -> Vec<NodeId> {
        let mut a_result: Vec<NodeId> = Vec::new();
        let mut a_queue: Vec<NodeId> = Vec::new();
        let mut a_visited: HashSet<NodeId> = HashSet::new();

        a_queue.push(the_original);
        a_visited.insert(the_original);

        let mut a_front = 0usize;
        while a_front < a_queue.len() {
            let a_node = a_queue[a_front];
            a_front += 1;
            if a_node != the_original {
                a_result.push(a_node);
            }

            let mut enqueue = |arr: &Vec<NodeId>| {
                for &a_derived in arr {
                    if a_visited.insert(a_derived) {
                        a_queue.push(a_derived);
                    }
                }
            };
            if let Some(arr) = self.original_to_modified.get(&a_node) {
                enqueue(arr);
            }
            if let Some(arr) = self.original_to_generated.get(&a_node) {
                enqueue(arr);
            }
        }

        a_result
    }

    /// `FindModified(NodeId)` (`cxx:1565-1570`).
    pub fn find_modified(&self, the_original: NodeId) -> Option<&[NodeId]> {
        self.original_to_modified
            .get(&the_original)
            .map(|v| v.as_slice())
    }

    /// `FindGenerated(NodeId)` (`cxx:1574-1579`).
    pub fn find_generated(&self, the_original: NodeId) -> Option<&[NodeId]> {
        self.original_to_generated
            .get(&the_original)
            .map(|v| v.as_slice())
    }

    /// `FindModified(UID)` (`cxx:1583-1587`).
    pub fn find_modified_uid(&self, the_uid: Uid) -> Option<&[Uid]> {
        self.uid_original_to_modified
            .get(&the_uid)
            .map(|v| v.as_slice())
    }

    /// `FindOriginals` (`cxx:1591-1596`).
    pub fn find_originals(&self, the_derived: NodeId) -> Option<&[NodeId]> {
        self.derived_to_originals
            .get(&the_derived)
            .map(|v| v.as_slice())
    }

    /// `FindGenerated(UID)` (`cxx:1600-1605`).
    pub fn find_generated_uid(&self, the_uid: Uid) -> Option<&[Uid]> {
        self.uid_original_to_generated
            .get(&the_uid)
            .map(|v| v.as_slice())
    }

    /// `IsDeleted(UID)` (`cxx:1609-1612`).
    pub fn is_deleted_uid(&self, the_uid: Uid) -> bool {
        self.uid_deleted.contains(&the_uid)
    }

    /// `DeletedUids()` flat set (`cxx:1616-1619`).
    pub fn deleted_uids_set(&self) -> &HashSet<Uid> {
        &self.uid_deleted
    }

    /// `HasKnownInput(UID)` (`cxx:1623-1626`).
    pub fn has_known_input_uid(&self, the_uid: Uid) -> bool {
        self.uid_known_inputs.contains(&the_uid)
    }

    /// `FindModified(ItemUID)` (`cxx:1630-1635`).
    pub fn find_modified_item_uid(&self, the_uid: ItemUid) -> Option<&[ItemUid]> {
        self.item_uid_original_to_modified
            .get(&the_uid)
            .map(|v| v.as_slice())
    }

    /// `FindGenerated(ItemUID)` (`cxx:1639-1644`).
    pub fn find_generated_item_uid(&self, the_uid: ItemUid) -> Option<&[ItemUid]> {
        self.item_uid_original_to_generated
            .get(&the_uid)
            .map(|v| v.as_slice())
    }

    /// `IsDeleted(ItemUID)` (`cxx:1648-1651`).
    pub fn is_deleted_item_uid(&self, the_uid: ItemUid) -> bool {
        self.item_uid_deleted.contains(&the_uid)
    }

    /// `DeletedItemUids` (`cxx:1655-1658`).
    pub fn deleted_item_uids(&self) -> &HashSet<ItemUid> {
        &self.item_uid_deleted
    }

    /// `HasKnownInput(ItemUID)` (`cxx:1662-1665`).
    pub fn has_known_input_item_uid(&self, the_uid: ItemUid) -> bool {
        self.item_uid_known_inputs.contains(&the_uid)
    }

    /// `IsDeleted(NodeId)` (`cxx:1669-1672`).
    pub fn is_deleted(&self, the_original: NodeId) -> bool {
        self.deleted.contains(&the_original)
    }

    /// `DeletedNodes` (`cxx:1676-1679`).
    pub fn deleted_nodes(&self) -> &HashSet<NodeId> {
        &self.deleted
    }

    /// `FindModified(graph, UID)` (`cxx:1683-1709`).
    pub fn find_modified_via_graph(&self, the_graph: &BRepGraph, the_uid: Uid) -> Vec<Uid> {
        if let Some(a_uid_vec) = self.find_modified_uid(the_uid) {
            return a_uid_vec.to_vec();
        }
        let mut a_result: Vec<Uid> = Vec::new();
        let a_node = the_graph.uids().node_id_from(the_uid);
        if !a_node.is_valid() {
            return a_result;
        }
        if let Some(a_vec) = self.find_modified(a_node) {
            for &a_der in a_vec {
                let a_uid = the_graph.uids().of_node(a_der);
                if a_uid.is_valid() {
                    a_result.push(a_uid);
                }
            }
        }
        a_result
    }

    /// `FindGenerated(graph, UID)` (`cxx:1713-1739`).
    pub fn find_generated_via_graph(&self, the_graph: &BRepGraph, the_uid: Uid) -> Vec<Uid> {
        if let Some(a_uid_vec) = self.find_generated_uid(the_uid) {
            return a_uid_vec.to_vec();
        }
        let mut a_result: Vec<Uid> = Vec::new();
        let a_node = the_graph.uids().node_id_from(the_uid);
        if !a_node.is_valid() {
            return a_result;
        }
        if let Some(a_vec) = self.find_generated(a_node) {
            for &a_der in a_vec {
                let a_uid = the_graph.uids().of_node(a_der);
                if a_uid.is_valid() {
                    a_result.push(a_uid);
                }
            }
        }
        a_result
    }

    /// `IsDeleted(graph, UID)` (`cxx:1743-1755`).
    pub fn is_deleted_via_graph(&self, the_graph: &BRepGraph, the_uid: Uid) -> bool {
        if self.is_deleted_uid(the_uid) {
            return true;
        }
        let a_node = the_graph.uids().node_id_from(the_uid);
        if !a_node.is_valid() {
            return false;
        }
        self.deleted.contains(&a_node)
    }

    /// `DeletedUids(graph)` (`cxx:1759-1776`).
    pub fn deleted_uids_via_graph(&self, the_graph: &BRepGraph) -> Vec<Uid> {
        let mut a_result: Vec<Uid> = Vec::new();
        for &a_uid in &self.uid_deleted {
            helper_append_unique_uid(&mut a_result, a_uid);
        }
        for &a_node in &self.deleted {
            let a_uid = the_graph.uids().of_node(a_node);
            if a_uid.is_valid() {
                helper_append_unique_uid(&mut a_result, a_uid);
            }
        }
        a_result
    }
}
