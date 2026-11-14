//! `BRepGraph_LayerHistory::Absorb` (`cxx:1357-1487`).
//!
//! Bridges `BRepTools_History` via [`ShapeHistorySource`]. Intended provider is
//! `occt_topo::bop_hist::BopHistory` (IsRemoved / Modified / Generated).
//! `occt-topology` cannot depend on `occt-topo`; callers pass the trait object.

use std::collections::HashMap;

use crate::brep_graph::graph::BRepGraph;
use crate::brep_graph::node_id::NodeId;
use crate::shape::TopoShape;
use crate::topo_tools::{shape_map_key, ShapeMapKey};

use super::{helper_append_unique_node, helper_append_unique_uid, HistoryKind, LayerHistory};
use crate::brep_graph::uid::Uid;

/// Query surface matching `BRepTools_History` for [`LayerHistory::absorb`] /
/// [`LayerHistory::absorb_uids`].
pub trait ShapeHistorySource {
    /// `BRepTools_History::IsRemoved`.
    fn is_removed(&self, shape: &TopoShape) -> bool;
    /// `BRepTools_History::Modified`.
    fn modified(&self, shape: &TopoShape) -> &[TopoShape];
    /// `BRepTools_History::Generated`.
    fn generated(&self, shape: &TopoShape) -> &[TopoShape];
}

impl LayerHistory {
    /// `Absorb` NodeId overload (`cxx:1357-1417`).
    pub fn absorb(
        &mut self,
        inputs: &[(TopoShape, NodeId)],
        outputs: &HashMap<ShapeMapKey, NodeId>,
        source: &dyn ShapeHistorySource,
        op_label: &str,
    ) {
        if inputs.is_empty() {
            return;
        }

        let mut deleted_nodes: Vec<NodeId> = Vec::new();

        for (input_shape, input_node) in inputs {
            // Deleted has precedence (`cxx:1378-1384`).
            if source.is_removed(input_shape) {
                deleted_nodes.push(*input_node);
                continue;
            }

            let modified = resolve_images(source.modified(input_shape), outputs);
            if !modified.is_empty() {
                self.record(op_label, *input_node, &modified, HistoryKind::Modified);
            }

            let generated = resolve_images(source.generated(input_shape), outputs);
            if !generated.is_empty() {
                self.record(op_label, *input_node, &generated, HistoryKind::Generated);
            }
        }

        if !deleted_nodes.is_empty() {
            self.record_deleted(op_label, &deleted_nodes);
        }
    }

    /// `Absorb` UID overload (`cxx:1421-1487`).
    pub fn absorb_uids(
        &mut self,
        input_graph: &BRepGraph,
        output_graph: &BRepGraph,
        inputs: &[(TopoShape, NodeId)],
        outputs: &HashMap<ShapeMapKey, NodeId>,
        source: &dyn ShapeHistorySource,
        op_label: &str,
    ) {
        if inputs.is_empty() {
            return;
        }

        let mut deleted_uids: Vec<Uid> = Vec::new();

        for (input_shape, input_node) in inputs {
            let input_uid = input_graph.uids().of_node(*input_node);
            if !input_uid.is_valid() {
                continue;
            }

            self.uid_known_inputs.insert(input_uid);

            if source.is_removed(input_shape) {
                deleted_uids.push(input_uid);
                continue;
            }

            let modified =
                resolve_uid_images(output_graph, source.modified(input_shape), outputs);
            if !modified.is_empty() {
                self.record_uid(op_label, input_uid, &modified, HistoryKind::Modified);
            }

            let generated =
                resolve_uid_images(output_graph, source.generated(input_shape), outputs);
            if !generated.is_empty() {
                self.record_uid(op_label, input_uid, &generated, HistoryKind::Generated);
            }
        }

        if !deleted_uids.is_empty() {
            self.record_deleted_uid(op_label, &deleted_uids);
        }
    }
}

/// `resolveImages` (`cxx:1309-1327`).
fn resolve_images(
    images: &[TopoShape],
    outputs: &HashMap<ShapeMapKey, NodeId>,
) -> Vec<NodeId> {
    let mut result = Vec::new();
    for image in images {
        if let Some(&node) = outputs.get(&shape_map_key(image)) {
            helper_append_unique_node(&mut result, node);
        }
    }
    result
}

/// `resolveUidImages` (`cxx:1329-1352`).
fn resolve_uid_images(
    output_graph: &BRepGraph,
    images: &[TopoShape],
    outputs: &HashMap<ShapeMapKey, NodeId>,
) -> Vec<Uid> {
    let mut result = Vec::new();
    for image in images {
        if let Some(&node) = outputs.get(&shape_map_key(image)) {
            let uid = output_graph.uids().of_node(node);
            if uid.is_valid() {
                helper_append_unique_uid(&mut result, uid);
            }
        }
    }
    result
}
