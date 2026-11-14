//! `BRepGraph::ShapesView` lookup / cache / parent-Add helpers.
//!
//! Source: `BRepGraph_ShapesView.cxx` — `CollectHistoryInputs` `:799-810`,
//! `ClearCached` `:1136-1156`, `Shape` `:1161-1234`, `FindNode` `:1279-1300`,
//! `HasNode` `:1305-1312`, `RemoveShape` `:1317-1326`, `collectAddedNodes`
//! `:470-512`, `bindSourceShapeAliases` `:593-603`, `Add(parent)` `:965-1132`,
//! `snapshotCountForKind` `:191-216`, `detectTopologyRoot` `:220-255`.
//! Root Add / HasOriginal / Original / Reconstruct live in `graph.rs`.

use std::collections::HashMap;

use occt_core::toploc::TopLocLocation;

use crate::abs::{Orientation, ShapeType};
use crate::shape::TopoShape;
use crate::topo_tools::{explorer_shapes, shape_map_key, ShapeMapKey};

use super::definition::OccurrenceDef;
use super::graph::{AddResult, AddStatus, BRepGraph, ShapesAddOptions};
use super::layer_history::ShapeHistorySource;
use super::layer_topo_supplement::AttachmentKind;
use super::node_id::{NodeId, NodeKind};
use super::parity_orientation::ParityOrientation;
use super::populate::{self, is_core_parity_orientation};
use super::reconstruct;
use super::ref_id::RefId;
use super::storage::Storage;
use super::{CompSolidId, CompoundId, FaceId, ProductId, ShellId, SolidId};

/// `ShapeParentRoute` (`ShapesView.cxx` anonymous namespace).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ShapeParentRoute {
    Reject,
    Core,
    Supplement,
}

impl BRepGraph {
    /// `Shapes().Shape(node)` (`ShapesView.cxx:1161-1234`).
    pub fn shapes_shape(&mut self, node: NodeId) -> TopoShape {
        if !node.is_valid()
            || !node.is_valid_in(self.storage.nb(node.kind))
            || self.storage.is_node_removed(node)
        {
            return null_shape();
        }
        let Some(base) = self.storage.base_def(node) else {
            return null_shape();
        };
        let subtree_gen = base.subtree_gen;

        // `cxx:1178-1186`: unmutated node returns the construction original.
        if subtree_gen == 0 {
            if let Some(orig) = self.storage.find_original(node) {
                return orig.clone();
            }
        }

        if let Some(cached) = self.storage.find_current_shape(node, subtree_gen) {
            return cached.clone();
        }

        let reconstructed = reconstruct::reconstruct_node(self, node);
        if reconstructed.shape_type() == ShapeType::Shape {
            return reconstructed;
        }

        self.storage
            .bind_current_shape(node, reconstructed.clone(), subtree_gen);
        // `cxx:1228-1232`: Product / Occurrence skip definition binding.
        if !matches!(node.kind, NodeKind::Product | NodeKind::Occurrence) {
            self.storage
                .set_definition_shape_binding(&reconstructed, node);
        }
        reconstructed
    }

    /// `Shapes().ClearCached(node)` (`cxx:1136-1144`).
    pub fn shapes_clear_cached(&mut self, node: NodeId) {
        if !node.is_valid()
            || !node.is_valid_in(self.storage.nb(node.kind))
            || self.storage.is_node_removed(node)
        {
            return;
        }
        self.storage.unbind_current_shape(node);
    }

    /// `Shapes().ClearCached(ref)` (`cxx:1148-1156`).
    pub fn shapes_clear_cached_ref(&mut self, ref_id: RefId) {
        if !ref_id.is_valid()
            || !self.storage.ref_in_range(ref_id)
            || self.storage.is_ref_removed(ref_id)
        {
            return;
        }
        let child = self.storage.ref_child_node(ref_id);
        self.shapes_clear_cached(child);
    }

    /// `Shapes().FindNode` (`cxx:1279-1300`).
    pub fn shapes_find_node(&self, shape: &TopoShape) -> NodeId {
        if shape.shape_type() == ShapeType::Shape {
            return NodeId::default();
        }
        match self.storage.find_definition_by_shape(shape) {
            Some(node) => {
                if self.storage.base_def(node).is_some() {
                    node
                } else {
                    NodeId::default()
                }
            }
            None => NodeId::default(),
        }
    }

    /// `Shapes().HasNode` (`cxx:1305-1312`).
    pub fn shapes_has_node(&self, shape: &TopoShape) -> bool {
        if shape.shape_type() == ShapeType::Shape {
            return false;
        }
        self.shapes_find_node(shape).is_valid()
    }

    /// `Shapes().RemoveShape` (`cxx:1317-1326`).
    pub fn shapes_remove_shape(&mut self, shape: &TopoShape) -> bool {
        let node = self.shapes_find_node(shape);
        if !node.is_valid() {
            return false;
        }
        self.editor_gen().remove_node(node);
        true
    }

    /// `Shapes().CollectHistoryInputs` (`cxx:799-810`).
    pub fn shapes_collect_history_inputs(
        &mut self,
        roots: &[NodeId],
        out: &mut HashMap<ShapeMapKey, NodeId>,
    ) {
        for &root in roots {
            let root_shape = self.shapes_shape(root);
            collect_added_nodes(self, &root_shape, out);
        }
    }

    /// Collect history inputs as `(shape, node)` pairs for [`Self::shapes_add_with_history`].
    pub fn shapes_collect_history_input_pairs(
        &mut self,
        roots: &[NodeId],
    ) -> Vec<(TopoShape, NodeId)> {
        let mut pairs = Vec::new();
        let mut seen = HashMap::new();
        for &root in roots {
            let root_shape = self.shapes_shape(root);
            collect_history_input_pairs(self, &root_shape, &mut pairs, &mut seen);
        }
        pairs
    }

    /// `Shapes().AddWithHistory` (`cxx:827-847`) — Absorb after Add.
    pub fn shapes_add_with_history(
        &mut self,
        result_shape: &TopoShape,
        inputs: &[(TopoShape, NodeId)],
        history: Option<&dyn ShapeHistorySource>,
        op_label: &str,
        options: ShapesAddOptions,
    ) -> AddResult {
        let should_absorb = self.layer_history().is_enabled() && history.is_some();
        let mut build_options = options;
        build_options.track_added_nodes = options.track_added_nodes || should_absorb;

        let result = self.shapes_add_with(result_shape, build_options);
        if result.is_ok() && should_absorb {
            if let Some(source) = history {
                self.layer_history_mut().absorb(
                    inputs,
                    &result.added_nodes,
                    source,
                    op_label,
                );
            }
        }
        result
    }

    /// `Shapes().AddWithHistory` from input roots (`cxx:864-874`).
    pub fn shapes_add_with_history_roots(
        &mut self,
        result_shape: &TopoShape,
        input_roots: &[NodeId],
        history: Option<&dyn ShapeHistorySource>,
        op_label: &str,
        options: ShapesAddOptions,
    ) -> AddResult {
        let inputs = self.shapes_collect_history_input_pairs(input_roots);
        self.shapes_add_with_history(result_shape, &inputs, history, op_label, options)
    }

    /// `Shapes().Add(shape, parent)` (`cxx:957-961` / `:965-1132`).
    pub fn shapes_add_under(
        &mut self,
        shape: &TopoShape,
        parent: NodeId,
    ) -> AddResult {
        self.shapes_add_under_with(shape, parent, ShapesAddOptions::default())
    }

    /// `Shapes().Add(shape, parent, Options)` (`cxx:965-1132`).
    pub fn shapes_add_under_with(
        &mut self,
        shape: &TopoShape,
        parent: NodeId,
        options: ShapesAddOptions,
    ) -> AddResult {
        let mut result = AddResult::failed();
        if shape.shape_type() == ShapeType::Shape || !parent.is_valid() {
            return result;
        }

        let route = classify_shape_to_parent(shape.shape_type(), shape.orientation(), parent);
        match route {
            ShapeParentRoute::Reject => return result,
            ShapeParentRoute::Supplement => {
                if attach_supplement_to_parent(self, shape, parent) != 0 {
                    result.status = AddStatus::Success;
                }
                return result;
            }
            ShapeParentRoute::Core => {}
        }

        let old_count = snapshot_count_for_kind(&self.storage, shape.shape_type());
        let store_loc = should_store_root_location_in_ref(&options, Some(parent));
        let populate_shape = if store_loc {
            shape_without_own_location(shape)
        } else {
            shape.clone()
        };

        let mut inner = options;
        inner.create_auto_product = false;

        // UID snapshot before append (`appendImpl` `cxx:386-403` / `:445`).
        let uid_old = super::graph::SnapshotCounts::capture(&self.storage);

        let flat_before = self.flat_roots().len();
        let status = if inner.flatten {
            populate::populate_append_flattened(self, &populate_shape, inner.parallel)
        } else {
            populate::populate_append(self, &populate_shape, inner.parallel)
        };
        if status == AddStatus::Failed {
            return result;
        }
        super::graph::populate_uids_incremental(self, &uid_old);

        let topology_root = if inner.flatten {
            self.flat_roots()
                .get(flat_before)
                .copied()
                .or_else(|| self.flat_roots().first().copied())
                .unwrap_or_default()
        } else {
            detect_topology_root(self, shape.shape_type(), old_count)
        };
        let topology_root = if topology_root.is_valid() {
            topology_root
        } else {
            self.shapes_find_node(&populate_shape)
        };
        if !topology_root.is_valid() {
            return result;
        }
        result.topology_root = topology_root;

        if store_loc {
            bind_source_shape_aliases(self, shape, &populate_shape);
        }
        if inner.track_added_nodes {
            collect_added_nodes(self, shape, &mut result.added_nodes);
        }

        self.storage.clear_current_shapes();

        match parent.kind {
            NodeKind::Product => {
                let child_product = self
                    .storage
                    .add_product_for_shape_root(topology_root, TopLocLocation::identity());
                if !child_product.is_valid() {
                    return result;
                }
                let _ = self.storage.allocate_node_uid(child_product.to_node_id());
                let mut occ_def = OccurrenceDef::default();
                occ_def.child_node_id = child_product.to_node_id();
                let occ_id = self.storage.append_occurrence(occ_def);
                let _ = self.storage.allocate_node_uid(occ_id.to_node_id());
                let occ_ref = self.storage.attach_occurrence_to_product(
                    ProductId::from_node_id(parent),
                    occ_id,
                    shape.location().clone(),
                );
                let _ = self
                    .storage
                    .allocate_ref_uid(super::ref_id::RefKind::Occurrence, occ_ref.index);
                result.product = child_product;
                result.occurrence = occ_id;
                result.inserted_ref = occ_ref.to_ref_id();
                result.status = AddStatus::Success;
                result
            }
            NodeKind::Compound => {
                let ori = ParityOrientation::from_orientation(shape.orientation());
                let rid = self.editor_gen().compounds().append(
                    CompoundId::from_node_id(parent),
                    topology_root,
                    ori,
                );
                if !rid.is_valid() {
                    return result;
                }
                self.editor_gen()
                    .set_child_ref_local_location(rid, shape.location().clone());
                result.inserted_ref = rid.to_ref_id();
                result.status = AddStatus::Success;
                result
            }
            NodeKind::Shell => {
                if topology_root.kind != NodeKind::Face {
                    return result;
                }
                let ori = ParityOrientation::from_orientation(shape.orientation());
                let rid = self.editor_gen().shells().append_face(
                    ShellId::from_node_id(parent),
                    FaceId::from_node_id(topology_root),
                    ori,
                );
                if !rid.is_valid() {
                    return result;
                }
                result.inserted_ref = rid.to_ref_id();
                result.status = AddStatus::Success;
                result
            }
            NodeKind::Solid => {
                if topology_root.kind != NodeKind::Shell {
                    return result;
                }
                let ori = ParityOrientation::from_orientation(shape.orientation());
                let rid = self.editor_gen().solids().append_shell(
                    SolidId::from_node_id(parent),
                    ShellId::from_node_id(topology_root),
                    ori,
                );
                if !rid.is_valid() {
                    return result;
                }
                result.inserted_ref = rid.to_ref_id();
                result.status = AddStatus::Success;
                result
            }
            NodeKind::CompSolid => {
                if topology_root.kind != NodeKind::Solid {
                    return result;
                }
                let ori = ParityOrientation::from_orientation(shape.orientation());
                let item = super::item_id::ItemId::from_node(parent);
                if self.storage.is_owned(item) || self.storage.is_guarded(item) {
                    return result;
                }
                let rid = self.storage.attach_solid_to_compsolid(
                    CompSolidId::from_node_id(parent),
                    SolidId::from_node_id(topology_root),
                    ori,
                );
                let _ = self
                    .storage
                    .allocate_ref_uid(super::ref_id::RefKind::Solid, rid.index);
                self.mark_ref_modified(rid.to_ref_id());
                result.inserted_ref = rid.to_ref_id();
                result.status = AddStatus::Success;
                result
            }
            _ => result,
        }
    }
}

/// Shared helpers used by root `shapes_add_with` in `graph.rs`.
pub(crate) fn should_store_root_location_in_ref(
    options: &ShapesAddOptions,
    parent: Option<NodeId>,
) -> bool {
    // `cxx:74-83`.
    if let Some(parent) = parent {
        if parent.is_valid() {
            return matches!(parent.kind, NodeKind::Product | NodeKind::Compound);
        }
    }
    options.create_auto_product
}

pub(crate) fn shape_without_own_location(shape: &TopoShape) -> TopoShape {
    shape.located(&TopLocLocation::identity())
}

pub(crate) fn snapshot_count_for_kind(storage: &Storage, shape_type: ShapeType) -> u32 {
    // `cxx:191-216`.
    match shape_type {
        ShapeType::Compound => storage.nb(NodeKind::Compound),
        ShapeType::CompSolid => storage.nb(NodeKind::CompSolid),
        ShapeType::Solid => storage.nb(NodeKind::Solid),
        ShapeType::Shell => storage.nb(NodeKind::Shell),
        ShapeType::Face => storage.nb(NodeKind::Face),
        ShapeType::Wire => storage.nb(NodeKind::Wire),
        ShapeType::Edge => storage.nb(NodeKind::Edge),
        ShapeType::Vertex => storage.nb(NodeKind::Vertex),
        _ => 0,
    }
}

pub(crate) fn detect_topology_root(
    graph: &BRepGraph,
    shape_type: ShapeType,
    old_count: u32,
) -> NodeId {
    // `cxx:220-255`.
    let new_count = snapshot_count_for_kind(graph.storage(), shape_type);
    if new_count <= old_count {
        return NodeId::default();
    }
    match shape_type {
        ShapeType::Compound => CompoundId::new(old_count).to_node_id(),
        ShapeType::CompSolid => CompSolidId::new(old_count).to_node_id(),
        ShapeType::Solid => SolidId::new(old_count).to_node_id(),
        ShapeType::Shell => ShellId::new(old_count).to_node_id(),
        ShapeType::Face => FaceId::new(old_count).to_node_id(),
        ShapeType::Wire => super::WireId::new(old_count).to_node_id(),
        ShapeType::Edge => super::EdgeId::new(old_count).to_node_id(),
        ShapeType::Vertex => super::VertexId::new(old_count).to_node_id(),
        _ => NodeId::default(),
    }
}

pub(crate) fn bind_source_shape_aliases(
    graph: &mut BRepGraph,
    source_shape: &TopoShape,
    populated_shape: &TopoShape,
) {
    // `cxx:593-603`.
    bind_source_shape_aliases_recursive(
        graph,
        source_shape,
        populated_shape,
        source_shape.location(),
        populated_shape.location(),
    );
}

pub(crate) fn collect_added_nodes_pub(
    graph: &BRepGraph,
    shape: &TopoShape,
    out: &mut HashMap<ShapeMapKey, NodeId>,
) {
    collect_added_nodes(graph, shape, out);
}

fn classify_shape_to_parent(
    shape_type: ShapeType,
    orientation: Orientation,
    parent: NodeId,
) -> ShapeParentRoute {
    // `cxx:85-143`.
    if !parent.is_valid() {
        return ShapeParentRoute::Reject;
    }
    match parent.kind {
        NodeKind::Product => {
            if shape_type == ShapeType::Shape {
                ShapeParentRoute::Reject
            } else {
                ShapeParentRoute::Core
            }
        }
        NodeKind::Compound => {
            if shape_type == ShapeType::Shape {
                ShapeParentRoute::Reject
            } else if is_core_parity_orientation(orientation) {
                ShapeParentRoute::Core
            } else {
                ShapeParentRoute::Supplement
            }
        }
        NodeKind::Solid => {
            if shape_type == ShapeType::Shape {
                ShapeParentRoute::Reject
            } else if shape_type == ShapeType::Shell && is_core_parity_orientation(orientation) {
                ShapeParentRoute::Core
            } else {
                ShapeParentRoute::Supplement
            }
        }
        NodeKind::Shell => {
            if shape_type == ShapeType::Shape {
                ShapeParentRoute::Reject
            } else if shape_type == ShapeType::Face && is_core_parity_orientation(orientation) {
                ShapeParentRoute::Core
            } else {
                ShapeParentRoute::Supplement
            }
        }
        NodeKind::Face | NodeKind::Edge => {
            if shape_type == ShapeType::Vertex {
                ShapeParentRoute::Supplement
            } else {
                ShapeParentRoute::Reject
            }
        }
        NodeKind::CompSolid => {
            if shape_type == ShapeType::Shape {
                ShapeParentRoute::Reject
            } else if shape_type == ShapeType::Solid && is_core_parity_orientation(orientation) {
                ShapeParentRoute::Core
            } else {
                ShapeParentRoute::Supplement
            }
        }
        NodeKind::CoEdge | NodeKind::Wire | NodeKind::Vertex | NodeKind::Occurrence => {
            ShapeParentRoute::Reject
        }
    }
}

fn attach_supplement_to_parent(graph: &mut BRepGraph, shape: &TopoShape, parent: NodeId) -> u64 {
    // `cxx:145-185`.
    let kind = match parent.kind {
        NodeKind::Compound => AttachmentKind::CompoundAuxShape,
        NodeKind::CompSolid => AttachmentKind::CompSolidAuxShape,
        NodeKind::Solid => AttachmentKind::SolidAuxShape,
        NodeKind::Shell => AttachmentKind::ShellAuxShape,
        NodeKind::Face => AttachmentKind::FaceDirectVertex,
        NodeKind::Edge => AttachmentKind::EdgeInternalVertex,
        _ => return 0,
    };
    graph
        .layer_topo_supplement_mut()
        .add_attachment(parent, kind, shape)
}

fn bind_source_shape_alias(
    graph: &mut BRepGraph,
    source_shape: &TopoShape,
    source_location: &TopLocLocation,
    populated_shape: &TopoShape,
    definition_location: &TopLocLocation,
) {
    // `cxx:515-542`.
    if source_shape.shape_type() == ShapeType::Shape
        || populated_shape.shape_type() == ShapeType::Shape
    {
        return;
    }
    let lookup = populated_shape.located(definition_location);
    let node_id = graph.shapes_find_node(&lookup);
    if !node_id.is_valid() {
        return;
    }
    graph
        .storage
        .set_definition_shape_binding(source_shape, node_id);
    if !source_shape.location().is_equal(source_location) {
        let alias = source_shape.located(source_location);
        graph
            .storage
            .set_definition_shape_binding(&alias, node_id);
    }
}

fn bind_source_shape_aliases_recursive(
    graph: &mut BRepGraph,
    source_shape: &TopoShape,
    populated_shape: &TopoShape,
    source_location: &TopLocLocation,
    definition_location: &TopLocLocation,
) {
    // `cxx:544-591`.
    bind_source_shape_alias(
        graph,
        source_shape,
        source_location,
        populated_shape,
        definition_location,
    );

    let is_compound_parent = populated_shape.shape_type() == ShapeType::Compound;
    let source_children = raw_children(source_shape);
    let populated_children = raw_children(populated_shape);
    for (source_child, populated_child) in source_children.iter().zip(populated_children.iter()) {
        if source_child.shape_type() == ShapeType::Shape
            || populated_child.shape_type() == ShapeType::Shape
        {
            continue;
        }
        let child_source_location = source_location.multiplied(source_child.location());
        if is_compound_parent {
            let child_definition = shape_without_own_location(populated_child);
            bind_source_shape_aliases_recursive(
                graph,
                source_child,
                &child_definition,
                &child_source_location,
                &TopLocLocation::identity(),
            );
        } else {
            let child_def_loc = definition_location.multiplied(populated_child.location());
            bind_source_shape_aliases_recursive(
                graph,
                source_child,
                populated_child,
                &child_source_location,
                &child_def_loc,
            );
        }
    }
}

/// `collectAddedNodes` (`ShapesView.cxx:470-512`).
fn collect_added_nodes(
    graph: &BRepGraph,
    shape: &TopoShape,
    out: &mut HashMap<ShapeMapKey, NodeId>,
) {
    if shape.shape_type() == ShapeType::Shape {
        return;
    }

    let mut bind = |sub: &TopoShape| {
        let key = shape_map_key(sub);
        if out.contains_key(&key) {
            return;
        }
        let node = graph.shapes_find_node(sub);
        if node.is_valid() {
            out.insert(key, node);
        }
    };

    bind(shape);
    for kind in [
        ShapeType::Compound,
        ShapeType::CompSolid,
        ShapeType::Solid,
        ShapeType::Shell,
        ShapeType::Face,
        ShapeType::Wire,
        ShapeType::Edge,
        ShapeType::Vertex,
    ] {
        for sub in explorer_shapes(shape, kind) {
            bind(&sub);
        }
    }
}

/// Like `collectAddedNodes` but keeps `TopoShape` for Absorb history queries.
fn collect_history_input_pairs(
    graph: &BRepGraph,
    shape: &TopoShape,
    out: &mut Vec<(TopoShape, NodeId)>,
    seen: &mut HashMap<ShapeMapKey, NodeId>,
) {
    if shape.shape_type() == ShapeType::Shape {
        return;
    }

    let mut bind = |sub: &TopoShape| {
        let key = shape_map_key(sub);
        if seen.contains_key(&key) {
            return;
        }
        let node = graph.shapes_find_node(sub);
        if node.is_valid() {
            seen.insert(key, node);
            out.push((sub.clone(), node));
        }
    };

    bind(shape);
    for kind in [
        ShapeType::Compound,
        ShapeType::CompSolid,
        ShapeType::Solid,
        ShapeType::Shell,
        ShapeType::Face,
        ShapeType::Wire,
        ShapeType::Edge,
        ShapeType::Vertex,
    ] {
        for sub in explorer_shapes(shape, kind) {
            bind(&sub);
        }
    }
}

fn raw_children(shape: &TopoShape) -> Vec<TopoShape> {
    shape
        .tshape
        .read()
        .expect("poisoned TShape lock")
        .children
        .clone()
}

fn null_shape() -> TopoShape {
    TopoShape::new(ShapeType::Shape)
}
