//! Construction-time shape bindings (`myOriginalShapes` / `myShapeToNodeId`)
//! and reconstructed Shape() cache (`myCurrentShapes`).
//!
//! Source: `BRepGraphInc_Storage` BindOriginal / FindOriginal / HasOriginal /
//! UnBindOriginal (`Storage.cxx:2858-2893`), SetDefinitionShapeBinding /
//! RemoveDefinitionShapeBinding (`:2829-2854`), FindDefinitionByShape
//! (`:2805-2817`), UnbindCurrentShape / ClearCurrentShapes (`:2767`, `:2897`).

use crate::abs::ShapeType;
use crate::shape::TopoShape;
use crate::topo_tools::{shape_map_key, ShapeMapKey};

use super::node_id::{NodeId, NodeKind};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, RefId, RefKind, ShellRefId, SolidRefId, VertexRefId,
    WireRefId,
};
use super::storage::{CachedShape, Storage};

impl Storage {
    /// `FindOriginal` (`cxx:2858-2863`).
    pub fn find_original(&self, node: NodeId) -> Option<&TopoShape> {
        if !node.is_valid() {
            return None;
        }
        self.original_shapes.get(&node)
    }

    /// `HasOriginal` (`cxx:2867-2871`).
    pub fn has_original(&self, node: NodeId) -> bool {
        node.is_valid() && self.original_shapes.contains_key(&node)
    }

    /// `BindOriginal` (`cxx:2875-2885`).
    pub fn bind_original(&mut self, node: NodeId, shape: &TopoShape) {
        if !node.is_valid() {
            return;
        }
        self.original_shapes.insert(node, shape.clone());
    }

    /// `UnBindOriginal` (`cxx:2889-2893`).
    pub fn unbind_original(&mut self, node: NodeId) {
        if !node.is_valid() {
            return;
        }
        self.original_shapes.remove(&node);
    }

    /// `SetDefinitionShapeBinding` (`cxx:2829-2839`).
    pub fn set_definition_shape_binding(&mut self, shape: &TopoShape, node: NodeId) {
        if !node.is_valid() {
            return;
        }
        self.shape_to_node.insert(shape_map_key(shape), node);
    }

    /// `RemoveDefinitionShapeBinding` (`cxx:2843-2854`).
    pub fn remove_definition_shape_binding(
        &mut self,
        shape: &TopoShape,
        expected: NodeId,
    ) -> bool {
        let key = shape_map_key(shape);
        match self.shape_to_node.get(&key).copied() {
            Some(bound) if bound == expected => {
                self.shape_to_node.remove(&key);
                true
            }
            _ => false,
        }
    }

    /// Lookup node by construction-time definition shape key (no removed check).
    pub fn find_node_by_definition_shape(&self, shape: &TopoShape) -> Option<NodeId> {
        self.shape_to_node.get(&shape_map_key(shape)).copied()
    }

    /// `FindDefinitionByShape` (`cxx:2805-2817`) — active node only.
    pub fn find_definition_by_shape(&self, shape: &TopoShape) -> Option<NodeId> {
        let node = self.find_node_by_definition_shape(shape)?;
        if !node.is_valid_in(self.nb(node.kind)) || self.is_node_removed(node) {
            return None;
        }
        Some(node)
    }

    /// `UnbindCurrentShape` (`cxx:2897-2900`).
    pub fn unbind_current_shape(&mut self, node: NodeId) {
        if !node.is_valid() {
            return;
        }
        self.current_shapes.remove(&node);
    }

    /// `ClearCurrentShapes` (`cxx:2767-2763`).
    pub fn clear_current_shapes(&mut self) {
        self.current_shapes.clear();
    }

    /// Seek a fresh `CachedShape` for `Shape()` (`ShapesView.cxx:1192-1197`).
    pub fn find_current_shape(&self, node: NodeId, subtree_gen: u32) -> Option<&TopoShape> {
        let cached = self.current_shapes.get(&node)?;
        if cached.stored_subtree_gen == subtree_gen {
            Some(&cached.shape)
        } else {
            None
        }
    }

    /// Bind / overwrite reconstructed cache entry (`ShapesView.cxx:1217-1227`).
    pub fn bind_current_shape(&mut self, node: NodeId, shape: TopoShape, subtree_gen: u32) {
        if !node.is_valid() {
            return;
        }
        self.current_shapes.insert(
            node,
            CachedShape {
                shape,
                stored_subtree_gen: subtree_gen,
            },
        );
    }

    /// `DeferredMode` (`Storage.hxx:156`).
    pub fn deferred_mode(&self) -> bool {
        self.deferred_mode
    }

    /// `SetDeferredMode` (`Storage.hxx:159-161`).
    pub fn set_deferred_mode(&mut self, enabled: bool) {
        self.deferred_mode = enabled;
    }

    /// `Refs().Gen().ChildNode` stand-in for ClearCached(Ref).
    pub fn ref_child_node(&self, ref_id: RefId) -> NodeId {
        if !ref_id.is_valid() || !self.ref_in_range(ref_id) {
            return NodeId::default();
        }
        match ref_id.kind {
            RefKind::Vertex => {
                let v = VertexRefId::new(ref_id.index);
                self.vertex_ref(v).child_vertex_id.to_node_id()
            }
            RefKind::Wire => {
                let w = WireRefId::new(ref_id.index);
                self.wire_ref(w).child_wire_id.to_node_id()
            }
            RefKind::Face => {
                let f = FaceRefId::new(ref_id.index);
                self.face_ref(f).child_face_id.to_node_id()
            }
            RefKind::Shell => {
                let s = ShellRefId::new(ref_id.index);
                self.shell_ref(s).child_shell_id.to_node_id()
            }
            RefKind::Solid => {
                let s = SolidRefId::new(ref_id.index);
                self.solid_ref(s).child_solid_id.to_node_id()
            }
            RefKind::Child => {
                let c = ChildRefId::new(ref_id.index);
                self.child_ref(c).child_node_id
            }
            RefKind::Occurrence => {
                let o = OccurrenceRefId::new(ref_id.index);
                let occ = self.occurrence_ref(o).child_occurrence_id;
                if occ.is_valid_in(self.nb(NodeKind::Occurrence)) {
                    self.occurrence(occ).child_node_id
                } else {
                    NodeId::default()
                }
            }
        }
    }

    /// Unbind original + definition maps after soft-remove (`cxx:3229-3238`).
    pub(crate) fn unbind_original_on_remove(&mut self, node: NodeId) {
        if !node.is_valid() {
            return;
        }
        let shape = self.original_shapes.remove(&node);
        if let Some(shape) = shape {
            // Dogs TopoShape::is_null is always false; ShapeType::Shape is the
            // Reconstruct invalid sentinel used elsewhere.
            if shape.shape_type() != ShapeType::Shape {
                self.remove_definition_shape_binding(&shape, node);
            }
        }
        self.unbind_current_shape(node);
    }

    /// Iterate NodeId -> original shape (`ForEachOriginalBinding` `:1274-1283`).
    pub fn for_each_original_binding(&self, mut f: impl FnMut(NodeId, &TopoShape)) {
        for (node, shape) in &self.original_shapes {
            f(*node, shape);
        }
    }

    /// Iterate shape -> NodeId (`ForEachShapeBinding` `:1259-1268`).
    pub fn for_each_shape_binding(&self, mut f: impl FnMut(&ShapeMapKey, NodeId)) {
        for (key, node) in &self.shape_to_node {
            f(key, *node);
        }
    }
}
