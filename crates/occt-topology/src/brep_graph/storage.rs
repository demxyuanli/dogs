//! `BRepGraphInc_Storage` — central entity-table container.
//!
//! Source: `BRepGraphInc_Storage.hxx` / `.cxx`. Soft-remove / UID / Attach*
//! live here; Detach*/Rebind* in `storage_detach_rebind.rs`; Bind*Rep in
//! `storage_reps.rs`; reverse indexes in `reverse_maps.rs`; BindOriginal /
//! definition-shape maps in `storage_original.rs`.

use std::collections::{HashMap, HashSet};

use occt_core::toploc::TopLocLocation;

use crate::shape::TopoShape;
use crate::topo_tools::ShapeMapKey;

use super::definition::{
    CoEdgeDef, CompSolidDef, CompoundDef, EdgeDef, FaceDef, OccurrenceDef, ProductDef, ShellDef,
    SolidDef, VertexDef, WireDef,
};
use super::item_id::ItemId;
use super::node_id::{NodeId, NodeKind, NODE_KIND_COUNT};
use super::uid::Uid;
use super::parity_orientation::ParityOrientation;
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, RefId, RefKind, ShellRefId, SolidRefId, VertexRefId,
    WireRefId,
};
use super::reference::{
    ChildRef, FaceRef, OccurrenceRef, ShellRef, SolidRef, VertexRef, WireRef,
};
use super::relations::{
    append_unique_id, CompSolidRelations, CompoundRelations, EdgeRelations, FaceRelations,
    OccurrenceRelations, ProductRelations, ShellRelations, SolidRelations, VertexRelations,
    WireRelations,
};
use super::rep_id::RepKind;
use super::representation::{
    CoEdgeCurve2DRep, CoEdgePolygon2DRep, CoEdgePolygonOnTriRep, EdgeCurve3DRep, EdgePolygon3DRep,
    FaceSurfaceRep, FaceTriangulationRep,
};
use super::soft_remove::SoftRemoveState;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    VertexId, WireId,
};

/// `BRepGraphInc_Storage` (`hxx:54`).
#[derive(Clone)]
pub struct Storage {
    pub vertices: Vec<VertexDef>,
    pub edges: Vec<EdgeDef>,
    pub coedges: Vec<CoEdgeDef>,
    pub wires: Vec<WireDef>,
    pub faces: Vec<FaceDef>,
    pub shells: Vec<ShellDef>,
    pub solids: Vec<SolidDef>,
    pub compounds: Vec<CompoundDef>,
    pub compsolids: Vec<CompSolidDef>,
    pub products: Vec<ProductDef>,
    pub occurrences: Vec<OccurrenceDef>,

    pub vertex_refs: Vec<VertexRef>,
    pub wire_refs: Vec<WireRef>,
    pub face_refs: Vec<FaceRef>,
    pub shell_refs: Vec<ShellRef>,
    pub solid_refs: Vec<SolidRef>,
    pub child_refs: Vec<ChildRef>,
    pub occurrence_refs: Vec<OccurrenceRef>,

    pub vertex_relations: Vec<VertexRelations>,
    pub edge_relations: Vec<EdgeRelations>,
    pub wire_relations: Vec<WireRelations>,
    pub face_relations: Vec<FaceRelations>,
    pub shell_relations: Vec<ShellRelations>,
    pub solid_relations: Vec<SolidRelations>,
    pub compound_relations: Vec<CompoundRelations>,
    pub compsolid_relations: Vec<CompSolidRelations>,
    pub product_relations: Vec<ProductRelations>,
    pub occurrence_relations: Vec<OccurrenceRelations>,

    pub edge_curves3d: Vec<EdgeCurve3DRep>,
    pub edge_polygons3d: Vec<EdgePolygon3DRep>,
    pub face_surfaces: Vec<FaceSurfaceRep>,
    pub face_triangulations: Vec<FaceTriangulationRep>,
    pub coedge_curves2d: Vec<CoEdgeCurve2DRep>,
    pub coedge_polygons2d: Vec<CoEdgePolygon2DRep>,
    pub coedge_polygons_on_tri: Vec<CoEdgePolygonOnTriRep>,

    /// Document-root product list (`RootProductIds` / `ChangeRootProductIds`).
    pub root_product_ids: Vec<ProductId>,

    /// Soft-remove bit-planes (`RemovedFlags` / `MarkRemoved` / `IsRemoved`).
    soft_remove: SoftRemoveState,

    /// `GuardedFlags` bit-plane for active `MutGuard` scopes (`IsGuarded`).
    pub(crate) guarded: HashSet<ItemId>,
    /// `OwnedFlags` bit-plane (`IsOwned` / `SetOwned`) — set by LayerLock.
    pub(crate) owned: HashSet<ItemId>,

    /// `RemoveSubgraphDepth` (`Storage.hxx`) — nesting for cascade validation.
    remove_subgraph_depth: u32,

    /// Per-kind next UID counters (`NextUIDCounter`, start at 1).
    next_node_uid: [u32; NODE_KIND_COUNT],
    next_ref_uid: [u32; 7],
    /// Reverse index `UID -> NodeId` (`myUIDToNodeId`).
    uid_to_node: HashMap<Uid, NodeId>,

    /// `myNodeToCompounds` — child node -> compound ChildRefIds.
    pub(crate) node_to_compounds: HashMap<NodeId, Vec<ChildRefId>>,
    /// `myNodeToOccurrences` — shape node -> OccurrenceRefIds.
    pub(crate) node_to_occurrences: HashMap<NodeId, Vec<OccurrenceRefId>>,

    /// `myOriginalShapes` — construction-time NodeId -> TopoDS_Shape.
    pub(crate) original_shapes: HashMap<NodeId, TopoShape>,
    /// `myShapeToNodeId` — definition shape key -> NodeId.
    pub(crate) shape_to_node: HashMap<ShapeMapKey, NodeId>,
    /// `myCurrentShapes` — reconstructed Shape() cache (`Storage.hxx:1900`).
    pub(crate) current_shapes: HashMap<NodeId, CachedShape>,
    /// `myDeferredMode` (`Storage.hxx:1895`) — Editor deferred invalidation.
    pub(crate) deferred_mode: bool,
    /// `ChangeDeferredModified` queue (`Storage.hxx:97`).
    pub(crate) deferred_modified: Vec<NodeId>,
    /// `ChangeDeferredRefModified` queue (`Storage.hxx`).
    pub(crate) deferred_ref_modified: Vec<RefId>,
    /// `myPropagationWave` (`Storage.hxx:1896`).
    propagation_wave: u32,
    /// `myGraphGUID` (`Storage.hxx:1892`) — 16-byte graph identity.
    graph_guid: [u8; 16],
    /// Reverse index `RefUID -> RefId`.
    ref_uid_to_ref: HashMap<super::uid::RefUid, RefId>,

    generation: u32,
}

/// `BRepGraphInc_Storage::CachedShape` (`Storage.hxx:60-64`).
#[derive(Clone, Debug)]
pub struct CachedShape {
    pub shape: TopoShape,
    pub stored_subtree_gen: u32,
}

impl Default for Storage {
    fn default() -> Self {
        Self {
            vertices: Vec::new(),
            edges: Vec::new(),
            coedges: Vec::new(),
            wires: Vec::new(),
            faces: Vec::new(),
            shells: Vec::new(),
            solids: Vec::new(),
            compounds: Vec::new(),
            compsolids: Vec::new(),
            products: Vec::new(),
            occurrences: Vec::new(),
            vertex_refs: Vec::new(),
            wire_refs: Vec::new(),
            face_refs: Vec::new(),
            shell_refs: Vec::new(),
            solid_refs: Vec::new(),
            child_refs: Vec::new(),
            occurrence_refs: Vec::new(),
            vertex_relations: Vec::new(),
            edge_relations: Vec::new(),
            wire_relations: Vec::new(),
            face_relations: Vec::new(),
            shell_relations: Vec::new(),
            solid_relations: Vec::new(),
            compound_relations: Vec::new(),
            compsolid_relations: Vec::new(),
            product_relations: Vec::new(),
            occurrence_relations: Vec::new(),
            edge_curves3d: Vec::new(),
            edge_polygons3d: Vec::new(),
            face_surfaces: Vec::new(),
            face_triangulations: Vec::new(),
            coedge_curves2d: Vec::new(),
            coedge_polygons2d: Vec::new(),
            coedge_polygons_on_tri: Vec::new(),
            root_product_ids: Vec::new(),
            soft_remove: SoftRemoveState::default(),
            guarded: HashSet::new(),
            owned: HashSet::new(),
            remove_subgraph_depth: 0,
            next_node_uid: [1; NODE_KIND_COUNT],
            next_ref_uid: [1; 7],
            uid_to_node: HashMap::new(),
            node_to_compounds: HashMap::new(),
            node_to_occurrences: HashMap::new(),
            original_shapes: HashMap::new(),
            shape_to_node: HashMap::new(),
            current_shapes: HashMap::new(),
            deferred_mode: false,
            deferred_modified: Vec::new(),
            deferred_ref_modified: Vec::new(),
            propagation_wave: 0,
            graph_guid: [0u8; 16],
            ref_uid_to_ref: HashMap::new(),
            generation: 0,
        }
    }
}

impl Storage {
    /// `BRepGraphInc_Storage()` (`hxx:70`).
    pub fn new() -> Self {
        Self::default()
    }

    /// Clear all entity tables (`Clear` path used by `BRepGraph::Clear`).
    /// UID counters, generation, GraphGUID, and propagation wave are preserved
    /// (`hxx:1596` / Store::Clear note); `BRepGraph::Clear` then bumps generation
    /// and refreshes GraphGUID.
    pub fn clear(&mut self) {
        let next_node_uid = self.next_node_uid;
        let next_ref_uid = self.next_ref_uid;
        let generation = self.generation;
        let graph_guid = self.graph_guid;
        let propagation_wave = self.propagation_wave;
        *self = Self::new();
        self.next_node_uid = next_node_uid;
        self.next_ref_uid = next_ref_uid;
        self.generation = generation;
        self.graph_guid = graph_guid;
        self.propagation_wave = propagation_wave;
    }

    /// `IsEmpty()` (`hxx:117`): no topology definitions allocated.
    pub fn is_empty(&self) -> bool {
        self.vertices.is_empty()
            && self.edges.is_empty()
            && self.wires.is_empty()
            && self.faces.is_empty()
            && self.shells.is_empty()
            && self.solids.is_empty()
            && self.compounds.is_empty()
            && self.compsolids.is_empty()
            && self.products.is_empty()
            && self.occurrences.is_empty()
    }

    pub fn generation(&self) -> u32 {
        self.generation
    }

    /// `SetGeneration` (`Storage.hxx`).
    pub fn set_generation(&mut self, generation: u32) {
        self.generation = generation;
    }

    pub fn increment_generation(&mut self) {
        self.generation = self.generation.wrapping_add(1);
    }

    /// `GraphGUID()` (`Storage.hxx:150`).
    pub fn graph_guid(&self) -> [u8; 16] {
        self.graph_guid
    }

    /// `SetGraphGUID` (`Storage.hxx:153`).
    pub fn set_graph_guid(&mut self, guid: [u8; 16]) {
        self.graph_guid = guid;
    }

    /// `PropagationWave` (`Storage.hxx:165`).
    pub fn propagation_wave(&self) -> u32 {
        self.propagation_wave
    }

    /// `AdvancePropagationWave` (`Storage.hxx:171-173`).
    pub fn advance_propagation_wave(&mut self) -> u32 {
        self.propagation_wave = self.propagation_wave.wrapping_add(1);
        self.propagation_wave
    }

    /// `ClearDeferredQueues` (`Storage.hxx`).
    pub fn clear_deferred_queues(&mut self) {
        self.deferred_modified.clear();
        self.deferred_ref_modified.clear();
    }

    /// `TopoView::Gen().NbNodes()` — allocated slots across all kinds.
    pub fn nb_nodes(&self) -> u32 {
        self.nb(NodeKind::Vertex)
            + self.nb(NodeKind::Edge)
            + self.nb(NodeKind::CoEdge)
            + self.nb(NodeKind::Wire)
            + self.nb(NodeKind::Face)
            + self.nb(NodeKind::Shell)
            + self.nb(NodeKind::Solid)
            + self.nb(NodeKind::Compound)
            + self.nb(NodeKind::CompSolid)
            + self.nb(NodeKind::Product)
            + self.nb(NodeKind::Occurrence)
    }

    /// `SetNextNodeUIDCounter` (`Storage.hxx`).
    pub fn set_next_node_uid_counter(&mut self, kind: NodeKind, counter: u32) {
        let idx = kind as usize;
        if idx < self.next_node_uid.len() {
            self.next_node_uid[idx] = counter;
        }
    }

    /// `SetNextRefUIDCounter` (`Storage.hxx`).
    pub fn set_next_ref_uid_counter(&mut self, kind: RefKind, counter: u32) {
        let idx = kind as usize;
        if idx < self.next_ref_uid.len() {
            self.next_ref_uid[idx] = counter;
        }
    }

    /// `RebuildUIDReverseIndexes` (`Storage.cxx`) — rebuild `UID -> NodeId`
    /// and `RefUID -> RefId`.
    pub fn rebuild_uid_reverse_indexes(&mut self) {
        self.uid_to_node.clear();
        for kind in [
            NodeKind::Vertex,
            NodeKind::Edge,
            NodeKind::CoEdge,
            NodeKind::Wire,
            NodeKind::Face,
            NodeKind::Shell,
            NodeKind::Solid,
            NodeKind::Compound,
            NodeKind::CompSolid,
            NodeKind::Product,
            NodeKind::Occurrence,
        ] {
            let nb = self.nb(kind);
            for i in 0..nb {
                let node = NodeId::new(kind, i);
                if self.is_node_removed(node) {
                    continue;
                }
                if let Some(base) = self.base_def(node) {
                    if base.uid > 0 {
                        self.uid_to_node.insert(Uid::new(kind, base.uid), node);
                    }
                }
            }
        }

        self.ref_uid_to_ref.clear();
        for kind in [
            RefKind::Shell,
            RefKind::Face,
            RefKind::Wire,
            RefKind::Vertex,
            RefKind::Solid,
            RefKind::Child,
            RefKind::Occurrence,
        ] {
            let nb = self.nb_refs(kind);
            for i in 0..nb {
                let ref_id = RefId::new(kind, i);
                if self.is_ref_removed(ref_id) {
                    continue;
                }
                let uid = self.ref_uid(ref_id);
                if uid.is_valid() {
                    self.ref_uid_to_ref.insert(uid, ref_id);
                }
            }
        }
    }

    /// `UIDsView::RefIdFrom` via reverse index.
    pub fn ref_id_from_uid(&self, uid: super::uid::RefUid) -> RefId {
        if !uid.is_valid() {
            return RefId::default();
        }
        let Some(&ref_id) = self.ref_uid_to_ref.get(&uid) else {
            return RefId::default();
        };
        if !self.ref_in_range(ref_id) || self.is_ref_removed(ref_id) {
            return RefId::default();
        }
        let current = self.ref_uid(ref_id);
        if current != uid {
            return RefId::default();
        }
        ref_id
    }

    /// Active count for a topology kind (matches `TopoView::*.Nb()`).
    pub fn nb(&self, kind: NodeKind) -> u32 {
        match kind {
            NodeKind::Vertex => self.vertices.len() as u32,
            NodeKind::Edge => self.edges.len() as u32,
            NodeKind::CoEdge => self.coedges.len() as u32,
            NodeKind::Wire => self.wires.len() as u32,
            NodeKind::Face => self.faces.len() as u32,
            NodeKind::Shell => self.shells.len() as u32,
            NodeKind::Solid => self.solids.len() as u32,
            NodeKind::Compound => self.compounds.len() as u32,
            NodeKind::CompSolid => self.compsolids.len() as u32,
            NodeKind::Product => self.products.len() as u32,
            NodeKind::Occurrence => self.occurrences.len() as u32,
        }
    }

    /// `NbActive*()` — allocated slots minus soft-removed (`hxx:250-280`).
    pub fn nb_active(&self, kind: NodeKind) -> u32 {
        self.nb(kind)
            .saturating_sub(self.soft_remove.nb_removed_nodes(kind))
    }

    /// `NbActiveFaceSurfaces` (`Storage.cxx:3663-3666`).
    pub fn nb_active_face_surfaces(&self) -> u32 {
        self.nb_face_surfaces().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::rep_id::RepKind::FaceSurface),
        )
    }

    /// `NbActiveEdgeCurves3D` (`Storage.cxx:3649-3652`).
    pub fn nb_active_edge_curves3d(&self) -> u32 {
        self.nb_edge_curves3d().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::rep_id::RepKind::EdgeCurve3D),
        )
    }

    /// `NbActiveCoEdgeCurves2D` (`Storage.cxx:3655-3658`).
    pub fn nb_active_coedge_curves2d(&self) -> u32 {
        self.nb_coedge_curves2d().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::rep_id::RepKind::CoEdgeCurve2D),
        )
    }

    /// `NbActiveFaceTriangulations` (`Storage.cxx:3670-3673`).
    pub fn nb_active_face_triangulations(&self) -> u32 {
        self.nb_face_triangulations().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::rep_id::RepKind::FaceTriangulation),
        )
    }

    /// `NbActiveEdgePolygons3D` (`Storage.cxx:3677-3680`).
    pub fn nb_active_edge_polygons3d(&self) -> u32 {
        self.nb_edge_polygons3d().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::rep_id::RepKind::EdgePolygon3D),
        )
    }

    /// `NbActiveCoEdgePolygons2D` (`Storage.cxx:3684-3687`).
    pub fn nb_active_coedge_polygons2d(&self) -> u32 {
        self.nb_coedge_polygons2d().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::rep_id::RepKind::CoEdgePolygon2D),
        )
    }

    /// `NbActiveCoEdgePolygonsOnTri` (`Storage.cxx:3691-3694`).
    pub fn nb_active_coedge_polygons_on_tri(&self) -> u32 {
        self.nb_coedge_polygons_on_tri().saturating_sub(
            self.soft_remove
                .nb_removed_reps(super::rep_id::RepKind::CoEdgePolygonOnTri),
        )
    }

    /// `AllocateNodeUID` (`cxx:562-620`).
    pub fn allocate_node_uid(&mut self, node: NodeId) -> Uid {
        if !node.is_valid_in(self.nb(node.kind)) {
            return Uid::invalid();
        }
        let kind_idx = node.kind as usize;
        let counter = self.next_node_uid[kind_idx];
        self.next_node_uid[kind_idx] = counter.wrapping_add(1);
        if let Some(base) = self.base_def_mut(node) {
            base.uid = counter;
        }
        let uid = Uid::new(node.kind, counter);
        self.uid_to_node.insert(uid, node);
        uid
    }

    /// `UIDsView::Of(NodeId)` via BaseDef.UID.
    pub fn node_uid(&self, node: NodeId) -> Uid {
        if !node.is_valid_in(self.nb(node.kind)) || self.is_node_removed(node) {
            return Uid::invalid();
        }
        let Some(base) = self.base_def(node) else {
            return Uid::invalid();
        };
        Uid::new(node.kind, base.uid)
    }

    pub fn has_uid(&self, uid: Uid) -> bool {
        uid.is_valid() && self.uid_to_node.contains_key(&uid)
    }

    /// `UIDsView::NodeIdFrom` (`cxx:164-191`).
    pub fn node_id_from_uid(&self, uid: Uid) -> NodeId {
        if !uid.is_valid() {
            return NodeId::default();
        }
        let Some(&node) = self.uid_to_node.get(&uid) else {
            return NodeId::default();
        };
        if !node.is_valid_in(self.nb(node.kind)) || self.is_node_removed(node) {
            return NodeId::default();
        }
        let Some(base) = self.base_def(node) else {
            return NodeId::default();
        };
        if base.uid != uid.counter {
            return NodeId::default();
        }
        node
    }

    /// `UIDsView::Of(RefId)` via BaseRef.UID.
    pub fn ref_uid(&self, ref_id: RefId) -> super::uid::RefUid {
        use super::uid::RefUid;
        if !ref_id.is_valid() || !self.ref_in_range(ref_id) || self.is_ref_removed(ref_id) {
            return RefUid::invalid();
        }
        let counter = match ref_id.kind {
            RefKind::Shell => self.shell_refs[ref_id.index as usize].base.uid,
            RefKind::Face => self.face_refs[ref_id.index as usize].base.uid,
            RefKind::Wire => self.wire_refs[ref_id.index as usize].base.uid,
            RefKind::Vertex => self.vertex_refs[ref_id.index as usize].base.uid,
            RefKind::Solid => self.solid_refs[ref_id.index as usize].base.uid,
            RefKind::Child => self.child_refs[ref_id.index as usize].base.uid,
            RefKind::Occurrence => self.occurrence_refs[ref_id.index as usize].base.uid,
        };
        RefUid::new(ref_id.kind, counter)
    }

    /// `AllocateRefUID` (`cxx:624+`) — writes BaseRef.UID.
    pub fn allocate_ref_uid(&mut self, kind: RefKind, index: u32) -> u32 {
        let kind_idx = kind as usize;
        if kind_idx >= self.next_ref_uid.len() {
            return 0;
        }
        let counter = self.next_ref_uid[kind_idx];
        self.next_ref_uid[kind_idx] = counter.wrapping_add(1);
        match kind {
            RefKind::Shell if (index as usize) < self.shell_refs.len() => {
                self.shell_refs[index as usize].base.uid = counter;
            }
            RefKind::Face if (index as usize) < self.face_refs.len() => {
                self.face_refs[index as usize].base.uid = counter;
            }
            RefKind::Wire if (index as usize) < self.wire_refs.len() => {
                self.wire_refs[index as usize].base.uid = counter;
            }
            RefKind::Vertex if (index as usize) < self.vertex_refs.len() => {
                self.vertex_refs[index as usize].base.uid = counter;
            }
            RefKind::Solid if (index as usize) < self.solid_refs.len() => {
                self.solid_refs[index as usize].base.uid = counter;
            }
            RefKind::Child if (index as usize) < self.child_refs.len() => {
                self.child_refs[index as usize].base.uid = counter;
            }
            RefKind::Occurrence if (index as usize) < self.occurrence_refs.len() => {
                self.occurrence_refs[index as usize].base.uid = counter;
            }
            _ => return 0,
        }
        let ref_id = RefId::new(kind, index);
        let uid = super::uid::RefUid::new(kind, counter);
        if uid.is_valid() {
            self.ref_uid_to_ref.insert(uid, ref_id);
        }
        counter
    }

    pub(crate) fn base_def(&self, node: NodeId) -> Option<&super::definition::BaseDef> {
        if !node.is_valid_in(self.nb(node.kind)) {
            return None;
        }
        Some(match node.kind {
            NodeKind::Vertex => &self.vertices[node.index as usize].base,
            NodeKind::Edge => &self.edges[node.index as usize].base,
            NodeKind::CoEdge => &self.coedges[node.index as usize].base,
            NodeKind::Wire => &self.wires[node.index as usize].base,
            NodeKind::Face => &self.faces[node.index as usize].base,
            NodeKind::Shell => &self.shells[node.index as usize].base,
            NodeKind::Solid => &self.solids[node.index as usize].base,
            NodeKind::Compound => &self.compounds[node.index as usize].base,
            NodeKind::CompSolid => &self.compsolids[node.index as usize].base,
            NodeKind::Product => &self.products[node.index as usize].base,
            NodeKind::Occurrence => &self.occurrences[node.index as usize].base,
        })
    }

    pub(crate) fn base_def_mut(&mut self, node: NodeId) -> Option<&mut super::definition::BaseDef> {
        if !node.is_valid_in(self.nb(node.kind)) {
            return None;
        }
        Some(match node.kind {
            NodeKind::Vertex => &mut self.vertices[node.index as usize].base,
            NodeKind::Edge => &mut self.edges[node.index as usize].base,
            NodeKind::CoEdge => &mut self.coedges[node.index as usize].base,
            NodeKind::Wire => &mut self.wires[node.index as usize].base,
            NodeKind::Face => &mut self.faces[node.index as usize].base,
            NodeKind::Shell => &mut self.shells[node.index as usize].base,
            NodeKind::Solid => &mut self.solids[node.index as usize].base,
            NodeKind::Compound => &mut self.compounds[node.index as usize].base,
            NodeKind::CompSolid => &mut self.compsolids[node.index as usize].base,
            NodeKind::Product => &mut self.products[node.index as usize].base,
            NodeKind::Occurrence => &mut self.occurrences[node.index as usize].base,
        })
    }

    /// `IsRemoved(NodeId)` (`hxx:1922` TypedStorePlanes dispatch).
    pub fn is_node_removed(&self, node: NodeId) -> bool {
        node.is_valid_in(self.nb(node.kind)) && self.soft_remove.is_node_removed(node)
    }

    /// `MarkRemoved(NodeId)` (`cxx:3170-3242`).
    pub fn mark_node_removed(&mut self, node: NodeId) -> bool {
        if !node.is_valid_in(self.nb(node.kind)) {
            return false;
        }
        let removed = self.soft_remove.mark_node_removed(node);
        if removed {
            self.unbind_original_on_remove(node);
        }
        removed
    }

    /// `IsRemoved(RepId)` / `RepStore::IsRemoved` (`hxx:1843-1846`).
    pub fn is_rep_removed(&self, kind: RepKind, index: u32) -> bool {
        let in_range = match kind {
            RepKind::EdgeCurve3D => index < self.nb_edge_curves3d(),
            RepKind::EdgePolygon3D => index < self.nb_edge_polygons3d(),
            RepKind::CoEdgeCurve2D => index < self.nb_coedge_curves2d(),
            RepKind::CoEdgePolygon2D => index < self.nb_coedge_polygons2d(),
            RepKind::CoEdgePolygonOnTri => index < self.nb_coedge_polygons_on_tri(),
            RepKind::FaceSurface => index < self.nb_face_surfaces(),
            RepKind::FaceTriangulation => index < self.nb_face_triangulations(),
        };
        in_range && self.soft_remove.is_rep_removed(kind, index)
    }

    /// `MarkRemoved(RepId)` (`cxx:3246+`).
    pub fn mark_rep_removed(&mut self, kind: RepKind, index: u32) -> bool {
        if !self.rep_in_range(kind, index) {
            return false;
        }
        self.soft_remove.mark_rep_removed(kind, index)
    }

    /// `SetRemoved(RepId, false)` — reactivate use-record (`Setters.cxx` update path).
    pub fn clear_rep_removed(&mut self, kind: RepKind, index: u32) -> bool {
        if !self.rep_in_range(kind, index) {
            return false;
        }
        self.soft_remove.clear_rep_removed(kind, index)
    }

    fn rep_in_range(&self, kind: RepKind, index: u32) -> bool {
        match kind {
            RepKind::EdgeCurve3D => index < self.nb_edge_curves3d(),
            RepKind::EdgePolygon3D => index < self.nb_edge_polygons3d(),
            RepKind::CoEdgeCurve2D => index < self.nb_coedge_curves2d(),
            RepKind::CoEdgePolygon2D => index < self.nb_coedge_polygons2d(),
            RepKind::CoEdgePolygonOnTri => index < self.nb_coedge_polygons_on_tri(),
            RepKind::FaceSurface => index < self.nb_face_surfaces(),
            RepKind::FaceTriangulation => index < self.nb_face_triangulations(),
        }
    }

    /// `IsRemoved(RefId)`.
    pub fn is_ref_removed(&self, ref_id: RefId) -> bool {
        ref_id.is_valid()
            && self.ref_in_range(ref_id)
            && self.soft_remove.is_ref_removed(ref_id)
    }

    /// `MarkRemovedRef` (`cxx:3311-3350`).
    pub fn mark_removed_ref(&mut self, ref_id: RefId) -> bool {
        if !ref_id.is_valid() || !self.ref_in_range(ref_id) {
            return false;
        }
        self.soft_remove.mark_ref_removed(ref_id)
    }

    pub(crate) fn ref_in_range(&self, ref_id: RefId) -> bool {
        match ref_id.kind {
            RefKind::Shell => (ref_id.index as usize) < self.shell_refs.len(),
            RefKind::Face => (ref_id.index as usize) < self.face_refs.len(),
            RefKind::Wire => (ref_id.index as usize) < self.wire_refs.len(),
            RefKind::Vertex => (ref_id.index as usize) < self.vertex_refs.len(),
            RefKind::Solid => (ref_id.index as usize) < self.solid_refs.len(),
            RefKind::Child => (ref_id.index as usize) < self.child_refs.len(),
            RefKind::Occurrence => (ref_id.index as usize) < self.occurrence_refs.len(),
        }
    }

    pub fn remove_subgraph_depth(&self) -> u32 {
        self.remove_subgraph_depth
    }

    pub fn increment_remove_subgraph_depth(&mut self) {
        self.remove_subgraph_depth = self.remove_subgraph_depth.saturating_add(1);
    }

    pub fn decrement_remove_subgraph_depth(&mut self) {
        self.remove_subgraph_depth = self.remove_subgraph_depth.saturating_sub(1);
    }

    pub fn unbind_node_uid(&mut self, node: NodeId) {
        if let Some(base) = self.base_def(node) {
            let uid = Uid::new(node.kind, base.uid);
            self.uid_to_node.remove(&uid);
        }
    }

    pub fn remove_from_root_products(&mut self, product_id: ProductId) {
        self.root_product_ids.retain(|p| *p != product_id);
    }

    pub fn nb_wire_refs(&self) -> u32 {
        self.wire_refs.len() as u32
    }

    pub fn nb_face_refs(&self) -> u32 {
        self.face_refs.len() as u32
    }

    pub fn nb_shell_refs(&self) -> u32 {
        self.shell_refs.len() as u32
    }

    pub fn nb_vertex_refs(&self) -> u32 {
        self.vertex_refs.len() as u32
    }

    pub fn nb_solid_refs(&self) -> u32 {
        self.solid_refs.len() as u32
    }

    pub fn nb_child_refs(&self) -> u32 {
        self.child_refs.len() as u32
    }

    pub fn nb_occurrence_refs(&self) -> u32 {
        self.occurrence_refs.len() as u32
    }

    /// `Nb*Refs` by kind (`RefsView::GenOps::Nb`, `RefsView.cxx:257-279`).
    pub fn nb_refs(&self, kind: RefKind) -> u32 {
        match kind {
            RefKind::Shell => self.nb_shell_refs(),
            RefKind::Face => self.nb_face_refs(),
            RefKind::Wire => self.nb_wire_refs(),
            RefKind::Vertex => self.nb_vertex_refs(),
            RefKind::Solid => self.nb_solid_refs(),
            RefKind::Child => self.nb_child_refs(),
            RefKind::Occurrence => self.nb_occurrence_refs(),
        }
    }

    /// `NbActive*Refs` (`Storage` active-ref counts).
    pub fn nb_active_refs(&self, kind: RefKind) -> u32 {
        self.nb_refs(kind)
            .saturating_sub(self.soft_remove.nb_removed_refs(kind))
    }

    pub fn append_vertex(&mut self, def: VertexDef) -> VertexId {
        let id = VertexId::new(self.vertices.len() as u32);
        self.vertices.push(def);
        self.vertex_relations.push(VertexRelations::default());
        id
    }

    pub fn append_edge(&mut self, def: EdgeDef) -> EdgeId {
        let id = EdgeId::new(self.edges.len() as u32);
        self.edges.push(def);
        self.edge_relations.push(EdgeRelations::default());
        id
    }

    pub fn append_coedge(&mut self, def: CoEdgeDef) -> CoEdgeId {
        let id = CoEdgeId::new(self.coedges.len() as u32);
        self.coedges.push(def);
        id
    }

    pub fn append_wire(&mut self, def: WireDef) -> WireId {
        let id = WireId::new(self.wires.len() as u32);
        self.wires.push(def);
        self.wire_relations.push(WireRelations::default());
        id
    }

    pub fn append_face(&mut self, def: FaceDef) -> FaceId {
        let id = FaceId::new(self.faces.len() as u32);
        self.faces.push(def);
        self.face_relations.push(FaceRelations::default());
        id
    }

    pub fn append_shell(&mut self, def: ShellDef) -> ShellId {
        let id = ShellId::new(self.shells.len() as u32);
        self.shells.push(def);
        self.shell_relations.push(ShellRelations::default());
        id
    }

    pub fn append_solid(&mut self, def: SolidDef) -> SolidId {
        let id = SolidId::new(self.solids.len() as u32);
        self.solids.push(def);
        self.solid_relations.push(SolidRelations::default());
        id
    }

    pub fn append_compound(&mut self, def: CompoundDef) -> CompoundId {
        let id = CompoundId::new(self.compounds.len() as u32);
        self.compounds.push(def);
        self.compound_relations.push(CompoundRelations::default());
        id
    }

    pub fn append_compsolid(&mut self, def: CompSolidDef) -> CompSolidId {
        let id = CompSolidId::new(self.compsolids.len() as u32);
        self.compsolids.push(def);
        self.compsolid_relations.push(CompSolidRelations::default());
        id
    }

    pub fn append_product(&mut self, def: ProductDef) -> ProductId {
        let id = ProductId::new(self.products.len() as u32);
        self.products.push(def);
        self.product_relations.push(ProductRelations::default());
        id
    }

    pub fn append_occurrence(&mut self, def: OccurrenceDef) -> OccurrenceId {
        let id = OccurrenceId::new(self.occurrences.len() as u32);
        self.occurrences.push(def);
        self.occurrence_relations.push(OccurrenceRelations::default());
        id
    }

    pub fn append_vertex_ref(&mut self) -> VertexRefId {
        let id = VertexRefId::new(self.vertex_refs.len() as u32);
        self.vertex_refs.push(VertexRef::default());
        id
    }

    pub fn append_wire_ref(&mut self) -> WireRefId {
        let id = WireRefId::new(self.wire_refs.len() as u32);
        self.wire_refs.push(WireRef::default());
        id
    }

    pub fn append_face_ref(&mut self) -> FaceRefId {
        let id = FaceRefId::new(self.face_refs.len() as u32);
        self.face_refs.push(FaceRef::default());
        id
    }

    pub fn append_shell_ref(&mut self) -> ShellRefId {
        let id = ShellRefId::new(self.shell_refs.len() as u32);
        self.shell_refs.push(ShellRef::default());
        id
    }

    pub fn append_solid_ref(&mut self) -> SolidRefId {
        let id = SolidRefId::new(self.solid_refs.len() as u32);
        self.solid_refs.push(SolidRef::default());
        id
    }

    pub fn append_child_ref(&mut self) -> ChildRefId {
        let id = ChildRefId::new(self.child_refs.len() as u32);
        self.child_refs.push(ChildRef::default());
        id
    }

    pub fn vertex_ref(&self, id: VertexRefId) -> &VertexRef {
        &self.vertex_refs[id.index as usize]
    }

    pub fn wire_ref(&self, id: WireRefId) -> &WireRef {
        &self.wire_refs[id.index as usize]
    }

    pub fn face_ref(&self, id: FaceRefId) -> &FaceRef {
        &self.face_refs[id.index as usize]
    }

    pub fn shell_ref(&self, id: ShellRefId) -> &ShellRef {
        &self.shell_refs[id.index as usize]
    }

    pub fn solid_ref(&self, id: SolidRefId) -> &SolidRef {
        &self.solid_refs[id.index as usize]
    }

    pub fn child_ref(&self, id: ChildRefId) -> &ChildRef {
        &self.child_refs[id.index as usize]
    }

    pub fn coedge(&self, id: CoEdgeId) -> &CoEdgeDef {
        &self.coedges[id.index as usize]
    }

    pub fn edge(&self, id: EdgeId) -> &EdgeDef {
        &self.edges[id.index as usize]
    }

    pub fn edge_mut(&mut self, id: EdgeId) -> &mut EdgeDef {
        &mut self.edges[id.index as usize]
    }

    pub fn vertex(&self, id: VertexId) -> &VertexDef {
        &self.vertices[id.index as usize]
    }

    pub fn vertex_mut(&mut self, id: VertexId) -> &mut VertexDef {
        &mut self.vertices[id.index as usize]
    }

    pub fn face_relations(&self, id: FaceId) -> &FaceRelations {
        &self.face_relations[id.index as usize]
    }

    pub fn wire_relations(&self, id: WireId) -> &WireRelations {
        &self.wire_relations[id.index as usize]
    }

    pub fn edge_relations(&self, id: EdgeId) -> &EdgeRelations {
        &self.edge_relations[id.index as usize]
    }

    pub fn shell_relations(&self, id: ShellId) -> &ShellRelations {
        &self.shell_relations[id.index as usize]
    }

    pub fn solid_relations(&self, id: SolidId) -> &SolidRelations {
        &self.solid_relations[id.index as usize]
    }

    pub fn compound_relations(&self, id: CompoundId) -> &CompoundRelations {
        &self.compound_relations[id.index as usize]
    }

    pub fn compsolid_relations(&self, id: CompSolidId) -> &CompSolidRelations {
        &self.compsolid_relations[id.index as usize]
    }

    /// `SetWireCoEdges` — replace wire coedge sequence in place.
    pub fn set_wire_coedges(&mut self, wire_id: WireId, ordered: Vec<CoEdgeId>) {
        if !wire_id.is_valid_in(self.nb(NodeKind::Wire)) {
            return;
        }
        self.wire_relations[wire_id.index as usize].coedge_ids = ordered;
    }

    /// `ReverseWireCoEdges` (`Storage.cxx:2643-2663`).
    pub fn reverse_wire_coedges(&mut self, wire_id: WireId) {
        if !wire_id.is_valid_in(self.nb(NodeKind::Wire)) {
            return;
        }
        let refs = &mut self.wire_relations[wire_id.index as usize].coedge_ids;
        let nb = refs.len();
        if nb < 2 {
            return;
        }
        let mut i = 0;
        let mut j = nb - 1;
        while i < j {
            refs.swap(i, j);
            i += 1;
            j -= 1;
        }
    }

    /// `CanonicalizeWireCoEdgeOrderStatus` (`Storage.cxx:1896-1914`).
    pub fn canonicalize_wire_coedge_order_status(
        &mut self,
        wire_id: WireId,
    ) -> super::wire_order::WireCoEdgeOrderStatus {
        use super::wire_order::{build_coedge_order, WireCoEdgeOrderStatus};
        if !wire_id.is_valid_in(self.nb(NodeKind::Wire)) {
            return WireCoEdgeOrderStatus::InvalidInput;
        }
        let current = self.wire_relations(wire_id).coedge_ids.clone();
        let (status, ordered) = build_coedge_order(self, wire_id, &current);
        if matches!(
            status,
            WireCoEdgeOrderStatus::Reordered
                | WireCoEdgeOrderStatus::ToleranceOrdered
                | WireCoEdgeOrderStatus::Partial
        ) {
            self.set_wire_coedges(wire_id, ordered);
        }
        status
    }

    /// `AppendVertexRef` + field fill (`Populate.cxx:203-214`).
    pub fn append_vertex_ref_filled(
        &mut self,
        vertex_id: VertexId,
        orientation: ParityOrientation,
        parent_edge_id: EdgeId,
    ) -> VertexRefId {
        let id = self.append_vertex_ref();
        let entry = &mut self.vertex_refs[id.index as usize];
        entry.child_vertex_id = vertex_id;
        entry.parent_edge_id = parent_edge_id;
        entry.orientation = orientation;
        id
    }

    /// `CreateCoEdgeUse` (`cxx:1927-1944`).
    pub fn create_coedge_use(
        &mut self,
        parent_wire_id: WireId,
        child_edge_id: EdgeId,
        face_id: FaceId,
        orientation: ParityOrientation,
    ) -> CoEdgeId {
        let mut def = CoEdgeDef::default();
        def.parent_wire_id = parent_wire_id;
        def.child_edge_id = child_edge_id;
        def.face_id = face_id;
        def.orientation = orientation;
        let coedge_id = self.append_coedge(def);
        self.wire_relations[parent_wire_id.index as usize]
            .coedge_ids
            .push(coedge_id);
        append_unique_id(
            &mut self.edge_relations[child_edge_id.index as usize].coedge_ids,
            coedge_id,
        );
        coedge_id
    }

    /// `AttachEdgeToVertex` (`cxx:1948-1956`).
    pub fn attach_edge_to_vertex(&mut self, edge_id: EdgeId, vertex_id: VertexId) {
        if !edge_id.is_valid_in(self.nb(NodeKind::Edge))
            || !vertex_id.is_valid_in(self.nb(NodeKind::Vertex))
        {
            return;
        }
        append_unique_id(
            &mut self.vertex_relations[vertex_id.index as usize].edge_ids,
            edge_id,
        );
    }

    /// `AttachWireToFace` (`cxx:1960-1973`).
    pub fn attach_wire_to_face(
        &mut self,
        parent_face_id: FaceId,
        child_wire_id: WireId,
        orientation: ParityOrientation,
    ) -> WireRefId {
        let ref_id = self.append_wire_ref();
        {
            let entry = &mut self.wire_refs[ref_id.index as usize];
            entry.parent_face_id = parent_face_id;
            entry.child_wire_id = child_wire_id;
            entry.orientation = orientation;
        }
        self.face_relations[parent_face_id.index as usize]
            .wire_ref_ids
            .push(ref_id);
        append_unique_id(
            &mut self.wire_relations[child_wire_id.index as usize].parent_wire_ref_ids,
            ref_id,
        );
        ref_id
    }

    /// `AttachFaceToShell` (`cxx:1977-1990`).
    pub fn attach_face_to_shell(
        &mut self,
        parent_shell_id: ShellId,
        child_face_id: FaceId,
        orientation: ParityOrientation,
    ) -> FaceRefId {
        let ref_id = self.append_face_ref();
        {
            let entry = &mut self.face_refs[ref_id.index as usize];
            entry.parent_shell_id = parent_shell_id;
            entry.child_face_id = child_face_id;
            entry.orientation = orientation;
        }
        self.shell_relations[parent_shell_id.index as usize]
            .face_ref_ids
            .push(ref_id);
        append_unique_id(
            &mut self.face_relations[child_face_id.index as usize].parent_face_ref_ids,
            ref_id,
        );
        ref_id
    }

    /// `AttachShellToSolid` (`cxx:1994-2007`).
    pub fn attach_shell_to_solid(
        &mut self,
        parent_solid_id: SolidId,
        child_shell_id: ShellId,
        orientation: ParityOrientation,
    ) -> ShellRefId {
        let ref_id = self.append_shell_ref();
        {
            let entry = &mut self.shell_refs[ref_id.index as usize];
            entry.parent_solid_id = parent_solid_id;
            entry.child_shell_id = child_shell_id;
            entry.orientation = orientation;
        }
        self.solid_relations[parent_solid_id.index as usize]
            .shell_ref_ids
            .push(ref_id);
        append_unique_id(
            &mut self.shell_relations[child_shell_id.index as usize].parent_shell_ref_ids,
            ref_id,
        );
        ref_id
    }

    /// `AttachSolidToCompSolid` (`cxx:2011-2024`).
    pub fn attach_solid_to_compsolid(
        &mut self,
        parent_compsolid_id: CompSolidId,
        child_solid_id: SolidId,
        orientation: ParityOrientation,
    ) -> SolidRefId {
        let ref_id = self.append_solid_ref();
        {
            let entry = &mut self.solid_refs[ref_id.index as usize];
            entry.parent_compsolid_id = parent_compsolid_id;
            entry.child_solid_id = child_solid_id;
            entry.orientation = orientation;
        }
        self.compsolid_relations[parent_compsolid_id.index as usize]
            .solid_ref_ids
            .push(ref_id);
        append_unique_id(
            &mut self.solid_relations[child_solid_id.index as usize].parent_solid_ref_ids,
            ref_id,
        );
        ref_id
    }

    /// `AttachChildToCompound` (`cxx:2028-2040`).
    pub fn attach_child_to_compound(
        &mut self,
        parent_compound_id: CompoundId,
        child_node_id: NodeId,
        location: TopLocLocation,
        orientation: ParityOrientation,
    ) -> ChildRefId {
        let ref_id = self.append_child_ref();
        {
            let entry = &mut self.child_refs[ref_id.index as usize];
            entry.parent_compound_id = parent_compound_id;
            entry.child_node_id = child_node_id;
            entry.local_location = location;
            entry.orientation = orientation;
        }
        self.compound_relations[parent_compound_id.index as usize]
            .child_ref_ids
            .push(ref_id);
        if child_node_id.is_valid() {
            self.bind_compound_child_ref(child_node_id, ref_id);
        }
        ref_id
    }

    pub fn append_occurrence_ref(&mut self) -> OccurrenceRefId {
        let id = OccurrenceRefId::new(self.occurrence_refs.len() as u32);
        self.occurrence_refs.push(OccurrenceRef::default());
        id
    }

    pub fn occurrence_ref(&self, id: OccurrenceRefId) -> &OccurrenceRef {
        &self.occurrence_refs[id.index as usize]
    }

    pub fn product_relations(&self, id: ProductId) -> &ProductRelations {
        &self.product_relations[id.index as usize]
    }

    pub fn occurrence(&self, id: OccurrenceId) -> &OccurrenceDef {
        &self.occurrences[id.index as usize]
    }

    pub fn occurrence_mut(&mut self, id: OccurrenceId) -> &mut OccurrenceDef {
        &mut self.occurrences[id.index as usize]
    }

    /// `AttachOccurrenceToProduct` (`Storage.cxx:2051-2074`).
    pub fn attach_occurrence_to_product(
        &mut self,
        parent_product_id: ProductId,
        child_occurrence_id: OccurrenceId,
        location: TopLocLocation,
    ) -> OccurrenceRefId {
        let ref_id = self.append_occurrence_ref();
        {
            let entry = &mut self.occurrence_refs[ref_id.index as usize];
            entry.parent_product_id = parent_product_id;
            entry.child_occurrence_id = child_occurrence_id;
            entry.local_location = location;
        }
        self.product_relations[parent_product_id.index as usize]
            .occurrence_ref_ids
            .push(ref_id);
        if child_occurrence_id.is_valid_in(self.nb(NodeKind::Occurrence)) {
            append_unique_id(
                &mut self.occurrence_relations[child_occurrence_id.index as usize]
                    .parent_occurrence_ref_ids,
                ref_id,
            );
            let child_node = self.occurrence(child_occurrence_id).child_node_id;
            if child_node.is_valid() {
                self.bind_occurrence_child_ref(child_node, ref_id);
            }
        }
        ref_id
    }

    /// `AppendDocumentRoot` (`EditorView.cxx:1752-1776`).
    pub fn append_document_root(&mut self, product_id: ProductId) {
        if !product_id.is_valid_in(self.nb(NodeKind::Product)) {
            return;
        }
        if self.root_product_ids.iter().any(|p| *p == product_id) {
            return;
        }
        self.root_product_ids.push(product_id);
    }

    /// `TopoView::Products().ShapeRoot` (`TopoView.cxx:605-644`).
    pub fn product_shape_root(&self, product_id: ProductId) -> NodeId {
        if !product_id.is_valid_in(self.nb(NodeKind::Product)) {
            return NodeId::default();
        }
        for &ref_id in &self.product_relations(product_id).occurrence_ref_ids {
            let occ_id = self.occurrence_ref(ref_id).child_occurrence_id;
            if !occ_id.is_valid_in(self.nb(NodeKind::Occurrence)) {
                continue;
            }
            let child = self.occurrence(occ_id).child_node_id;
            if !child.is_valid() {
                continue;
            }
            // Skip assembly kinds (Product / Occurrence).
            if matches!(child.kind, NodeKind::Product | NodeKind::Occurrence) {
                continue;
            }
            if child.is_valid_in(self.nb(child.kind)) {
                return child;
            }
        }
        NodeId::default()
    }

    /// `ProductOps::Add(shapeRoot, placement)` without UID/lock (`EditorView.cxx:1705-1734`).
    pub fn add_product_for_shape_root(
        &mut self,
        shape_root: NodeId,
        placement: TopLocLocation,
    ) -> ProductId {
        if !shape_root.is_valid() || !shape_root.is_valid_in(self.nb(shape_root.kind)) {
            return ProductId::invalid();
        }
        if matches!(
            shape_root.kind,
            NodeKind::Product | NodeKind::Occurrence | NodeKind::CoEdge
        ) {
            return ProductId::invalid();
        }
        let product_id = self.append_product(ProductDef::default());
        let mut occ_def = OccurrenceDef::default();
        occ_def.child_node_id = shape_root;
        let occ_id = self.append_occurrence(occ_def);
        let _ = self.attach_occurrence_to_product(product_id, occ_id, placement);
        product_id
    }

}

pub(crate) fn erase_relation_id<T: PartialEq>(ids: &mut Vec<T>, id: T) -> bool {
    if let Some(pos) = ids.iter().position(|x| *x == id) {
        ids.remove(pos);
        true
    } else {
        false
    }
}
