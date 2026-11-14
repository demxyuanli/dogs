//! `BRepGraphInc_Storage` — central entity-table container.
//!
//! Source: `BRepGraphInc_Storage.hxx` / `.cxx`. Soft-remove / UID / Attach*
//! live here; Attach*/wire/product in `attach.rs`; Append* in `append.rs`;
//! UID/counts/soft-remove in `uid_counts.rs`. Detach*/Rebind* in
//! `storage_detach_rebind.rs`; Bind*Rep in `storage_reps.rs`; reverse indexes
//! in `reverse_maps.rs`; BindOriginal / definition-shape maps in
//! `storage_original.rs`.

use std::collections::{HashMap, HashSet};

use crate::shape::TopoShape;
use crate::topo_tools::ShapeMapKey;

use super::definition::{
    CoEdgeDef, CompSolidDef, CompoundDef, EdgeDef, FaceDef, OccurrenceDef, ProductDef, ShellDef,
    SolidDef, VertexDef, WireDef,
};
use super::item_id::ItemId;
use super::node_id::{NodeId, NODE_KIND_COUNT};
use super::ref_id::{ChildRefId, OccurrenceRefId, RefId};
use super::reference::{
    ChildRef, FaceRef, OccurrenceRef, ShellRef, SolidRef, VertexRef, WireRef,
};
use super::relations::{
    CompSolidRelations, CompoundRelations, EdgeRelations, FaceRelations, OccurrenceRelations,
    ProductRelations, ShellRelations, SolidRelations, VertexRelations, WireRelations,
};
use super::representation::{
    CoEdgeCurve2DRep, CoEdgePolygon2DRep, CoEdgePolygonOnTriRep, EdgeCurve3DRep, EdgePolygon3DRep,
    FaceSurfaceRep, FaceTriangulationRep,
};
use super::soft_remove::SoftRemoveState;
use super::uid::Uid;
use super::ProductId;


mod append;
mod attach;
mod uid_counts;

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
}

pub(crate) fn erase_relation_id<T: PartialEq>(ids: &mut Vec<T>, id: T) -> bool {
    if let Some(pos) = ids.iter().position(|x| *x == id) {
        ids.remove(pos);
        true
    } else {
        false
    }
}
