//! `BRepGraph` / `BRepGraphInc` — topology-geometry incidence graph over TopoDS.
//!
//! Source: `ModelingData/TKBRep/BRepGraph/` and `BRepGraphInc/` (OCCT 8.0.1).
//!
//! # Parity chain (dogs)
//!
//! OCCT GTest `BRepGraph_Build_Test` (`TKBRep/GTests/BRepGraph_Build_Test.cxx`)
//! is the authoritative count gate after `Shapes().Add` / `Populate::Perform`:
//!
//! ```text
//! TopExp::MapShapes(S, Kind).Extent() == graph.Topo().Kind().Nb()
//! ```
//!
//! for Solid / Shell / Face / Wire / Edge / Vertex.
//!
//! Dogs harness: `occt-topo` example `brep_graph_roundtrip` loads `data/*.step`,
//! runs Populate, compares those counts, then Reconstructs the root and
//! re-checks the same unique counts on the rebuilt TopoShape.
//!
//! # Port status
//!
//! - Ported: NodeId / UID / RefId / RepId, definition / reference / relation
//!   structs, EdgeCurve3DRep / FaceSurfaceRep / EdgePolygon3DRep /
//!   FaceTriangulationRep / CoEdge polygon reps, Storage Append* + Attach* +
//!   CreateCoEdgeUse, BRepGraph facade, Populate FullHierarchy with refs /
//!   coedges / curve+surface+mesh uses, Reconstruct Node with MakeEdge/MakeFace
//!   geometry when curve/surface reps are present.
mod boundary_builder;
mod cache;
mod cache_derived;
mod cache_iterator;
mod cache_mesh;
mod cache_registry;
mod cascade;
mod child_explorer;
mod compact;
mod compact_finish;
mod compact_rebuild;
mod copy;
mod copy_ensure;
mod copy_remap;
mod deduplicate;
mod data;
mod definition;
mod defs_iterator;
mod deferred_scope;
mod derived_relations;
mod derived_state;
mod editor;
mod editor_add;
mod editor_cleanup;
mod editor_mut_setters;
mod editor_refs;
mod editor_remove;
mod editor_reverse;
mod editor_setters;
mod editor_split;
mod graph;
mod helpers;
mod item_id;
mod iterator;
mod layer;
mod layer_deferred;
mod layer_history;
mod layer_iterator;
mod layer_lock;
mod layer_parametric;
mod layer_registry;
mod layer_topo_supplement;
mod mesh_view;
mod mut_guard;
mod node_id;
mod parallel_policy;
mod parent_explorer;
mod parity_orientation;
mod populate;
mod reconstruct;
mod ref_id;
mod reference;
mod refs_iterator;
mod refs_view;
mod related_iterator;
mod relations;
mod rep_id;
mod representation;
mod reverse_iterator;
mod reverse_maps;
mod shapes_view;
mod soft_remove;
mod storage;
mod storage_detach_rebind;
mod storage_original;
mod storage_reps;
mod supplement_editor;
mod supplement_iterator;
mod transform;
pub mod tool;
mod topo_view;
mod uid;
mod uids_view;
mod usage_path;
mod validate;
mod version_stamp;
mod wire_order;

pub use cache::{
    Cache, CacheId, ItemEntry as CacheItemEntry, NodeEntry as CacheNodeEntry,
    RefEntry as CacheRefEntry, CACHE_DERIVED_STATE_ID, CACHE_MESH_ID,
};
pub use cache_derived::CacheDerivedState;
pub use cache_iterator::CacheIterator;
pub use cache_mesh::{
    CacheMesh, CoEdgeMeshEntry, DirtySet, EdgeMeshEntry, EntryStamp, FaceMeshEntry, MeshDriver,
    NodeEntry, SlotId, SlotState, DEFAULT_DISPLAY_SLOT,
};
pub use cache_registry::CacheRegistry;
pub use child_explorer::{
    collect_descendants, collect_direct_children, ChildExplorer, ChildExplorerConfig,
    ChildLinkKind, ChildTraversalMode,
};
pub use compact::{
    perform as compact_perform, perform_with as compact_perform_with, CompactCachePolicy,
    CompactOptions, CompactResult,
};
pub use copy::{copy_node, perform as copy_perform, CachePolicy, GeomPolicy, MeshPolicy};
pub use copy_remap::{CopyMode, CopyRemap, MappingKind};
pub use deduplicate::{
    perform as deduplicate_perform, perform_with as deduplicate_perform_with,
    Options as DeduplicateOptions, Result as DeduplicateResult,
};
pub use deferred_scope::DeferredScope;
pub use definition::*;
pub use defs_iterator::{
    DefsChildOfCompound, DefsCoEdgeOfWire, DefsEdgeOfWire, DefsFaceOfShell,
    DefsOccurrenceOfProduct, DefsShellOfSolid, DefsSolidOfCompSolid, DefsVertexOfEdge,
    DefsWireOfFace,
};
pub use derived_state::{
    coedge_same_parameter, coedge_same_range, compute_edge_properties, edge_geom_status,
    edge_is_closed, edge_is_degenerated, edge_nb_faces, edge_same_range_and_parameter,
    shell_closure_status, shell_is_closed, wire_is_closed, EdgeGeomStatus, ShellClosureStatus,
};
pub use editor::{BoundaryIssue, EditorGen, EditorView};
pub use editor_add::CompoundOps;
pub use editor_remove::CompSolidOps;
pub use editor_refs::{OccurrenceOps, ReplaceEdgeStatus, ShellOps, SolidOps, WireOps};
pub use editor_setters::{CoEdgeOps, EdgeOps, FaceOps, VertexOps};
pub use graph::{AddResult, AddStatus, BRepGraph, BuildStatus, ShapesAddOptions};
pub use item_id::{ItemDomain, ItemId};
pub use iterator::{
    CoEdgeIterator, CoEdgeTraits, CompSolidIterator, CompSolidTraits, CompoundIterator,
    CompoundTraits, EdgeIterator, EdgeTraits, FaceIterator, FaceTraits, FullCoEdgeIterator,
    FullCompSolidIterator, FullCompoundIterator, FullEdgeIterator, FullFaceIterator,
    FullOccurrenceIterator, FullProductIterator, FullShellIterator, FullSolidIterator,
    FullVertexIterator, FullWireIterator, GraphIterator, NodeTraits, OccurrenceIterator,
    OccurrenceTraits, ProductIterator, ProductTraits, RootProductIterator, ShellIterator,
    ShellTraits, SolidIterator, SolidTraits, VertexIterator, VertexTraits, WireIterator,
    WireTraits,
};
pub use layer::{
    kind_bit, ref_kind_bit, Layer, LayerId, LayerRevision, LAYER_HISTORY_GUID, LAYER_LOCK_ID,
    LAYER_TOPO_SUPPLEMENT_ID,
};
pub use layer_deferred::{
    DeferredEntry, DeferredRepresentation, DeferredRepresentationKind, LayerDeferred,
    LAYER_DEFERRED_ID, MAX_DEFERRED_REPRESENTATIONS_PER_ITEM,
};
pub use layer_history::{
    HistoryEvent, HistoryKind, LayerHistory, ShapeHistorySource, LAYER_HISTORY_ID,
    LAYER_HISTORY_NAME,
};
pub use layer_iterator::LayerIterator;
pub use layer_lock::{LayerLock, OwnerId, ScopedOwnerEdit};
pub use layer_parametric::{
    generation_mask, has_generation_flag, mesh_quality_value, GenerationFlag, LayerParametric,
    LayerParametricState, MeshQuality, ParametricAddResult, DEFAULT_GENERATION_FLAGS,
    INVALID_INSTANCE,
};
pub use layer_registry::LayerRegistry;
pub use layer_topo_supplement::{AttachmentKind, LayerTopoSupplement, SupplementEntry};
pub use mesh_view::{
    EffectiveView, MeshView, MeshViewMut, PersistentCoEdgeOps, PersistentView,
};
pub use supplement_editor::SupplementEditor;
pub use supplement_iterator::SupplementIterator;
pub use mut_guard::{NodeMutGuard, RefMutGuard};
pub use node_id::*;
pub use parallel_policy::{ParallelPolicy, ParallelWorkload};
pub use parent_explorer::{
    collect_ancestors, collect_direct_parents, ParentExplorer, ParentExplorerConfig,
    ParentLinkKind, ParentTraversalMode,
};
pub use parity_orientation::ParityOrientation;
pub use populate::{populate_append, populate_append_flattened, populate_perform};
pub use reconstruct::{reconstruct_node, reconstruct_root, ReconstructCache};
pub use ref_id::*;
pub use reference::*;
pub use related_iterator::{RelatedIterator, RelationKind};
pub use relations::*;
pub use rep_id::*;
pub use representation::*;
pub use refs_iterator::{
    ChildRefIterator, CoEdgesOfWire, FaceRefIterator, FullChildRefIterator, FullFaceRefIterator,
    FullOccurrenceRefIterator, FullShellRefIterator, FullSolidRefIterator, FullVertexRefIterator,
    FullWireRefIterator, OccurrenceRefIterator, RefIterator, RefsChildOfCompound,
    RefsFaceOfShell, RefsOccurrenceOfProduct, RefsOfParent, RefsShellOfSolid,
    RefsSolidOfCompSolid, RefsVertexOfEdge, RefsWireOfFace, ShellRefIterator, SolidRefIterator,
    VertexRefIterator, WireRefIterator,
};
pub use refs_view::RefsView;
pub use reverse_iterator::{
    CoEdgesOfEdge, CompSolidsOfSolid, CompoundsOfChild, CompoundsOfCoEdge, CompoundsOfCompSolid,
    CompoundsOfCompound, CompoundsOfEdge, CompoundsOfFace, CompoundsOfShell, CompoundsOfSolid,
    CompoundsOfVertex, CompoundsOfWire, EdgesOfVertex, FacesOfEdge, FacesOfWire, IdsOfRefs,
    LookupParentRefsOf, OccurrencesOfChild, OccurrencesOfProduct, ParentRef, ParentsOf,
    ProductsOfOccurrence, RefsCompSolidsOfSolid, RefsCompoundsOfChild, RefsEdgesOfVertex,
    RefsFacesOfWire, RefsProductsOfOccurrence, RefsShellsOfFace, RefsSolidsOfShell,
    RefsWiresOfCoEdge, ShellsOfFace, SolidsOfShell, WiresOfEdge,
};
pub use storage::Storage;
pub use tool::{
    CoEdgeUsage, CurveOnSurfaceQuery, FaceUsage, ShellUsage, TransformedCurveQuery,
    TransformedSurfaceQuery, VertexUsage, WireUsage,
};
pub use topo_view::TopoView;
pub use transform::{
    move_child_ref, move_occurrence_ref, perform as transform_perform,
    perform_inplace as transform_perform_inplace, transform_node,
};
pub use uid::{ItemUid, ItemUidDomain, RefUid, Uid};
pub use uids_view::UidsView;
pub use usage_path::{UsagePath, UsagePathStep};
pub use validate::{
    validate_perform, validate_perform_with, ValidateIssue, ValidateMode, ValidateOptions,
    ValidateResult, ValidateSeverity,
};
pub use version_stamp::{VersionStamp, VersionStampDomain};
pub use wire_order::WireCoEdgeOrderStatus;
