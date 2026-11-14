//! `BRepGraph_ReverseIterator` — parent-side typed iterators via relation lists.
//!
//! Source: `BRepGraph_ReverseIterator.hxx`. Skips removed parents / refs, matching
//! forward Defs/Refs iterators.

use super::definition::{
    CoEdgeDef, CompSolidDef, CompoundDef, EdgeDef, FaceDef, OccurrenceDef, ProductDef, ShellDef,
    SolidDef, VertexDef, WireDef,
};
use super::graph::BRepGraph;
use super::node_id::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, NodeId, NodeKind, OccurrenceId, ProductId,
    ShellId, SolidId, TypedId, VertexId, WireId,
};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::refs_iterator::{CoEdgesOfWire, RefsVertexOfEdge};
use super::storage::Storage;

/// `DefTraits` (`hxx:49-172`).
pub trait DefTraits {
    type Id: Copy;
    type Def;
    fn get<'a>(storage: &'a Storage, id: Self::Id) -> &'a Self::Def;
    fn kind() -> NodeKind;
}

macro_rules! impl_def_traits {
    ($id:ty, $def:ty, $kind:expr, $field:ident) => {
        impl DefTraits for $id {
            type Id = $id;
            type Def = $def;
            fn get<'a>(storage: &'a Storage, id: Self::Id) -> &'a Self::Def {
                &storage.$field[id.index as usize]
            }
            fn kind() -> NodeKind {
                $kind
            }
        }
    };
}

impl_def_traits!(SolidId, SolidDef, NodeKind::Solid, solids);
impl_def_traits!(ShellId, ShellDef, NodeKind::Shell, shells);
impl_def_traits!(FaceId, FaceDef, NodeKind::Face, faces);
impl_def_traits!(WireId, WireDef, NodeKind::Wire, wires);
impl_def_traits!(EdgeId, EdgeDef, NodeKind::Edge, edges);
impl_def_traits!(VertexId, VertexDef, NodeKind::Vertex, vertices);
impl_def_traits!(CoEdgeId, CoEdgeDef, NodeKind::CoEdge, coedges);
impl_def_traits!(CompoundId, CompoundDef, NodeKind::Compound, compounds);
impl_def_traits!(CompSolidId, CompSolidDef, NodeKind::CompSolid, compsolids);
impl_def_traits!(ProductId, ProductDef, NodeKind::Product, products);
impl_def_traits!(OccurrenceId, OccurrenceDef, NodeKind::Occurrence, occurrences);

/// `ParentsOf` (`hxx:179-258`) — iterate parent id vector, skip removed.
pub struct ParentsOf<'a, Id: Copy + PartialEq + DefTraits<Id = Id>> {
    graph: &'a BRepGraph,
    parents: &'a [Id],
    nb_parents: u32,
    index: u32,
}

impl<'a, Id> ParentsOf<'a, Id>
where
    Id: Copy + PartialEq + DefTraits<Id = Id> + IntoNodeId,
{
    pub fn new(graph: &'a BRepGraph, parents: &'a [Id]) -> Self {
        let mut it = Self {
            graph,
            parents,
            nb_parents: graph.storage().nb(Id::kind()),
            index: 0,
        };
        it.skip_removed();
        it
    }

    pub fn from_index(graph: &'a BRepGraph, parents: &'a [Id], start_index: u32) -> Self {
        let mut it = Self {
            graph,
            parents,
            nb_parents: graph.storage().nb(Id::kind()),
            index: start_index,
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.parents.len()
    }

    pub fn next(&mut self) {
        self.index += 1;
        self.skip_removed();
    }

    pub fn current_id(&self) -> Id {
        self.parents[self.index as usize]
    }

    pub fn current(&self) -> Id {
        self.current_id()
    }

    pub fn definition(&self) -> &'a Id::Def {
        Id::get(self.graph.storage(), self.current_id())
    }

    pub fn index(&self) -> u32 {
        self.index
    }

    pub fn size(&self) -> usize {
        self.parents.len()
    }

    pub fn value(&self, index: usize) -> Id {
        self.parents[index]
    }

    fn skip_removed(&mut self) {
        while (self.index as usize) < self.parents.len() {
            let parent = self.parents[self.index as usize];
            if parent_valid(self.graph.storage(), parent, self.nb_parents) {
                return;
            }
            self.index += 1;
        }
    }
}

pub trait IntoNodeId: Copy {
    fn to_node(self) -> NodeId;
    fn is_valid_in_count(self, nb: u32) -> bool;
}

impl<const K: u8> IntoNodeId for TypedId<K> {
    fn to_node(self) -> NodeId {
        self.to_node_id()
    }
    fn is_valid_in_count(self, nb: u32) -> bool {
        self.is_valid_in(nb)
    }
}

pub trait KindOf: IntoNodeId {
    fn kind_of() -> NodeKind;
}

impl<const K: u8> KindOf for TypedId<K> {
    fn kind_of() -> NodeKind {
        Self::kind()
    }
}

fn parent_valid<Id: IntoNodeId>(storage: &Storage, id: Id, nb: u32) -> bool {
    id.is_valid_in_count(nb) && !storage.is_node_removed(id.to_node())
}

/// Edge -> unique parents via CoEdge list (`hxx:260-384`).
pub trait EdgeParentTraits {
    type ParentId: Copy + PartialEq + Default + IntoNodeId + DefTraits<Id = Self::ParentId>;
    fn parent_id_of(coedge: &CoEdgeDef) -> Self::ParentId;
    fn nb_parents(storage: &Storage) -> u32;
}

pub struct EdgeParentsOf<'a, T: EdgeParentTraits> {
    graph: &'a BRepGraph,
    edge: EdgeId,
    coedges: Option<&'a [CoEdgeId]>,
    current: T::ParentId,
    nb_parents: u32,
    index: u32,
    has_current: bool,
}

impl<'a, T: EdgeParentTraits> EdgeParentsOf<'a, T> {
    pub fn new(graph: &'a BRepGraph, edge: EdgeId) -> Self {
        let mut it = Self {
            graph,
            edge,
            coedges: None,
            current: T::ParentId::default(),
            nb_parents: 0,
            index: 0,
            has_current: false,
        };
        it.init();
        it.advance();
        it
    }

    pub fn from_index(graph: &'a BRepGraph, edge: EdgeId, start_index: u32) -> Self {
        let mut it = Self {
            graph,
            edge,
            coedges: None,
            current: T::ParentId::default(),
            nb_parents: 0,
            index: start_index,
            has_current: false,
        };
        it.init();
        it.advance();
        it
    }

    pub fn more(&self) -> bool {
        self.has_current
    }

    pub fn next(&mut self) {
        self.index += 1;
        self.advance();
    }

    pub fn current_id(&self) -> T::ParentId {
        self.current
    }

    pub fn current(&self) -> T::ParentId {
        self.current_id()
    }

    pub fn definition(&self) -> &'a <T::ParentId as DefTraits>::Def {
        T::ParentId::get(self.graph.storage(), self.current_id())
    }

    pub fn index(&self) -> u32 {
        self.index
    }

    fn init(&mut self) {
        let storage = self.graph.storage();
        if !self.edge.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(self.edge.to_node_id())
        {
            return;
        }
        self.nb_parents = T::nb_parents(storage);
        self.coedges = Some(storage.edge_relations(self.edge).coedge_ids.as_slice());
    }

    fn parent_at(&self, index: u32) -> T::ParentId {
        let Some(coedges) = self.coedges else {
            return T::ParentId::default();
        };
        if (index as usize) >= coedges.len() {
            return T::ParentId::default();
        }
        let storage = self.graph.storage();
        let coedge_id = coedges[index as usize];
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            return T::ParentId::default();
        }
        let parent = T::parent_id_of(storage.coedge(coedge_id));
        if !parent.is_valid_in_count(self.nb_parents) || storage.is_node_removed(parent.to_node()) {
            return T::ParentId::default();
        }
        parent
    }

    fn is_first_occurrence(&self, parent: T::ParentId, index: u32) -> bool {
        for i in 0..index {
            if self.parent_at(i) == parent {
                return false;
            }
        }
        true
    }

    fn advance(&mut self) {
        self.has_current = false;
        let Some(coedges) = self.coedges else {
            return;
        };
        while (self.index as usize) < coedges.len() {
            let parent = self.parent_at(self.index);
            if parent.is_valid_in_count(self.nb_parents)
                && self.is_first_occurrence(parent, self.index)
            {
                // `hxx:367` — also requires IsValid() without count; TypedId::is_valid.
                if parent.to_node().is_valid() {
                    self.current = parent;
                    self.has_current = true;
                    return;
                }
            }
            self.index += 1;
        }
    }
}

/// `ParentRef` (`hxx:388-393`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ParentRef<ParentId, RefId> {
    pub parent_id: ParentId,
    pub ref_id: RefId,
}

/// Lookup (parent, ref) pairs (`hxx:400-485`).
pub trait LookupParentRefTraits {
    type ParentId: Copy + Default + IntoNodeId + KindOf;
    type ChildId: Copy;
    type RefId: Copy + Default;
    fn find_ref(graph: &BRepGraph, parent: Self::ParentId, child: Self::ChildId) -> Self::RefId;
    fn nb_refs(storage: &Storage) -> u32;
    fn ref_valid(storage: &Storage, ref_id: Self::RefId, nb: u32) -> bool;
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool;
}

pub struct LookupParentRefsOf<'a, T: LookupParentRefTraits> {
    graph: &'a BRepGraph,
    parents: &'a [T::ParentId],
    child: T::ChildId,
    current: ParentRef<T::ParentId, T::RefId>,
    nb_parents: u32,
    nb_refs: u32,
    index: u32,
    has_current: bool,
}

impl<'a, T: LookupParentRefTraits> LookupParentRefsOf<'a, T> {
    pub fn new(graph: &'a BRepGraph, parents: &'a [T::ParentId], child: T::ChildId) -> Self {
        let mut it = Self {
            graph,
            parents,
            child,
            current: ParentRef {
                parent_id: T::ParentId::default(),
                ref_id: T::RefId::default(),
            },
            nb_parents: graph.storage().nb(T::ParentId::kind_of()),
            nb_refs: T::nb_refs(graph.storage()),
            index: 0,
            has_current: false,
        };
        it.advance();
        it
    }

    pub fn more(&self) -> bool {
        self.has_current
    }

    pub fn next(&mut self) {
        self.index += 1;
        self.advance();
    }

    pub fn current(&self) -> ParentRef<T::ParentId, T::RefId> {
        self.current
    }

    pub fn current_parent_id(&self) -> T::ParentId {
        self.current.parent_id
    }

    pub fn current_ref_id(&self) -> T::RefId {
        self.current.ref_id
    }

    pub fn index(&self) -> u32 {
        self.index
    }

    fn advance(&mut self) {
        self.has_current = false;
        while (self.index as usize) < self.parents.len() {
            let parent = self.parents[self.index as usize];
            if parent_valid(self.graph.storage(), parent, self.nb_parents) {
                let ref_id = T::find_ref(self.graph, parent, self.child);
                if T::ref_valid(self.graph.storage(), ref_id, self.nb_refs)
                    && !T::ref_removed(self.graph.storage(), ref_id)
                {
                    self.current = ParentRef {
                        parent_id: parent,
                        ref_id,
                    };
                    self.has_current = true;
                    return;
                }
            }
            self.index += 1;
        }
    }
}

/// Resolve parent ids from a ref-id vector (`hxx:487-574`).
pub trait IdsOfRefsTraits {
    type Id: Copy + Default + IntoNodeId + DefTraits<Id = Self::Id>;
    type RefId: Copy + Default;
    fn id_of(graph: &BRepGraph, ref_id: Self::RefId) -> Self::Id;
    fn nb_refs(storage: &Storage) -> u32;
    fn ref_valid(storage: &Storage, ref_id: Self::RefId, nb: u32) -> bool;
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool;
}

pub struct IdsOfRefs<'a, T: IdsOfRefsTraits> {
    graph: &'a BRepGraph,
    refs: &'a [T::RefId],
    current: T::Id,
    current_ref: T::RefId,
    nb_refs: u32,
    nb_ids: u32,
    index: u32,
    has_current: bool,
}

impl<'a, T: IdsOfRefsTraits> IdsOfRefs<'a, T> {
    pub fn new(graph: &'a BRepGraph, refs: &'a [T::RefId]) -> Self {
        let mut it = Self {
            graph,
            refs,
            current: T::Id::default(),
            current_ref: T::RefId::default(),
            nb_refs: T::nb_refs(graph.storage()),
            nb_ids: graph.storage().nb(T::Id::kind()),
            index: 0,
            has_current: false,
        };
        it.advance();
        it
    }

    pub fn from_index(graph: &'a BRepGraph, refs: &'a [T::RefId], start_index: u32) -> Self {
        let mut it = Self {
            graph,
            refs,
            current: T::Id::default(),
            current_ref: T::RefId::default(),
            nb_refs: T::nb_refs(graph.storage()),
            nb_ids: graph.storage().nb(T::Id::kind()),
            index: start_index,
            has_current: false,
        };
        it.advance();
        it
    }

    pub fn more(&self) -> bool {
        self.has_current
    }

    pub fn next(&mut self) {
        self.index += 1;
        self.advance();
    }

    pub fn current_id(&self) -> T::Id {
        self.current
    }

    pub fn current_parent_id(&self) -> T::Id {
        self.current_id()
    }

    pub fn current_ref_id(&self) -> T::RefId {
        self.current_ref
    }

    pub fn current(&self) -> T::Id {
        self.current_id()
    }

    pub fn definition(&self) -> &'a <T::Id as DefTraits>::Def {
        T::Id::get(self.graph.storage(), self.current_id())
    }

    pub fn index(&self) -> u32 {
        self.index
    }

    fn advance(&mut self) {
        self.has_current = false;
        while (self.index as usize) < self.refs.len() {
            let ref_id = self.refs[self.index as usize];
            if T::ref_valid(self.graph.storage(), ref_id, self.nb_refs)
                && !T::ref_removed(self.graph.storage(), ref_id)
            {
                let id = T::id_of(self.graph, ref_id);
                if id.is_valid_in_count(self.nb_ids) && !self.graph.storage().is_node_removed(id.to_node())
                {
                    self.current = id;
                    self.current_ref = ref_id;
                    self.has_current = true;
                    return;
                }
            }
            self.index += 1;
        }
    }
}

// --- Traits used by aliases (`hxx:576-723`) ---

pub struct WireFromEdgeCoEdgeTraits;
impl EdgeParentTraits for WireFromEdgeCoEdgeTraits {
    type ParentId = WireId;
    fn parent_id_of(coedge: &CoEdgeDef) -> Self::ParentId {
        coedge.parent_wire_id
    }
    fn nb_parents(storage: &Storage) -> u32 {
        storage.nb(NodeKind::Wire)
    }
}

pub struct FaceFromEdgeCoEdgeTraits;
impl EdgeParentTraits for FaceFromEdgeCoEdgeTraits {
    type ParentId = FaceId;
    fn parent_id_of(coedge: &CoEdgeDef) -> Self::ParentId {
        coedge.face_id
    }
    fn nb_parents(storage: &Storage) -> u32 {
        storage.nb(NodeKind::Face)
    }
}

pub struct WireOfCoEdgeUsageTraits;
impl LookupParentRefTraits for WireOfCoEdgeUsageTraits {
    type ParentId = WireId;
    type ChildId = CoEdgeId;
    type RefId = CoEdgeId;

    fn find_ref(graph: &BRepGraph, parent: Self::ParentId, child: Self::ChildId) -> Self::RefId {
        let mut it = CoEdgesOfWire::new(graph, parent);
        while it.more() {
            if it.current_id() == child {
                return it.current_id();
            }
            it.next();
        }
        CoEdgeId::invalid()
    }

    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb(NodeKind::CoEdge)
    }

    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }

    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_node_removed(ref_id.to_node_id())
    }
}

pub struct EdgeOfVertexRefTraits;
impl LookupParentRefTraits for EdgeOfVertexRefTraits {
    type ParentId = EdgeId;
    type ChildId = VertexId;
    type RefId = VertexRefId;

    fn find_ref(graph: &BRepGraph, parent: Self::ParentId, child: Self::ChildId) -> Self::RefId {
        let mut it = RefsVertexOfEdge::new(graph, parent);
        while it.more() {
            if graph.refs().gen().child_node(it.current_id().to_ref_id()) == child.to_node_id() {
                return it.current_id();
            }
            it.next();
        }
        VertexRefId::invalid()
    }

    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_vertex_refs()
    }

    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }

    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
}

pub struct FaceFromWireRefTraits;
impl IdsOfRefsTraits for FaceFromWireRefTraits {
    type Id = FaceId;
    type RefId = WireRefId;
    fn id_of(graph: &BRepGraph, ref_id: Self::RefId) -> Self::Id {
        graph.storage().wire_ref(ref_id).parent_face_id
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_wire_refs()
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
}

pub struct ShellFromFaceRefTraits;
impl IdsOfRefsTraits for ShellFromFaceRefTraits {
    type Id = ShellId;
    type RefId = FaceRefId;
    fn id_of(graph: &BRepGraph, ref_id: Self::RefId) -> Self::Id {
        graph.storage().face_ref(ref_id).parent_shell_id
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_face_refs()
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
}

pub struct SolidFromShellRefTraits;
impl IdsOfRefsTraits for SolidFromShellRefTraits {
    type Id = SolidId;
    type RefId = ShellRefId;
    fn id_of(graph: &BRepGraph, ref_id: Self::RefId) -> Self::Id {
        graph.storage().shell_ref(ref_id).parent_solid_id
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_shell_refs()
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
}

pub struct CompSolidFromSolidRefTraits;
impl IdsOfRefsTraits for CompSolidFromSolidRefTraits {
    type Id = CompSolidId;
    type RefId = SolidRefId;
    fn id_of(graph: &BRepGraph, ref_id: Self::RefId) -> Self::Id {
        graph.storage().solid_ref(ref_id).parent_compsolid_id
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_solid_refs()
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
}

pub struct CompoundFromChildRefTraits;
impl IdsOfRefsTraits for CompoundFromChildRefTraits {
    type Id = CompoundId;
    type RefId = ChildRefId;
    fn id_of(graph: &BRepGraph, ref_id: Self::RefId) -> Self::Id {
        graph.storage().child_ref(ref_id).parent_compound_id
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_child_refs()
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
}

pub struct OccurrenceFromOccurrenceRefTraits;
impl IdsOfRefsTraits for OccurrenceFromOccurrenceRefTraits {
    type Id = OccurrenceId;
    type RefId = OccurrenceRefId;
    fn id_of(graph: &BRepGraph, ref_id: Self::RefId) -> Self::Id {
        graph.storage().occurrence_ref(ref_id).child_occurrence_id
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_occurrence_refs()
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
}

pub struct ProductFromOccurrenceRefTraits;
impl IdsOfRefsTraits for ProductFromOccurrenceRefTraits {
    type Id = ProductId;
    type RefId = OccurrenceRefId;
    fn id_of(graph: &BRepGraph, ref_id: Self::RefId) -> Self::Id {
        graph.storage().occurrence_ref(ref_id).parent_product_id
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_occurrence_refs()
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
}

// --- Aliases (`hxx:727-833`) ---

pub type EdgesOfVertex<'a> = ParentsOf<'a, EdgeId>;
pub type CoEdgesOfEdge<'a> = ParentsOf<'a, CoEdgeId>;

/// `BRepGraph_WiresOfEdge` (`hxx:736-742`).
pub type WiresOfEdge<'a> = EdgeParentsOf<'a, WireFromEdgeCoEdgeTraits>;
/// `BRepGraph_FacesOfEdge` (`hxx:750-756`).
pub type FacesOfEdge<'a> = EdgeParentsOf<'a, FaceFromEdgeCoEdgeTraits>;

pub type CompoundsOfVertex<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type CompoundsOfEdge<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type CompoundsOfCoEdge<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type FacesOfWire<'a> = IdsOfRefs<'a, FaceFromWireRefTraits>;
pub type CompoundsOfWire<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type ShellsOfFace<'a> = IdsOfRefs<'a, ShellFromFaceRefTraits>;
pub type CompoundsOfFace<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type SolidsOfShell<'a> = IdsOfRefs<'a, SolidFromShellRefTraits>;
pub type CompoundsOfShell<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type CompSolidsOfSolid<'a> = IdsOfRefs<'a, CompSolidFromSolidRefTraits>;
pub type CompoundsOfSolid<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type CompoundsOfCompSolid<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type CompoundsOfCompound<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type CompoundsOfChild<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type OccurrencesOfProduct<'a> = IdsOfRefs<'a, OccurrenceFromOccurrenceRefTraits>;
pub type OccurrencesOfChild<'a> = IdsOfRefs<'a, OccurrenceFromOccurrenceRefTraits>;
pub type ProductsOfOccurrence<'a> = IdsOfRefs<'a, ProductFromOccurrenceRefTraits>;

pub type RefsFacesOfWire<'a> = IdsOfRefs<'a, FaceFromWireRefTraits>;
pub type RefsShellsOfFace<'a> = IdsOfRefs<'a, ShellFromFaceRefTraits>;
pub type RefsSolidsOfShell<'a> = IdsOfRefs<'a, SolidFromShellRefTraits>;
pub type RefsWiresOfCoEdge<'a> = LookupParentRefsOf<'a, WireOfCoEdgeUsageTraits>;
pub type RefsEdgesOfVertex<'a> = LookupParentRefsOf<'a, EdgeOfVertexRefTraits>;
pub type RefsCompSolidsOfSolid<'a> = IdsOfRefs<'a, CompSolidFromSolidRefTraits>;
pub type RefsCompoundsOfChild<'a> = IdsOfRefs<'a, CompoundFromChildRefTraits>;
pub type RefsProductsOfOccurrence<'a> = IdsOfRefs<'a, ProductFromOccurrenceRefTraits>;
