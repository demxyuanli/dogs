//! `BRepGraph_RefsIterator` — single-level typed iterators over active child RefIds.
//!
//! Source: `BRepGraph_RefsIterator.hxx`. Skips removed refs, invalid targets, and
//! refs pointing to removed child definitions.

use super::graph::BRepGraph;
use super::node_id::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, NodeId, NodeKind, OccurrenceId, ProductId,
    ShellId, SolidId, WireId,
};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};
use super::reference::{
    ChildRef, FaceRef, OccurrenceRef, ShellRef, SolidRef, VertexRef, WireRef,
};
use super::storage::Storage;

/// `Detail::RefTraits` (`hxx:34-126`).
pub trait RefTraits {
    type RefId: Copy + PartialOrd + Ord;
    type Ref;

    fn count(storage: &Storage) -> u32;
    fn get<'a>(storage: &'a Storage, id: Self::RefId) -> &'a Self::Ref;
    fn to_id(index: u32) -> Self::RefId;
    fn index(id: Self::RefId) -> u32;
    fn is_removed(storage: &Storage, id: Self::RefId) -> bool;
}

pub struct ShellRefTraits;
impl RefTraits for ShellRefTraits {
    type RefId = ShellRefId;
    type Ref = ShellRef;
    fn count(storage: &Storage) -> u32 {
        storage.nb_shell_refs()
    }
    fn get<'a>(storage: &'a Storage, id: Self::RefId) -> &'a Self::Ref {
        storage.shell_ref(id)
    }
    fn to_id(index: u32) -> Self::RefId {
        ShellRefId::new(index)
    }
    fn index(id: Self::RefId) -> u32 {
        id.index
    }
    fn is_removed(storage: &Storage, id: Self::RefId) -> bool {
        storage.is_ref_removed(id.to_ref_id())
    }
}

pub struct FaceRefTraits;
impl RefTraits for FaceRefTraits {
    type RefId = FaceRefId;
    type Ref = FaceRef;
    fn count(storage: &Storage) -> u32 {
        storage.nb_face_refs()
    }
    fn get<'a>(storage: &'a Storage, id: Self::RefId) -> &'a Self::Ref {
        storage.face_ref(id)
    }
    fn to_id(index: u32) -> Self::RefId {
        FaceRefId::new(index)
    }
    fn index(id: Self::RefId) -> u32 {
        id.index
    }
    fn is_removed(storage: &Storage, id: Self::RefId) -> bool {
        storage.is_ref_removed(id.to_ref_id())
    }
}

pub struct WireRefTraits;
impl RefTraits for WireRefTraits {
    type RefId = WireRefId;
    type Ref = WireRef;
    fn count(storage: &Storage) -> u32 {
        storage.nb_wire_refs()
    }
    fn get<'a>(storage: &'a Storage, id: Self::RefId) -> &'a Self::Ref {
        storage.wire_ref(id)
    }
    fn to_id(index: u32) -> Self::RefId {
        WireRefId::new(index)
    }
    fn index(id: Self::RefId) -> u32 {
        id.index
    }
    fn is_removed(storage: &Storage, id: Self::RefId) -> bool {
        storage.is_ref_removed(id.to_ref_id())
    }
}

pub struct VertexRefTraits;
impl RefTraits for VertexRefTraits {
    type RefId = VertexRefId;
    type Ref = VertexRef;
    fn count(storage: &Storage) -> u32 {
        storage.nb_vertex_refs()
    }
    fn get<'a>(storage: &'a Storage, id: Self::RefId) -> &'a Self::Ref {
        storage.vertex_ref(id)
    }
    fn to_id(index: u32) -> Self::RefId {
        VertexRefId::new(index)
    }
    fn index(id: Self::RefId) -> u32 {
        id.index
    }
    fn is_removed(storage: &Storage, id: Self::RefId) -> bool {
        storage.is_ref_removed(id.to_ref_id())
    }
}

pub struct SolidRefTraits;
impl RefTraits for SolidRefTraits {
    type RefId = SolidRefId;
    type Ref = SolidRef;
    fn count(storage: &Storage) -> u32 {
        storage.nb_solid_refs()
    }
    fn get<'a>(storage: &'a Storage, id: Self::RefId) -> &'a Self::Ref {
        storage.solid_ref(id)
    }
    fn to_id(index: u32) -> Self::RefId {
        SolidRefId::new(index)
    }
    fn index(id: Self::RefId) -> u32 {
        id.index
    }
    fn is_removed(storage: &Storage, id: Self::RefId) -> bool {
        storage.is_ref_removed(id.to_ref_id())
    }
}

pub struct ChildRefTraits;
impl RefTraits for ChildRefTraits {
    type RefId = ChildRefId;
    type Ref = ChildRef;
    fn count(storage: &Storage) -> u32 {
        storage.nb_child_refs()
    }
    fn get<'a>(storage: &'a Storage, id: Self::RefId) -> &'a Self::Ref {
        storage.child_ref(id)
    }
    fn to_id(index: u32) -> Self::RefId {
        ChildRefId::new(index)
    }
    fn index(id: Self::RefId) -> u32 {
        id.index
    }
    fn is_removed(storage: &Storage, id: Self::RefId) -> bool {
        storage.is_ref_removed(id.to_ref_id())
    }
}

pub struct OccurrenceRefTraits;
impl RefTraits for OccurrenceRefTraits {
    type RefId = OccurrenceRefId;
    type Ref = OccurrenceRef;
    fn count(storage: &Storage) -> u32 {
        storage.nb_occurrence_refs()
    }
    fn get<'a>(storage: &'a Storage, id: Self::RefId) -> &'a Self::Ref {
        storage.occurrence_ref(id)
    }
    fn to_id(index: u32) -> Self::RefId {
        OccurrenceRefId::new(index)
    }
    fn index(id: Self::RefId) -> u32 {
        id.index
    }
    fn is_removed(storage: &Storage, id: Self::RefId) -> bool {
        storage.is_ref_removed(id.to_ref_id())
    }
}

/// `RefIterator` (`hxx:129-189`).
pub struct RefIterator<'a, T: RefTraits, const FULL_TRAVERSE: bool> {
    graph: &'a BRepGraph,
    current: T::RefId,
    length: T::RefId,
}

impl<'a, T: RefTraits, const FULL_TRAVERSE: bool> RefIterator<'a, T, FULL_TRAVERSE> {
    pub fn new(graph: &'a BRepGraph) -> Self {
        let mut it = Self {
            graph,
            current: T::to_id(0),
            length: T::to_id(T::count(graph.storage())),
        };
        it.skip_removed();
        it
    }

    pub fn from_start(graph: &'a BRepGraph, start: T::RefId) -> Self {
        let mut current = start;
        if current < T::to_id(0) {
            current = T::to_id(0);
        }
        let mut it = Self {
            graph,
            current,
            length: T::to_id(T::count(graph.storage())),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        self.current < self.length
    }

    pub fn next(&mut self) {
        self.current = T::to_id(T::index(self.current).wrapping_add(1));
        self.skip_removed();
    }

    pub fn current(&self) -> &'a T::Ref {
        T::get(self.graph.storage(), self.current)
    }

    pub fn current_id(&self) -> T::RefId {
        self.current
    }

    fn skip_removed(&mut self) {
        if FULL_TRAVERSE {
            return;
        }
        while self.current < self.length && T::is_removed(self.graph.storage(), self.current) {
            self.current = T::to_id(T::index(self.current).wrapping_add(1));
        }
    }
}

pub type ShellRefIterator<'a> = RefIterator<'a, ShellRefTraits, false>;
pub type FaceRefIterator<'a> = RefIterator<'a, FaceRefTraits, false>;
pub type WireRefIterator<'a> = RefIterator<'a, WireRefTraits, false>;
pub type VertexRefIterator<'a> = RefIterator<'a, VertexRefTraits, false>;
pub type SolidRefIterator<'a> = RefIterator<'a, SolidRefTraits, false>;
pub type ChildRefIterator<'a> = RefIterator<'a, ChildRefTraits, false>;
pub type OccurrenceRefIterator<'a> = RefIterator<'a, OccurrenceRefTraits, false>;

pub type FullShellRefIterator<'a> = RefIterator<'a, ShellRefTraits, true>;
pub type FullFaceRefIterator<'a> = RefIterator<'a, FaceRefTraits, true>;
pub type FullWireRefIterator<'a> = RefIterator<'a, WireRefTraits, true>;
pub type FullVertexRefIterator<'a> = RefIterator<'a, VertexRefTraits, true>;
pub type FullSolidRefIterator<'a> = RefIterator<'a, SolidRefTraits, true>;
pub type FullChildRefIterator<'a> = RefIterator<'a, ChildRefTraits, true>;
pub type FullOccurrenceRefIterator<'a> = RefIterator<'a, OccurrenceRefTraits, true>;

/// Parent -> child RefIds traits (`hxx:191-386`).
pub trait RefsOfParentTraits {
    type ParentId: Copy;
    type RefId: Copy + Default;
    type ChildId: Copy;
    const IS_DIRECT: bool;
    const CHILD_IS_NODE: bool = false;

    fn is_parent_valid(graph: &BRepGraph, parent: Self::ParentId) -> bool;
    fn ref_ids<'a>(graph: &'a BRepGraph, parent: Self::ParentId) -> &'a [Self::RefId];
    fn nb_refs(storage: &Storage) -> u32;
    fn nb_children(storage: &Storage) -> u32;
    fn ref_valid(storage: &Storage, ref_id: Self::RefId, nb: u32) -> bool;
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool;
    fn child_from_ref(graph: &BRepGraph, ref_id: Self::RefId) -> Self::ChildId;
    fn child_ok(storage: &Storage, child: Self::ChildId, nb_children: u32) -> bool;
}

/// `RefsOfParent` (`hxx:388-521`).
pub struct RefsOfParent<'a, T: RefsOfParentTraits> {
    graph: &'a BRepGraph,
    ref_ids: Option<&'a [T::RefId]>,
    index: u32,
    length: u32,
    nb_refs: u32,
    nb_children: u32,
}

impl<'a, T: RefsOfParentTraits> RefsOfParent<'a, T> {
    pub fn new(graph: &'a BRepGraph, parent: T::ParentId) -> Self {
        let mut it = Self {
            graph,
            ref_ids: None,
            index: 0,
            length: 0,
            nb_refs: 0,
            nb_children: 0,
        };
        if !T::is_parent_valid(graph, parent) {
            return it;
        }
        let refs = T::ref_ids(graph, parent);
        it.ref_ids = Some(refs);
        it.length = refs.len() as u32;
        it.nb_refs = T::nb_refs(graph.storage());
        it.nb_children = if T::IS_DIRECT {
            it.nb_refs
        } else if !T::CHILD_IS_NODE {
            T::nb_children(graph.storage())
        } else {
            0
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        self.ref_ids.is_some() && self.index < self.length
    }

    pub fn next(&mut self) {
        self.index += 1;
        if let Some(refs) = self.ref_ids {
            if self.index < self.length {
                let a_ref_id = refs[self.index as usize];
                if T::ref_valid(self.graph.storage(), a_ref_id, self.nb_refs)
                    && !T::ref_removed(self.graph.storage(), a_ref_id)
                {
                    if T::IS_DIRECT {
                        return;
                    }
                    let a_child = T::child_from_ref(self.graph, a_ref_id);
                    if T::child_ok(self.graph.storage(), a_child, self.nb_children) {
                        return;
                    }
                }
            }
        }
        self.skip_removed();
    }

    pub fn current_id(&self) -> T::RefId {
        debug_assert!(self.more(), "RefsOfParent::current_id exhausted");
        self.ref_ids.unwrap()[self.index as usize]
    }

    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while let Some(refs) = self.ref_ids {
            if self.index >= self.length {
                break;
            }
            let a_ref_id = refs[self.index as usize];
            if T::ref_valid(self.graph.storage(), a_ref_id, self.nb_refs)
                && !T::ref_removed(self.graph.storage(), a_ref_id)
            {
                let a_child = if T::IS_DIRECT {
                    T::child_from_ref(self.graph, a_ref_id)
                } else {
                    T::child_from_ref(self.graph, a_ref_id)
                };
                if T::child_ok(self.graph.storage(), a_child, self.nb_children) {
                    return;
                }
            }
            self.index += 1;
        }
    }
}

pub struct ShellOfSolidTraits;
impl RefsOfParentTraits for ShellOfSolidTraits {
    type ParentId = SolidId;
    type RefId = ShellRefId;
    type ChildId = ShellId;
    const IS_DIRECT: bool = false;

    fn is_parent_valid(graph: &BRepGraph, parent: Self::ParentId) -> bool {
        let s = graph.storage();
        parent.is_valid_in(s.nb(NodeKind::Solid)) && !s.is_node_removed(parent.to_node_id())
    }
    fn ref_ids<'a>(graph: &'a BRepGraph, parent: Self::ParentId) -> &'a [Self::RefId] {
        graph.storage().solid_relations(parent).shell_ref_ids.as_slice()
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_shell_refs()
    }
    fn nb_children(storage: &Storage) -> u32 {
        storage.nb(NodeKind::Shell)
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
    fn child_from_ref(graph: &BRepGraph, ref_id: Self::RefId) -> Self::ChildId {
        graph.storage().shell_ref(ref_id).child_shell_id
    }
    fn child_ok(storage: &Storage, child: Self::ChildId, nb: u32) -> bool {
        child.is_valid_in(nb) && !storage.is_node_removed(child.to_node_id())
    }
}

pub struct FaceOfShellTraits;
impl RefsOfParentTraits for FaceOfShellTraits {
    type ParentId = ShellId;
    type RefId = FaceRefId;
    type ChildId = FaceId;
    const IS_DIRECT: bool = false;

    fn is_parent_valid(graph: &BRepGraph, parent: Self::ParentId) -> bool {
        let s = graph.storage();
        parent.is_valid_in(s.nb(NodeKind::Shell)) && !s.is_node_removed(parent.to_node_id())
    }
    fn ref_ids<'a>(graph: &'a BRepGraph, parent: Self::ParentId) -> &'a [Self::RefId] {
        graph.storage().shell_relations(parent).face_ref_ids.as_slice()
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_face_refs()
    }
    fn nb_children(storage: &Storage) -> u32 {
        storage.nb(NodeKind::Face)
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
    fn child_from_ref(graph: &BRepGraph, ref_id: Self::RefId) -> Self::ChildId {
        graph.storage().face_ref(ref_id).child_face_id
    }
    fn child_ok(storage: &Storage, child: Self::ChildId, nb: u32) -> bool {
        child.is_valid_in(nb) && !storage.is_node_removed(child.to_node_id())
    }
}

pub struct WireOfFaceTraits;
impl RefsOfParentTraits for WireOfFaceTraits {
    type ParentId = FaceId;
    type RefId = WireRefId;
    type ChildId = WireId;
    const IS_DIRECT: bool = false;

    fn is_parent_valid(graph: &BRepGraph, parent: Self::ParentId) -> bool {
        let s = graph.storage();
        parent.is_valid_in(s.nb(NodeKind::Face)) && !s.is_node_removed(parent.to_node_id())
    }
    fn ref_ids<'a>(graph: &'a BRepGraph, parent: Self::ParentId) -> &'a [Self::RefId] {
        graph.storage().face_relations(parent).wire_ref_ids.as_slice()
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_wire_refs()
    }
    fn nb_children(storage: &Storage) -> u32 {
        storage.nb(NodeKind::Wire)
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
    fn child_from_ref(graph: &BRepGraph, ref_id: Self::RefId) -> Self::ChildId {
        graph.storage().wire_ref(ref_id).child_wire_id
    }
    fn child_ok(storage: &Storage, child: Self::ChildId, nb: u32) -> bool {
        child.is_valid_in(nb) && !storage.is_node_removed(child.to_node_id())
    }
}

pub struct CoEdgeOfWireTraits;
impl RefsOfParentTraits for CoEdgeOfWireTraits {
    type ParentId = WireId;
    type RefId = CoEdgeId;
    type ChildId = CoEdgeId;
    const IS_DIRECT: bool = true;

    fn is_parent_valid(graph: &BRepGraph, parent: Self::ParentId) -> bool {
        let s = graph.storage();
        parent.is_valid_in(s.nb(NodeKind::Wire)) && !s.is_node_removed(parent.to_node_id())
    }
    fn ref_ids<'a>(graph: &'a BRepGraph, parent: Self::ParentId) -> &'a [Self::RefId] {
        graph.storage().wire_relations(parent).coedge_ids.as_slice()
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb(NodeKind::CoEdge)
    }
    fn nb_children(storage: &Storage) -> u32 {
        storage.nb(NodeKind::CoEdge)
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_node_removed(ref_id.to_node_id())
    }
    fn child_from_ref(_graph: &BRepGraph, ref_id: Self::RefId) -> Self::ChildId {
        ref_id
    }
    fn child_ok(storage: &Storage, child: Self::ChildId, nb: u32) -> bool {
        child.is_valid_in(nb) && !storage.is_node_removed(child.to_node_id())
    }
}

pub struct SolidOfCompSolidTraits;
impl RefsOfParentTraits for SolidOfCompSolidTraits {
    type ParentId = CompSolidId;
    type RefId = SolidRefId;
    type ChildId = SolidId;
    const IS_DIRECT: bool = false;

    fn is_parent_valid(graph: &BRepGraph, parent: Self::ParentId) -> bool {
        let s = graph.storage();
        parent.is_valid_in(s.nb(NodeKind::CompSolid)) && !s.is_node_removed(parent.to_node_id())
    }
    fn ref_ids<'a>(graph: &'a BRepGraph, parent: Self::ParentId) -> &'a [Self::RefId] {
        graph
            .storage()
            .compsolid_relations(parent)
            .solid_ref_ids
            .as_slice()
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_solid_refs()
    }
    fn nb_children(storage: &Storage) -> u32 {
        storage.nb(NodeKind::Solid)
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
    fn child_from_ref(graph: &BRepGraph, ref_id: Self::RefId) -> Self::ChildId {
        graph.storage().solid_ref(ref_id).child_solid_id
    }
    fn child_ok(storage: &Storage, child: Self::ChildId, nb: u32) -> bool {
        child.is_valid_in(nb) && !storage.is_node_removed(child.to_node_id())
    }
}

pub struct ChildOfCompoundTraits;
impl RefsOfParentTraits for ChildOfCompoundTraits {
    type ParentId = CompoundId;
    type RefId = ChildRefId;
    type ChildId = NodeId;
    const IS_DIRECT: bool = false;
    const CHILD_IS_NODE: bool = true;

    fn is_parent_valid(graph: &BRepGraph, parent: Self::ParentId) -> bool {
        let s = graph.storage();
        parent.is_valid_in(s.nb(NodeKind::Compound)) && !s.is_node_removed(parent.to_node_id())
    }
    fn ref_ids<'a>(graph: &'a BRepGraph, parent: Self::ParentId) -> &'a [Self::RefId] {
        graph
            .storage()
            .compound_relations(parent)
            .child_ref_ids
            .as_slice()
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_child_refs()
    }
    fn nb_children(_storage: &Storage) -> u32 {
        0
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
    fn child_from_ref(graph: &BRepGraph, ref_id: Self::RefId) -> Self::ChildId {
        graph.storage().child_ref(ref_id).child_node_id
    }
    fn child_ok(storage: &Storage, child: Self::ChildId, _nb: u32) -> bool {
        child.is_valid_in(storage.nb(child.kind)) && !storage.is_node_removed(child)
    }
}

pub struct OccurrenceOfProductTraits;
impl RefsOfParentTraits for OccurrenceOfProductTraits {
    type ParentId = ProductId;
    type RefId = OccurrenceRefId;
    type ChildId = OccurrenceId;
    const IS_DIRECT: bool = false;

    fn is_parent_valid(graph: &BRepGraph, parent: Self::ParentId) -> bool {
        let s = graph.storage();
        parent.is_valid_in(s.nb(NodeKind::Product)) && !s.is_node_removed(parent.to_node_id())
    }
    fn ref_ids<'a>(graph: &'a BRepGraph, parent: Self::ParentId) -> &'a [Self::RefId] {
        graph
            .storage()
            .product_relations(parent)
            .occurrence_ref_ids
            .as_slice()
    }
    fn nb_refs(storage: &Storage) -> u32 {
        storage.nb_occurrence_refs()
    }
    fn nb_children(storage: &Storage) -> u32 {
        storage.nb(NodeKind::Occurrence)
    }
    fn ref_valid(_s: &Storage, ref_id: Self::RefId, nb: u32) -> bool {
        ref_id.is_valid_in(nb)
    }
    fn ref_removed(storage: &Storage, ref_id: Self::RefId) -> bool {
        storage.is_ref_removed(ref_id.to_ref_id())
    }
    fn child_from_ref(graph: &BRepGraph, ref_id: Self::RefId) -> Self::ChildId {
        graph.storage().occurrence_ref(ref_id).child_occurrence_id
    }
    fn child_ok(storage: &Storage, child: Self::ChildId, nb: u32) -> bool {
        child.is_valid_in(nb) && !storage.is_node_removed(child.to_node_id())
    }
}

pub type RefsShellOfSolid<'a> = RefsOfParent<'a, ShellOfSolidTraits>;
pub type RefsFaceOfShell<'a> = RefsOfParent<'a, FaceOfShellTraits>;
pub type RefsWireOfFace<'a> = RefsOfParent<'a, WireOfFaceTraits>;
pub type CoEdgesOfWire<'a> = RefsOfParent<'a, CoEdgeOfWireTraits>;
pub type RefsSolidOfCompSolid<'a> = RefsOfParent<'a, SolidOfCompSolidTraits>;
pub type RefsChildOfCompound<'a> = RefsOfParent<'a, ChildOfCompoundTraits>;
pub type RefsOccurrenceOfProduct<'a> = RefsOfParent<'a, OccurrenceOfProductTraits>;

/// `RefsVertexOfEdge` (`hxx:526-602`).
pub struct RefsVertexOfEdge<'a> {
    graph: &'a BRepGraph,
    edge: Option<&'a super::definition::EdgeDef>,
    index: u32,
    length: u32,
    nb_vertex_refs: u32,
    nb_vertices: u32,
}

impl<'a> RefsVertexOfEdge<'a> {
    pub fn new(graph: &'a BRepGraph, edge_id: EdgeId) -> Self {
        let storage = graph.storage();
        let mut it = Self {
            graph,
            edge: None,
            index: 0,
            length: 0,
            nb_vertex_refs: 0,
            nb_vertices: 0,
        };
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(edge_id.to_node_id())
        {
            return it;
        }
        it.edge = Some(storage.edge(edge_id));
        it.length = 2;
        it.nb_vertex_refs = storage.nb_vertex_refs();
        it.nb_vertices = storage.nb(NodeKind::Vertex);
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        self.edge.is_some() && self.index < self.length
    }

    pub fn next(&mut self) {
        self.index += 1;
        self.skip_removed();
    }

    pub fn current_id(&self) -> VertexRefId {
        self.ref_id_at(self.index)
    }

    pub fn index(&self) -> u32 {
        self.index
    }

    fn ref_id_at(&self, index: u32) -> VertexRefId {
        let edge = self.edge.expect("RefsVertexOfEdge edge");
        if index == 0 {
            edge.start_vertex_ref_id
        } else {
            edge.end_vertex_ref_id
        }
    }

    fn skip_removed(&mut self) {
        while self.edge.is_some() && self.index < self.length {
            let a_ref_id = self.ref_id_at(self.index);
            if a_ref_id.is_valid_in(self.nb_vertex_refs)
                && !self.graph.storage().is_ref_removed(a_ref_id.to_ref_id())
            {
                let a_ref = self.graph.storage().vertex_ref(a_ref_id);
                if !a_ref.child_vertex_id.is_valid_in(self.nb_vertices)
                    || self
                        .graph
                        .storage()
                        .is_node_removed(a_ref.child_vertex_id.to_node_id())
                {
                    self.index += 1;
                    continue;
                }
                return;
            }
            self.index += 1;
        }
    }
}
