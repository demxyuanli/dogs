//! `BRepGraph_Iterator` — typed sequential access over definition nodes.
//!
//! Source: `BRepGraph_Iterator.hxx`. By default soft-removed nodes are skipped;
//! `FULL_TRAVERSE = true` includes them (compaction / validation / debug).

use super::definition::{
    CoEdgeDef, CompSolidDef, CompoundDef, EdgeDef, FaceDef, OccurrenceDef, ProductDef, ShellDef,
    SolidDef, VertexDef, WireDef,
};
use super::graph::BRepGraph;
use super::node_id::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, NodeKind, OccurrenceId, ProductId, ShellId,
    SolidId, VertexId, WireId,
};
use super::storage::Storage;

/// Compile-time mapping from definition type to typed id / count / accessor
/// (`BRepGraph_IteratorDetail::NodeTraits`, `hxx:43-187`).
pub trait NodeTraits {
    type Id: Copy + PartialOrd + Ord;
    type Def;

    fn count(storage: &Storage) -> u32;
    fn get<'a>(storage: &'a Storage, id: Self::Id) -> &'a Self::Def;
    fn to_id(index: u32) -> Self::Id;
    fn index(id: Self::Id) -> u32;
    fn to_node_id(id: Self::Id) -> super::node_id::NodeId;
}

macro_rules! impl_node_traits {
    ($name:ident, $id:ty, $def:ty, $kind:expr, $field:ident) => {
        pub struct $name;
        impl NodeTraits for $name {
            type Id = $id;
            type Def = $def;

            fn count(storage: &Storage) -> u32 {
                storage.nb($kind)
            }

            fn get<'a>(storage: &'a Storage, id: Self::Id) -> &'a Self::Def {
                &storage.$field[id.index as usize]
            }

            fn to_id(index: u32) -> Self::Id {
                <$id>::new(index)
            }

            fn index(id: Self::Id) -> u32 {
                id.index
            }

            fn to_node_id(id: Self::Id) -> super::node_id::NodeId {
                id.to_node_id()
            }
        }
    };
}

impl_node_traits!(SolidTraits, SolidId, SolidDef, NodeKind::Solid, solids);
impl_node_traits!(ShellTraits, ShellId, ShellDef, NodeKind::Shell, shells);
impl_node_traits!(FaceTraits, FaceId, FaceDef, NodeKind::Face, faces);
impl_node_traits!(WireTraits, WireId, WireDef, NodeKind::Wire, wires);
impl_node_traits!(EdgeTraits, EdgeId, EdgeDef, NodeKind::Edge, edges);
impl_node_traits!(VertexTraits, VertexId, VertexDef, NodeKind::Vertex, vertices);
impl_node_traits!(CoEdgeTraits, CoEdgeId, CoEdgeDef, NodeKind::CoEdge, coedges);
impl_node_traits!(
    CompoundTraits,
    CompoundId,
    CompoundDef,
    NodeKind::Compound,
    compounds
);
impl_node_traits!(
    CompSolidTraits,
    CompSolidId,
    CompSolidDef,
    NodeKind::CompSolid,
    compsolids
);
impl_node_traits!(ProductTraits, ProductId, ProductDef, NodeKind::Product, products);
impl_node_traits!(
    OccurrenceTraits,
    OccurrenceId,
    OccurrenceDef,
    NodeKind::Occurrence,
    occurrences
);

/// `BRepGraph_Iterator<NodeType, TheFullTraverse>` (`hxx:194-258`).
pub struct GraphIterator<'a, T: NodeTraits, const FULL_TRAVERSE: bool> {
    graph: &'a BRepGraph,
    current: T::Id,
    length: T::Id,
}

impl<'a, T: NodeTraits, const FULL_TRAVERSE: bool> GraphIterator<'a, T, FULL_TRAVERSE> {
    /// `BRepGraph_Iterator(theGraph)` (`hxx:201-206`).
    pub fn new(graph: &'a BRepGraph) -> Self {
        let length = T::to_id(T::count(graph.storage()));
        let mut it = Self {
            graph,
            current: T::to_id(0),
            length,
        };
        it.skip_removed();
        it
    }

    /// `BRepGraph_Iterator(theGraph, theStartId)` (`hxx:208-218`).
    pub fn from_start(graph: &'a BRepGraph, start: T::Id) -> Self {
        let length = T::to_id(T::count(graph.storage()));
        let mut current = start;
        if current < T::to_id(0) {
            current = T::to_id(0);
        }
        let mut it = Self {
            graph,
            current,
            length,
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

    pub fn current(&self) -> &'a T::Def {
        T::get(self.graph.storage(), self.current)
    }

    /// `CurrentId` (`hxx:231`).
    pub fn current_id(&self) -> T::Id {
        self.current
    }

    fn skip_removed(&mut self) {
        if FULL_TRAVERSE {
            return;
        }
        while self.current < self.length
            && self
                .graph
                .storage()
                .is_node_removed(T::to_node_id(self.current))
        {
            self.current = T::to_id(T::index(self.current).wrapping_add(1));
        }
    }
}

/// Convenience aliases that skip removed nodes (`hxx:264-274`).
pub type SolidIterator<'a> = GraphIterator<'a, SolidTraits, false>;
pub type ShellIterator<'a> = GraphIterator<'a, ShellTraits, false>;
pub type FaceIterator<'a> = GraphIterator<'a, FaceTraits, false>;
pub type WireIterator<'a> = GraphIterator<'a, WireTraits, false>;
pub type EdgeIterator<'a> = GraphIterator<'a, EdgeTraits, false>;
pub type VertexIterator<'a> = GraphIterator<'a, VertexTraits, false>;
pub type CoEdgeIterator<'a> = GraphIterator<'a, CoEdgeTraits, false>;
pub type CompoundIterator<'a> = GraphIterator<'a, CompoundTraits, false>;
pub type CompSolidIterator<'a> = GraphIterator<'a, CompSolidTraits, false>;
pub type ProductIterator<'a> = GraphIterator<'a, ProductTraits, false>;
pub type OccurrenceIterator<'a> = GraphIterator<'a, OccurrenceTraits, false>;

/// Full-traverse aliases (`hxx:281-291`).
pub type FullSolidIterator<'a> = GraphIterator<'a, SolidTraits, true>;
pub type FullShellIterator<'a> = GraphIterator<'a, ShellTraits, true>;
pub type FullFaceIterator<'a> = GraphIterator<'a, FaceTraits, true>;
pub type FullWireIterator<'a> = GraphIterator<'a, WireTraits, true>;
pub type FullEdgeIterator<'a> = GraphIterator<'a, EdgeTraits, true>;
pub type FullVertexIterator<'a> = GraphIterator<'a, VertexTraits, true>;
pub type FullCoEdgeIterator<'a> = GraphIterator<'a, CoEdgeTraits, true>;
pub type FullCompoundIterator<'a> = GraphIterator<'a, CompoundTraits, true>;
pub type FullCompSolidIterator<'a> = GraphIterator<'a, CompSolidTraits, true>;
pub type FullProductIterator<'a> = GraphIterator<'a, ProductTraits, true>;
pub type FullOccurrenceIterator<'a> = GraphIterator<'a, OccurrenceTraits, true>;

/// `BRepGraph_RootProductIterator` (`hxx:297-321`).
pub struct RootProductIterator<'a> {
    roots: &'a [ProductId],
    index: usize,
}

impl<'a> RootProductIterator<'a> {
    pub fn new(graph: &'a BRepGraph) -> Self {
        Self {
            roots: graph.root_product_ids(),
            index: 0,
        }
    }

    pub fn more(&self) -> bool {
        self.index < self.roots.len()
    }

    pub fn next(&mut self) {
        self.index += 1;
    }

    pub fn current(&self) -> ProductId {
        self.roots[self.index]
    }
}
