//! `BRepGraph_DefsIterator` — single-level active child definitions.
//!
//! Source: `BRepGraph_DefsIterator.hxx` (`DefsOfParent` `:324-480`,
//! `DefsVertexOfEdge` `:485-580`, aliases `:584-600`).

use super::graph::BRepGraph;
use super::node_id::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, NodeId, OccurrenceId, ProductId, ShellId,
    SolidId, VertexId, WireId,
};
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, ShellRefId, SolidRefId, VertexRefId, WireRefId,
};

fn parent_active(graph: &BRepGraph, node: NodeId) -> bool {
    node.is_valid_in(graph.storage().nb(node.kind)) && !graph.storage().is_node_removed(node)
}

fn child_active(graph: &BRepGraph, node: NodeId) -> bool {
    node.is_valid_in(graph.storage().nb(node.kind)) && !graph.storage().is_node_removed(node)
}

/// `DefsShellOfSolid` (`hxx:52-84`, alias `:584-585`).
pub struct DefsShellOfSolid<'a> {
    graph: &'a BRepGraph,
    ref_ids: &'a [ShellRefId],
    index: u32,
    current: ShellId,
}

impl<'a> DefsShellOfSolid<'a> {
    pub fn new(graph: &'a BRepGraph, parent: SolidId) -> Self {
        let ref_ids = if parent_active(graph, parent.to_node_id()) {
            graph.storage().solid_relations(parent).shell_ref_ids.as_slice()
        } else {
            &[]
        };
        let mut it = Self {
            graph,
            ref_ids,
            index: 0,
            current: ShellId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.ref_ids.len()
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> ShellId {
        self.current
    }
    pub fn current_ref_id(&self) -> ShellRefId {
        if self.more() {
            self.ref_ids[self.index as usize]
        } else {
            ShellRefId::default()
        }
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let rid = self.ref_ids[self.index as usize];
            if !rid.is_valid_in(self.graph.storage().nb_shell_refs())
                || self.graph.storage().is_ref_removed(rid.to_ref_id())
            {
                self.index += 1;
                continue;
            }
            let child = self.graph.storage().shell_ref(rid).child_shell_id;
            if child_active(self.graph, child.to_node_id()) {
                self.current = child;
                return;
            }
            self.index += 1;
        }
    }
}

/// `DefsFaceOfShell` (`hxx:86-118`, alias `:586-587`).
pub struct DefsFaceOfShell<'a> {
    graph: &'a BRepGraph,
    ref_ids: &'a [FaceRefId],
    index: u32,
    current: FaceId,
}

impl<'a> DefsFaceOfShell<'a> {
    pub fn new(graph: &'a BRepGraph, parent: ShellId) -> Self {
        let ref_ids = if parent_active(graph, parent.to_node_id()) {
            graph.storage().shell_relations(parent).face_ref_ids.as_slice()
        } else {
            &[]
        };
        let mut it = Self {
            graph,
            ref_ids,
            index: 0,
            current: FaceId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.ref_ids.len()
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> FaceId {
        self.current
    }
    pub fn current_ref_id(&self) -> FaceRefId {
        if self.more() {
            self.ref_ids[self.index as usize]
        } else {
            FaceRefId::default()
        }
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let rid = self.ref_ids[self.index as usize];
            if !rid.is_valid_in(self.graph.storage().nb_face_refs())
                || self.graph.storage().is_ref_removed(rid.to_ref_id())
            {
                self.index += 1;
                continue;
            }
            let child = self.graph.storage().face_ref(rid).child_face_id;
            if child_active(self.graph, child.to_node_id()) {
                self.current = child;
                return;
            }
            self.index += 1;
        }
    }
}

/// `DefsWireOfFace` (`hxx:120-152`, alias `:590-591`).
pub struct DefsWireOfFace<'a> {
    graph: &'a BRepGraph,
    ref_ids: &'a [WireRefId],
    index: u32,
    current: WireId,
}

impl<'a> DefsWireOfFace<'a> {
    pub fn new(graph: &'a BRepGraph, parent: FaceId) -> Self {
        let ref_ids = if parent_active(graph, parent.to_node_id()) {
            graph.storage().face_relations(parent).wire_ref_ids.as_slice()
        } else {
            &[]
        };
        let mut it = Self {
            graph,
            ref_ids,
            index: 0,
            current: WireId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.ref_ids.len()
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> WireId {
        self.current
    }
    pub fn current_ref_id(&self) -> WireRefId {
        if self.more() {
            self.ref_ids[self.index as usize]
        } else {
            WireRefId::default()
        }
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let rid = self.ref_ids[self.index as usize];
            if !rid.is_valid_in(self.graph.storage().nb_wire_refs())
                || self.graph.storage().is_ref_removed(rid.to_ref_id())
            {
                self.index += 1;
                continue;
            }
            let child = self.graph.storage().wire_ref(rid).child_wire_id;
            if child_active(self.graph, child.to_node_id()) {
                self.current = child;
                return;
            }
            self.index += 1;
        }
    }
}

/// `DefsCoEdgeOfWire` — direct coedge ids (`hxx:154-181`, alias `:592-593`).
pub struct DefsCoEdgeOfWire<'a> {
    graph: &'a BRepGraph,
    ids: &'a [CoEdgeId],
    index: u32,
    current: CoEdgeId,
}

impl<'a> DefsCoEdgeOfWire<'a> {
    pub fn new(graph: &'a BRepGraph, parent: WireId) -> Self {
        let ids = if parent_active(graph, parent.to_node_id()) {
            graph.storage().wire_relations(parent).coedge_ids.as_slice()
        } else {
            &[]
        };
        let mut it = Self {
            graph,
            ids,
            index: 0,
            current: CoEdgeId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.ids.len()
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> CoEdgeId {
        self.current
    }
    pub fn current_ref_id(&self) -> CoEdgeId {
        self.current_id()
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let id = self.ids[self.index as usize];
            if child_active(self.graph, id.to_node_id()) {
                self.current = id;
                return;
            }
            self.index += 1;
        }
    }
}

/// `DefsEdgeOfWire` via coedge indirection (`hxx:183-220`, alias `:588-589`).
pub struct DefsEdgeOfWire<'a> {
    graph: &'a BRepGraph,
    ids: &'a [CoEdgeId],
    index: u32,
    current: EdgeId,
}

impl<'a> DefsEdgeOfWire<'a> {
    pub fn new(graph: &'a BRepGraph, parent: WireId) -> Self {
        let ids = if parent_active(graph, parent.to_node_id()) {
            graph.storage().wire_relations(parent).coedge_ids.as_slice()
        } else {
            &[]
        };
        let mut it = Self {
            graph,
            ids,
            index: 0,
            current: EdgeId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.ids.len()
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> EdgeId {
        self.current
    }
    pub fn current_ref_id(&self) -> CoEdgeId {
        if self.more() {
            self.ids[self.index as usize]
        } else {
            CoEdgeId::default()
        }
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let cid = self.ids[self.index as usize];
            if !child_active(self.graph, cid.to_node_id()) {
                self.index += 1;
                continue;
            }
            let edge = self.graph.storage().coedge(cid).child_edge_id;
            if child_active(self.graph, edge.to_node_id()) {
                self.current = edge;
                return;
            }
            self.index += 1;
        }
    }
}

/// `DefsSolidOfCompSolid` (`hxx:222-254`, alias `:594-595`).
pub struct DefsSolidOfCompSolid<'a> {
    graph: &'a BRepGraph,
    ref_ids: &'a [SolidRefId],
    index: u32,
    current: SolidId,
}

impl<'a> DefsSolidOfCompSolid<'a> {
    pub fn new(graph: &'a BRepGraph, parent: CompSolidId) -> Self {
        let ref_ids = if parent_active(graph, parent.to_node_id()) {
            graph
                .storage()
                .compsolid_relations(parent)
                .solid_ref_ids
                .as_slice()
        } else {
            &[]
        };
        let mut it = Self {
            graph,
            ref_ids,
            index: 0,
            current: SolidId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.ref_ids.len()
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> SolidId {
        self.current
    }
    pub fn current_ref_id(&self) -> SolidRefId {
        if self.more() {
            self.ref_ids[self.index as usize]
        } else {
            SolidRefId::default()
        }
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let rid = self.ref_ids[self.index as usize];
            if !rid.is_valid_in(self.graph.storage().nb_solid_refs())
                || self.graph.storage().is_ref_removed(rid.to_ref_id())
            {
                self.index += 1;
                continue;
            }
            let child = self.graph.storage().solid_ref(rid).child_solid_id;
            if child_active(self.graph, child.to_node_id()) {
                self.current = child;
                return;
            }
            self.index += 1;
        }
    }
}

/// `DefsChildOfCompound` (`hxx:256-288`, alias `:596-597`).
pub struct DefsChildOfCompound<'a> {
    graph: &'a BRepGraph,
    ref_ids: &'a [ChildRefId],
    index: u32,
    current: NodeId,
}

impl<'a> DefsChildOfCompound<'a> {
    pub fn new(graph: &'a BRepGraph, parent: CompoundId) -> Self {
        let ref_ids = if parent_active(graph, parent.to_node_id()) {
            graph
                .storage()
                .compound_relations(parent)
                .child_ref_ids
                .as_slice()
        } else {
            &[]
        };
        let mut it = Self {
            graph,
            ref_ids,
            index: 0,
            current: NodeId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.ref_ids.len()
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> NodeId {
        self.current
    }
    pub fn current_ref_id(&self) -> ChildRefId {
        if self.more() {
            self.ref_ids[self.index as usize]
        } else {
            ChildRefId::default()
        }
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let rid = self.ref_ids[self.index as usize];
            if !rid.is_valid_in(self.graph.storage().nb_child_refs())
                || self.graph.storage().is_ref_removed(rid.to_ref_id())
            {
                self.index += 1;
                continue;
            }
            let child = self.graph.storage().child_ref(rid).child_node_id;
            if child_active(self.graph, child) {
                self.current = child;
                return;
            }
            self.index += 1;
        }
    }
}

/// `DefsOccurrenceOfProduct` (`hxx:290-322`, alias `:598-599`).
pub struct DefsOccurrenceOfProduct<'a> {
    graph: &'a BRepGraph,
    ref_ids: &'a [OccurrenceRefId],
    index: u32,
    current: OccurrenceId,
}

impl<'a> DefsOccurrenceOfProduct<'a> {
    pub fn new(graph: &'a BRepGraph, parent: ProductId) -> Self {
        let ref_ids = if parent_active(graph, parent.to_node_id()) {
            graph
                .storage()
                .product_relations(parent)
                .occurrence_ref_ids
                .as_slice()
        } else {
            &[]
        };
        let mut it = Self {
            graph,
            ref_ids,
            index: 0,
            current: OccurrenceId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        (self.index as usize) < self.ref_ids.len()
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> OccurrenceId {
        self.current
    }
    pub fn current_ref_id(&self) -> OccurrenceRefId {
        if self.more() {
            self.ref_ids[self.index as usize]
        } else {
            OccurrenceRefId::default()
        }
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let rid = self.ref_ids[self.index as usize];
            if !rid.is_valid_in(self.graph.storage().nb_occurrence_refs())
                || self.graph.storage().is_ref_removed(rid.to_ref_id())
            {
                self.index += 1;
                continue;
            }
            let child = self.graph.storage().occurrence_ref(rid).child_occurrence_id;
            if child_active(self.graph, child.to_node_id()) {
                self.current = child;
                return;
            }
            self.index += 1;
        }
    }
}

/// `DefsVertexOfEdge` (`hxx:485-580`, alias `:600`).
pub struct DefsVertexOfEdge<'a> {
    graph: &'a BRepGraph,
    edge_ok: bool,
    start: VertexRefId,
    end: VertexRefId,
    index: u32,
    current: VertexId,
}

impl<'a> DefsVertexOfEdge<'a> {
    pub fn new(graph: &'a BRepGraph, edge_id: EdgeId) -> Self {
        let edge_ok = parent_active(graph, edge_id.to_node_id());
        let (start, end) = if edge_ok {
            let e = graph.storage().edge(edge_id);
            (e.start_vertex_ref_id, e.end_vertex_ref_id)
        } else {
            (VertexRefId::default(), VertexRefId::default())
        };
        let mut it = Self {
            graph,
            edge_ok,
            start,
            end,
            index: 0,
            current: VertexId::default(),
        };
        it.skip_removed();
        it
    }

    pub fn more(&self) -> bool {
        self.edge_ok && self.index < 2
    }
    pub fn next(&mut self) {
        self.index = self.index.saturating_add(1);
        self.skip_removed();
    }
    pub fn current_id(&self) -> VertexId {
        self.current
    }
    pub fn current_ref_id(&self) -> VertexRefId {
        if !self.more() {
            return VertexRefId::default();
        }
        if self.index == 0 {
            self.start
        } else {
            self.end
        }
    }
    pub fn index(&self) -> u32 {
        self.index
    }

    fn skip_removed(&mut self) {
        while self.more() {
            let rid = self.current_ref_id();
            if !rid.is_valid_in(self.graph.storage().nb_vertex_refs())
                || self.graph.storage().is_ref_removed(rid.to_ref_id())
            {
                self.index += 1;
                continue;
            }
            let child = self.graph.storage().vertex_ref(rid).child_vertex_id;
            if child_active(self.graph, child.to_node_id()) {
                self.current = child;
                return;
            }
            self.index += 1;
        }
    }
}
