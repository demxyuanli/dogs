//! `BRepGraph::RefsView` — read-only reference-entry accessors.
//!
//! Source: `BRepGraph_RefsView.hxx` / `.cxx`.

use occt_core::toploc::TopLocLocation;

use crate::abs::Orientation;

use super::graph::BRepGraph;
use super::node_id::{NodeId, NodeKind};
use super::parity_orientation::ParityOrientation;
use super::ref_id::{
    ChildRefId, FaceRefId, OccurrenceRefId, RefId, RefKind, ShellRefId, SolidRefId, VertexRefId,
    WireRefId,
};
use super::reference::{
    ChildRef, FaceRef, OccurrenceRef, ShellRef, SolidRef, VertexRef, WireRef,
};
use super::{
    CompSolidId, CompoundId, EdgeId, FaceId, ProductId, ShellId, SolidId,
};

/// `BRepGraph::RefsView` (`RefsView.hxx:70`).
pub struct RefsView<'a> {
    graph: &'a BRepGraph,
}

impl<'a> RefsView<'a> {
    pub(crate) fn new(graph: &'a BRepGraph) -> Self {
        Self { graph }
    }

    /// `Refs().Shells()`.
    pub fn shells(&self) -> ShellOps<'a> {
        ShellOps {
            graph: self.graph,
        }
    }

    /// `Refs().Faces()`.
    pub fn faces(&self) -> FaceOps<'a> {
        FaceOps {
            graph: self.graph,
        }
    }

    /// `Refs().Wires()`.
    pub fn wires(&self) -> WireOps<'a> {
        WireOps {
            graph: self.graph,
        }
    }

    /// `Refs().Vertices()`.
    pub fn vertices(&self) -> VertexOps<'a> {
        VertexOps {
            graph: self.graph,
        }
    }

    /// `Refs().Solids()`.
    pub fn solids(&self) -> SolidOps<'a> {
        SolidOps {
            graph: self.graph,
        }
    }

    /// `Refs().Children()`.
    pub fn children(&self) -> ChildOps<'a> {
        ChildOps {
            graph: self.graph,
        }
    }

    /// `Refs().Occurrences()`.
    pub fn occurrences(&self) -> OccurrenceOps<'a> {
        OccurrenceOps {
            graph: self.graph,
        }
    }

    /// `Refs().Gen()`.
    pub fn gen(&self) -> GenOps<'a> {
        GenOps {
            graph: self.graph,
        }
    }
}

/// `RefsView::ShellOps` (`hxx:74`, `cxx:22-32`, `:120-124`, `:202-211`).
pub struct ShellOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> ShellOps<'a> {
    /// `Shells().Nb` (`cxx:22-25`).
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb_shell_refs()
    }

    /// `Shells().NbActive` (`cxx:29-32`).
    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active_refs(RefKind::Shell)
    }

    pub fn start_id(&self) -> ShellRefId {
        ShellRefId::start()
    }

    pub fn end_id(&self) -> ShellRefId {
        ShellRefId::new(self.nb())
    }

    /// `Shells().Entry` (`cxx:120-124`).
    pub fn entry(&self, ref_id: ShellRefId) -> &'a ShellRef {
        self.graph.storage().shell_ref(ref_id)
    }

    /// `Shells().IdsOf` (`cxx:202-211`).
    pub fn ids_of(&self, solid: SolidId) -> &'a [ShellRefId] {
        let storage = self.graph.storage();
        if solid.is_valid_in(storage.nb(NodeKind::Solid)) {
            storage.solid_relations(solid).shell_ref_ids.as_slice()
        } else {
            &[]
        }
    }
}

/// `RefsView::FaceOps` (`hxx:101`, `cxx:36-46`, `:128-132`, `:176-185`).
pub struct FaceOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> FaceOps<'a> {
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb_face_refs()
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active_refs(RefKind::Face)
    }

    pub fn start_id(&self) -> FaceRefId {
        FaceRefId::start()
    }

    pub fn end_id(&self) -> FaceRefId {
        FaceRefId::new(self.nb())
    }

    pub fn entry(&self, ref_id: FaceRefId) -> &'a FaceRef {
        self.graph.storage().face_ref(ref_id)
    }

    /// `Faces().IdsOf` (`cxx:176-185`).
    pub fn ids_of(&self, shell: ShellId) -> &'a [FaceRefId] {
        let storage = self.graph.storage();
        if shell.is_valid_in(storage.nb(NodeKind::Shell)) {
            storage.shell_relations(shell).face_ref_ids.as_slice()
        } else {
            &[]
        }
    }
}

/// `RefsView::WireOps` (`hxx:128`, `cxx:50-60`, `:136-140`, `:189-198`).
pub struct WireOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> WireOps<'a> {
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb_wire_refs()
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active_refs(RefKind::Wire)
    }

    pub fn start_id(&self) -> WireRefId {
        WireRefId::start()
    }

    pub fn end_id(&self) -> WireRefId {
        WireRefId::new(self.nb())
    }

    pub fn entry(&self, ref_id: WireRefId) -> &'a WireRef {
        self.graph.storage().wire_ref(ref_id)
    }

    /// `Wires().IdsOf` (`cxx:189-198`).
    pub fn ids_of(&self, face: FaceId) -> &'a [WireRefId] {
        let storage = self.graph.storage();
        if face.is_valid_in(storage.nb(NodeKind::Face)) {
            storage.face_relations(face).wire_ref_ids.as_slice()
        } else {
            &[]
        }
    }
}

/// `RefsView::VertexOps` (`hxx:155`, `cxx:64-74`, `:144-148`).
pub struct VertexOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> VertexOps<'a> {
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb_vertex_refs()
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active_refs(RefKind::Vertex)
    }

    pub fn start_id(&self) -> VertexRefId {
        VertexRefId::start()
    }

    pub fn end_id(&self) -> VertexRefId {
        VertexRefId::new(self.nb())
    }

    pub fn entry(&self, ref_id: VertexRefId) -> &'a VertexRef {
        self.graph.storage().vertex_ref(ref_id)
    }
}

/// `RefsView::SolidOps` (`hxx:180`, `cxx:78-88`, `:152-156`, `:506-515`).
pub struct SolidOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> SolidOps<'a> {
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb_solid_refs()
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active_refs(RefKind::Solid)
    }

    pub fn start_id(&self) -> SolidRefId {
        SolidRefId::start()
    }

    pub fn end_id(&self) -> SolidRefId {
        SolidRefId::new(self.nb())
    }

    pub fn entry(&self, ref_id: SolidRefId) -> &'a SolidRef {
        self.graph.storage().solid_ref(ref_id)
    }

    /// `Solids().IdsOf` (`cxx:506-515`).
    pub fn ids_of(&self, compsolid: CompSolidId) -> &'a [SolidRefId] {
        let storage = self.graph.storage();
        if compsolid.is_valid_in(storage.nb(NodeKind::CompSolid)) {
            storage
                .compsolid_relations(compsolid)
                .solid_ref_ids
                .as_slice()
        } else {
            &[]
        }
    }
}

/// `RefsView::ChildOps` (`hxx:207`, `cxx:92-102`, `:160-164`, `:215-232`).
pub struct ChildOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> ChildOps<'a> {
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb_child_refs()
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active_refs(RefKind::Child)
    }

    pub fn start_id(&self) -> ChildRefId {
        ChildRefId::start()
    }

    pub fn end_id(&self) -> ChildRefId {
        ChildRefId::new(self.nb())
    }

    pub fn entry(&self, ref_id: ChildRefId) -> &'a ChildRef {
        self.graph.storage().child_ref(ref_id)
    }

    /// `Children().IdsOf` (`cxx:215-224`).
    pub fn ids_of(&self, compound: CompoundId) -> &'a [ChildRefId] {
        let storage = self.graph.storage();
        if compound.is_valid_in(storage.nb(NodeKind::Compound)) {
            storage
                .compound_relations(compound)
                .child_ref_ids
                .as_slice()
        } else {
            &[]
        }
    }

    /// `Children().IdsReferencing` (`cxx:228-232`).
    pub fn ids_referencing(&self, child: NodeId) -> &'a [ChildRefId] {
        self.graph.storage().compound_refs_of_node(child)
    }
}

/// `RefsView::OccurrenceOps` (`hxx:236`, `cxx:106-116`, `:168-172`, `:236-253`).
pub struct OccurrenceOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> OccurrenceOps<'a> {
    pub fn nb(&self) -> u32 {
        self.graph.storage().nb_occurrence_refs()
    }

    pub fn nb_active(&self) -> u32 {
        self.graph.storage().nb_active_refs(RefKind::Occurrence)
    }

    pub fn start_id(&self) -> OccurrenceRefId {
        OccurrenceRefId::start()
    }

    pub fn end_id(&self) -> OccurrenceRefId {
        OccurrenceRefId::new(self.nb())
    }

    pub fn entry(&self, ref_id: OccurrenceRefId) -> &'a OccurrenceRef {
        self.graph.storage().occurrence_ref(ref_id)
    }

    /// `Occurrences().IdsOf` (`cxx:236-245`).
    pub fn ids_of(&self, product: ProductId) -> &'a [OccurrenceRefId] {
        let storage = self.graph.storage();
        if product.is_valid_in(storage.nb(NodeKind::Product)) {
            storage
                .product_relations(product)
                .occurrence_ref_ids
                .as_slice()
        } else {
            &[]
        }
    }

    /// `Occurrences().IdsReferencing` (`cxx:249-253`).
    pub fn ids_referencing(&self, child: NodeId) -> &'a [OccurrenceRefId] {
        self.graph.storage().occurrence_refs_of_node(child)
    }
}

/// `RefsView::GenOps` (`hxx:271`, `cxx:257-502`).
pub struct GenOps<'a> {
    graph: &'a BRepGraph,
}

impl<'a> GenOps<'a> {
    /// `Gen().Nb` (`cxx:257-279`).
    pub fn nb(&self, kind: RefKind) -> u32 {
        self.graph.storage().nb_refs(kind)
    }

    /// `Gen().IsValid` (`cxx:283-290`).
    pub fn is_valid(&self, ref_id: RefId) -> bool {
        ref_id.is_valid() && ref_id.index < self.nb(ref_id.kind)
    }

    /// `Gen().IsActive` (`cxx:294-297`).
    pub fn is_active(&self, ref_id: RefId) -> bool {
        self.is_valid(ref_id) && !self.graph.storage().is_ref_removed(ref_id)
    }

    /// `Gen().IsRemoved` (`cxx:414-440`) — invalid or soft-removed.
    pub fn is_removed(&self, ref_id: RefId) -> bool {
        if !self.is_valid(ref_id) {
            return true;
        }
        self.graph.storage().is_ref_removed(ref_id)
    }

    /// `Gen().RefAtStep` (`cxx:301-374`).
    pub fn ref_at_step(&self, parent: NodeId, step: i32) -> RefId {
        if !self.graph.topo().gen().is_active(parent) || step < 0 {
            return RefId::default();
        }
        let storage = self.graph.storage();
        let step_usize = step as usize;
        match parent.kind {
            NodeKind::Compound => {
                let rel = storage.compound_relations(CompoundId::from_node_id(parent));
                if step_usize < rel.child_ref_ids.len() {
                    rel.child_ref_ids[step_usize].to_ref_id()
                } else {
                    RefId::default()
                }
            }
            NodeKind::CompSolid => {
                let rel = storage.compsolid_relations(CompSolidId::from_node_id(parent));
                if step_usize < rel.solid_ref_ids.len() {
                    rel.solid_ref_ids[step_usize].to_ref_id()
                } else {
                    RefId::default()
                }
            }
            NodeKind::Solid => {
                let rel = storage.solid_relations(SolidId::from_node_id(parent));
                if step_usize < rel.shell_ref_ids.len() {
                    rel.shell_ref_ids[step_usize].to_ref_id()
                } else {
                    RefId::default()
                }
            }
            NodeKind::Shell => {
                let rel = storage.shell_relations(ShellId::from_node_id(parent));
                if step_usize < rel.face_ref_ids.len() {
                    rel.face_ref_ids[step_usize].to_ref_id()
                } else {
                    RefId::default()
                }
            }
            NodeKind::Face => {
                let rel = storage.face_relations(FaceId::from_node_id(parent));
                if step_usize < rel.wire_ref_ids.len() {
                    rel.wire_ref_ids[step_usize].to_ref_id()
                } else {
                    RefId::default()
                }
            }
            NodeKind::Edge => {
                let edge = storage.edge(EdgeId::from_node_id(parent));
                if step == 0 {
                    edge.start_vertex_ref_id.to_ref_id()
                } else if step == 1 {
                    edge.end_vertex_ref_id.to_ref_id()
                } else {
                    RefId::default()
                }
            }
            NodeKind::Product => {
                let rel = storage.product_relations(ProductId::from_node_id(parent));
                if step_usize < rel.occurrence_ref_ids.len() {
                    rel.occurrence_ref_ids[step_usize].to_ref_id()
                } else {
                    RefId::default()
                }
            }
            NodeKind::Wire | NodeKind::CoEdge | NodeKind::Occurrence | NodeKind::Vertex => {
                RefId::default()
            }
        }
    }

    /// `Gen().ChildNode` (`cxx:378-410`).
    pub fn child_node(&self, ref_id: RefId) -> NodeId {
        if !self.is_valid(ref_id) {
            return NodeId::default();
        }
        let storage = self.graph.storage();
        match ref_id.kind {
            RefKind::Shell => storage
                .shell_ref(ShellRefId::from_ref_id(ref_id))
                .child_shell_id
                .to_node_id(),
            RefKind::Face => storage
                .face_ref(FaceRefId::from_ref_id(ref_id))
                .child_face_id
                .to_node_id(),
            RefKind::Wire => storage
                .wire_ref(WireRefId::from_ref_id(ref_id))
                .child_wire_id
                .to_node_id(),
            RefKind::Vertex => storage
                .vertex_ref(VertexRefId::from_ref_id(ref_id))
                .child_vertex_id
                .to_node_id(),
            RefKind::Solid => storage
                .solid_ref(SolidRefId::from_ref_id(ref_id))
                .child_solid_id
                .to_node_id(),
            RefKind::Child => storage
                .child_ref(ChildRefId::from_ref_id(ref_id))
                .child_node_id,
            RefKind::Occurrence => storage
                .occurrence_ref(OccurrenceRefId::from_ref_id(ref_id))
                .child_occurrence_id
                .to_node_id(),
        }
    }

    /// `Gen().LocalLocation` (`cxx:444-472`).
    pub fn local_location(&self, ref_id: RefId) -> TopLocLocation {
        if !self.is_valid(ref_id) {
            return TopLocLocation::identity();
        }
        let storage = self.graph.storage();
        match ref_id.kind {
            RefKind::Shell | RefKind::Face | RefKind::Wire | RefKind::Vertex | RefKind::Solid => {
                TopLocLocation::identity()
            }
            RefKind::Child => storage
                .child_ref(ChildRefId::from_ref_id(ref_id))
                .local_location
                .clone(),
            RefKind::Occurrence => storage
                .occurrence_ref(OccurrenceRefId::from_ref_id(ref_id))
                .local_location
                .clone(),
        }
    }

    /// `Gen().Orientation` (`cxx:476-502`).
    pub fn orientation(&self, ref_id: RefId) -> Orientation {
        if !self.is_valid(ref_id) {
            return Orientation::Forward;
        }
        let storage = self.graph.storage();
        let parity: ParityOrientation = match ref_id.kind {
            RefKind::Shell => {
                storage
                    .shell_ref(ShellRefId::from_ref_id(ref_id))
                    .orientation
            }
            RefKind::Face => {
                storage
                    .face_ref(FaceRefId::from_ref_id(ref_id))
                    .orientation
            }
            RefKind::Wire => {
                storage
                    .wire_ref(WireRefId::from_ref_id(ref_id))
                    .orientation
            }
            RefKind::Vertex => {
                storage
                    .vertex_ref(VertexRefId::from_ref_id(ref_id))
                    .orientation
            }
            RefKind::Solid => {
                storage
                    .solid_ref(SolidRefId::from_ref_id(ref_id))
                    .orientation
            }
            RefKind::Child => {
                storage
                    .child_ref(ChildRefId::from_ref_id(ref_id))
                    .orientation
            }
            RefKind::Occurrence => return Orientation::Forward,
        };
        parity.to_orientation()
    }
}
