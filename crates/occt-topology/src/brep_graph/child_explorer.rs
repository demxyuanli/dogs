//! `BRepGraph_ChildExplorer` — stack-based downward hierarchy walker.
//!
//! Source: `BRepGraph_ChildExplorer.hxx` / `.cxx` (`startTraversal` `:291-354`,
//! `advance` `:365-776`, helpers `:855-912`). DirectChildren subset previously
//! lived only in `cascade::direct_children`; this module ports the full
//! Recursive / DirectChildren explorer with location/orientation accumulation.

use occt_core::toploc::TopLocLocation;

use crate::abs::Orientation;

use super::graph::BRepGraph;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::RefId;
use super::storage::Storage;
use super::{
    CoEdgeId, CompSolidId, CompoundId, EdgeId, FaceId, OccurrenceId, ProductId, ShellId, SolidId,
    WireId,
};

/// `ChildExplorer::LinkKind` (`hxx:63-68`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ChildLinkKind {
    #[default]
    None,
    Reference,
    Structural,
}

/// `ChildExplorer::TraversalMode` (`hxx:71-75`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ChildTraversalMode {
    #[default]
    Recursive,
    DirectChildren,
}

/// `ChildExplorer::Config` (`hxx:90-102`).
#[derive(Debug, Clone)]
pub struct ChildExplorerConfig {
    pub mode: ChildTraversalMode,
    pub target_kind: Option<NodeKind>,
    pub avoid_kind: Option<NodeKind>,
    pub emit_avoid_kind: bool,
    pub accumulate_location: bool,
    pub accumulate_orientation: bool,
    pub start_loc: TopLocLocation,
    pub start_ori: Orientation,
}

impl Default for ChildExplorerConfig {
    fn default() -> Self {
        Self {
            mode: ChildTraversalMode::Recursive,
            target_kind: None,
            avoid_kind: None,
            emit_avoid_kind: false,
            accumulate_location: true,
            accumulate_orientation: true,
            start_loc: TopLocLocation::identity(),
            start_ori: Orientation::Forward,
        }
    }
}

#[derive(Clone)]
struct StackFrame {
    node: NodeId,
    next_child_idx: u32,
    step_from_parent: i32,
    ref_id: RefId,
    acc_location: TopLocLocation,
    acc_orientation: Orientation,
}

/// `BRepGraph_ChildExplorer` (`hxx` / `cxx`).
pub struct ChildExplorer<'a> {
    graph: &'a BRepGraph,
    root: NodeId,
    config: ChildExplorerConfig,
    stack: Vec<StackFrame>,
    has_more: bool,
    current: NodeId,
    current_frame: i32,
    location: TopLocLocation,
    orientation: Orientation,
}

impl<'a> ChildExplorer<'a> {
    /// Preferred constructor (`cxx:137+` Config form).
    pub fn new(graph: &'a BRepGraph, root: NodeId, config: ChildExplorerConfig) -> Self {
        let mut explorer = Self {
            graph,
            root,
            config: config.clone(),
            stack: Vec::new(),
            has_more: false,
            current: NodeId::default(),
            current_frame: -1,
            location: config.start_loc.clone(),
            orientation: config.start_ori,
        };
        explorer.start_traversal(config.start_loc, config.start_ori);
        explorer
    }

    /// Recursive all-descendants (`cxx:150-156`).
    pub fn recursive(graph: &'a BRepGraph, root: NodeId) -> Self {
        Self::new(graph, root, ChildExplorerConfig::default())
    }

    /// Direct children only (`hxx DirectChildren`).
    pub fn direct_children(graph: &'a BRepGraph, root: NodeId) -> Self {
        let mut config = ChildExplorerConfig::default();
        config.mode = ChildTraversalMode::DirectChildren;
        Self::new(graph, root, config)
    }

    pub fn more(&self) -> bool {
        self.has_more
    }

    pub fn current(&self) -> NodeId {
        self.current
    }

    pub fn location(&self) -> &TopLocLocation {
        &self.location
    }

    pub fn orientation(&self) -> Orientation {
        self.orientation
    }

    pub fn next(&mut self) {
        self.advance();
    }

    /// `CurrentParent` (`cxx:791-800`).
    pub fn current_parent(&self) -> NodeId {
        if self.current_frame <= 0 {
            return NodeId::default();
        }
        self.stack[(self.current_frame - 1) as usize].node
    }

    /// `CurrentLinkKind` (`cxx:803-812`).
    pub fn current_link_kind(&self) -> ChildLinkKind {
        if self.current_frame <= 0 {
            return ChildLinkKind::None;
        }
        let frame = &self.stack[self.current_frame as usize];
        if frame.ref_id.is_valid() {
            ChildLinkKind::Reference
        } else if frame.step_from_parent >= 0 || matches!(frame.node.kind, NodeKind::CoEdge | NodeKind::Occurrence | NodeKind::Wire) {
            // Structural coedge/edge/occurrence links use step -1 with no RefId.
            if frame.ref_id.is_valid() {
                ChildLinkKind::Reference
            } else {
                ChildLinkKind::Structural
            }
        } else {
            ChildLinkKind::Structural
        }
    }

    /// `CurrentRef` (`cxx:815-835`).
    pub fn current_ref(&self) -> RefId {
        if self.current_frame < 0 {
            return RefId::default();
        }
        self.stack[self.current_frame as usize].ref_id
    }

    fn storage(&self) -> &Storage {
        self.graph.storage()
    }

    fn start_traversal(&mut self, start_loc: TopLocLocation, start_ori: Orientation) {
        self.stack.clear();
        self.has_more = false;
        self.current = NodeId::default();
        self.current_frame = -1;
        self.location = start_loc.clone();
        self.orientation = start_ori;

        if !self.root.is_valid() {
            return;
        }
        if self.matches_avoid(self.root) {
            if self.config.target_kind.is_some()
                && self.config.emit_avoid_kind
                && self.root.is_valid_in(self.storage().nb(self.root.kind))
                && !self.storage().is_node_removed(self.root)
            {
                self.push_frame(StackFrame {
                    node: self.root,
                    next_child_idx: 0,
                    step_from_parent: -1,
                    ref_id: RefId::default(),
                    acc_location: start_loc,
                    acc_orientation: start_ori,
                });
                self.set_current_from_frame(self.stack.len() as i32 - 1);
            }
            return;
        }
        if !self.root.is_valid_in(self.storage().nb(self.root.kind))
            || self.storage().is_node_removed(self.root)
        {
            return;
        }
        if self.config.target_kind.is_some() && self.matches_target(self.root) {
            self.push_frame(StackFrame {
                node: self.root,
                next_child_idx: 0,
                step_from_parent: -1,
                ref_id: RefId::default(),
                acc_location: start_loc,
                acc_orientation: start_ori,
            });
            self.set_current_from_frame(self.stack.len() as i32 - 1);
            return;
        }
        self.push_frame(StackFrame {
            node: self.root,
            next_child_idx: 0,
            step_from_parent: -1,
            ref_id: RefId::default(),
            acc_location: start_loc,
            acc_orientation: start_ori,
        });
        self.advance();
    }

    fn set_current_from_frame(&mut self, frame_index: i32) {
        self.current_frame = frame_index;
        let frame = &self.stack[frame_index as usize];
        self.current = frame.node;
        self.location = frame.acc_location.clone();
        self.orientation = frame.acc_orientation;
        self.has_more = true;
    }

    fn push_frame(&mut self, frame: StackFrame) {
        self.stack.push(frame);
    }

    fn pop_frame(&mut self) {
        self.stack.pop();
    }

    fn matches_target(&self, node: NodeId) -> bool {
        self.config
            .target_kind
            .map(|k| node.kind == k)
            .unwrap_or(true)
    }

    fn matches_avoid(&self, node: NodeId) -> bool {
        self.config.avoid_kind == Some(node.kind)
    }

    fn should_emit(&self, node: NodeId) -> bool {
        self.matches_target(node)
    }

    /// `shouldDescendFromCurrent` (`cxx:855-875`).
    fn should_descend_from_current(&self) -> bool {
        if self.config.mode != ChildTraversalMode::Recursive {
            return false;
        }
        if self.matches_avoid(self.current) && !self.config.emit_avoid_kind {
            return false;
        }
        if let Some(target) = self.config.target_kind {
            can_contain_target(self.current.kind, target)
        } else {
            can_have_children(self.current.kind)
        }
    }

    fn advance(&mut self) {
        if self.current_frame >= 0 {
            if self.current_frame == (self.stack.len() as i32 - 1)
                && !self.should_descend_from_current()
            {
                self.pop_frame();
            }
            self.current_frame = -1;
        }
        self.has_more = false;

        while !self.stack.is_empty() {
            let top = self.stack.len() - 1;
            let idx = self.stack[top].next_child_idx;
            let parent_node = self.stack[top].node;
            let acc_loc = self.stack[top].acc_location.clone();
            let acc_ori = self.stack[top].acc_orientation;
            let parent_ref = self.stack[top].ref_id;

            let mut child_node = NodeId::default();
            let mut child_loc = acc_loc.clone();
            let mut child_ori = acc_ori;
            let mut step_idx = idx as i32;
            let mut cached_ref = RefId::default();

            match parent_node.kind {
                NodeKind::Compound => {
                    let rel = &self.storage().compound_relations(CompoundId::new(parent_node.index));
                    let mut i = idx;
                    while (i as usize) < rel.child_ref_ids.len() {
                        let ref_id = rel.child_ref_ids[i as usize];
                        if !self.storage().is_ref_removed(ref_id.to_ref_id()) {
                            child_node = self.storage().child_ref(ref_id).child_node_id;
                            step_idx = i as i32;
                            cached_ref = ref_id.to_ref_id();
                            let entry = self.storage().child_ref(ref_id);
                            if self.config.accumulate_location {
                                child_loc = acc_loc.multiplied(&entry.local_location);
                            }
                            if self.config.accumulate_orientation {
                                child_ori = Orientation::compose(
                                    acc_ori,
                                    entry.orientation.to_orientation(),
                                );
                            }
                            break;
                        }
                        i += 1;
                    }
                    self.stack[top].next_child_idx = i + 1;
                }
                NodeKind::CompSolid => {
                    let rel =
                        &self.storage().compsolid_relations(CompSolidId::new(parent_node.index));
                    let mut i = idx;
                    while (i as usize) < rel.solid_ref_ids.len() {
                        let ref_id = rel.solid_ref_ids[i as usize];
                        if !self.storage().is_ref_removed(ref_id.to_ref_id()) {
                            child_node =
                                self.storage().solid_ref(ref_id).child_solid_id.to_node_id();
                            step_idx = i as i32;
                            cached_ref = ref_id.to_ref_id();
                            let ori = self.storage().solid_ref(ref_id).orientation;
                            if self.config.accumulate_orientation {
                                child_ori =
                                    Orientation::compose(acc_ori, ori.to_orientation());
                            }
                            break;
                        }
                        i += 1;
                    }
                    self.stack[top].next_child_idx = i + 1;
                }
                NodeKind::Solid => {
                    let rel = &self.storage().solid_relations(SolidId::new(parent_node.index));
                    let mut i = idx;
                    while (i as usize) < rel.shell_ref_ids.len() {
                        let ref_id = rel.shell_ref_ids[i as usize];
                        if !self.storage().is_ref_removed(ref_id.to_ref_id()) {
                            child_node =
                                self.storage().shell_ref(ref_id).child_shell_id.to_node_id();
                            step_idx = i as i32;
                            cached_ref = ref_id.to_ref_id();
                            let ori = self.storage().shell_ref(ref_id).orientation;
                            if self.config.accumulate_orientation {
                                child_ori =
                                    Orientation::compose(acc_ori, ori.to_orientation());
                            }
                            break;
                        }
                        i += 1;
                    }
                    self.stack[top].next_child_idx = i + 1;
                }
                NodeKind::Shell => {
                    let rel = &self.storage().shell_relations(ShellId::new(parent_node.index));
                    let mut i = idx;
                    while (i as usize) < rel.face_ref_ids.len() {
                        let ref_id = rel.face_ref_ids[i as usize];
                        if !self.storage().is_ref_removed(ref_id.to_ref_id()) {
                            child_node =
                                self.storage().face_ref(ref_id).child_face_id.to_node_id();
                            step_idx = i as i32;
                            cached_ref = ref_id.to_ref_id();
                            let ori = self.storage().face_ref(ref_id).orientation;
                            if self.config.accumulate_orientation {
                                child_ori =
                                    Orientation::compose(acc_ori, ori.to_orientation());
                            }
                            break;
                        }
                        i += 1;
                    }
                    self.stack[top].next_child_idx = i + 1;
                }
                NodeKind::Face => {
                    let rel = &self.storage().face_relations(FaceId::new(parent_node.index));
                    let mut i = idx;
                    while (i as usize) < rel.wire_ref_ids.len() {
                        let ref_id = rel.wire_ref_ids[i as usize];
                        if !self.storage().is_ref_removed(ref_id.to_ref_id()) {
                            child_node =
                                self.storage().wire_ref(ref_id).child_wire_id.to_node_id();
                            step_idx = i as i32;
                            cached_ref = ref_id.to_ref_id();
                            let ori = self.storage().wire_ref(ref_id).orientation;
                            if self.config.accumulate_orientation {
                                child_ori =
                                    Orientation::compose(acc_ori, ori.to_orientation());
                            }
                            break;
                        }
                        i += 1;
                    }
                    self.stack[top].next_child_idx = i + 1;
                }
                NodeKind::Wire => {
                    let rel = &self.storage().wire_relations(WireId::new(parent_node.index));
                    let mut i = idx;
                    while (i as usize) < rel.coedge_ids.len() {
                        let ce = rel.coedge_ids[i as usize];
                        if ce.is_valid_in(self.storage().nb(NodeKind::CoEdge))
                            && !self.storage().is_node_removed(ce.to_node_id())
                        {
                            child_node = ce.to_node_id();
                            step_idx = -1;
                            break;
                        }
                        i += 1;
                    }
                    self.stack[top].next_child_idx = i + 1;
                }
                NodeKind::Edge => {
                    let edge = *self.storage().edge(EdgeId::new(parent_node.index));
                    let mut i = idx;
                    while i < 2 {
                        let vref = if i == 0 {
                            edge.start_vertex_ref_id
                        } else {
                            edge.end_vertex_ref_id
                        };
                        if vref.is_valid()
                            && vref.is_valid_in(self.storage().nb_vertex_refs())
                            && !self.storage().is_ref_removed(vref.to_ref_id())
                        {
                            child_node =
                                self.storage().vertex_ref(vref).child_vertex_id.to_node_id();
                            step_idx = i as i32;
                            cached_ref = vref.to_ref_id();
                            let ori = self.storage().vertex_ref(vref).orientation;
                            if self.config.accumulate_orientation {
                                child_ori =
                                    Orientation::compose(acc_ori, ori.to_orientation());
                            }
                            break;
                        }
                        i += 1;
                    }
                    self.stack[top].next_child_idx = i + 1;
                }
                NodeKind::CoEdge => {
                    if idx == 0 {
                        let ce = self.storage().coedge(CoEdgeId::new(parent_node.index));
                        if !self.storage().is_node_removed(parent_node) && ce.child_edge_id.is_valid()
                        {
                            child_node = ce.child_edge_id.to_node_id();
                            step_idx = -1;
                            if self.config.accumulate_orientation {
                                child_ori = Orientation::compose(
                                    acc_ori,
                                    ce.orientation.to_orientation(),
                                );
                            }
                        }
                    }
                    self.stack[top].next_child_idx = 1;
                }
                NodeKind::Occurrence => {
                    if idx == 0 {
                        let occ =
                            self.storage().occurrence(OccurrenceId::new(parent_node.index));
                        if !self.storage().is_node_removed(parent_node) && occ.child_node_id.is_valid()
                        {
                            child_node = occ.child_node_id;
                            step_idx = -1;
                            if self.config.accumulate_location && !parent_ref.is_valid() {
                                for i in 0..self.storage().nb_occurrence_refs() {
                                    let or_id = super::ref_id::OccurrenceRefId::new(i);
                                    if self.storage().is_ref_removed(or_id.to_ref_id()) {
                                        continue;
                                    }
                                    let entry = self.storage().occurrence_ref(or_id);
                                    if entry.child_occurrence_id
                                        == OccurrenceId::new(parent_node.index)
                                    {
                                        child_loc = acc_loc.multiplied(&entry.local_location);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    self.stack[top].next_child_idx = 1;
                }
                NodeKind::Product => {
                    let rel = &self.storage().product_relations(ProductId::new(parent_node.index));
                    let mut active = 0u32;
                    let mut found = false;
                    for &occ_ref in &rel.occurrence_ref_ids {
                        if self.storage().is_ref_removed(occ_ref.to_ref_id()) {
                            continue;
                        }
                        let entry = self.storage().occurrence_ref(occ_ref);
                        let child_occ = entry.child_occurrence_id;
                        if !child_occ.is_valid_in(self.storage().nb(NodeKind::Occurrence))
                            || self.storage().is_node_removed(child_occ.to_node_id())
                        {
                            continue;
                        }
                        if active == idx {
                            child_node = child_occ.to_node_id();
                            step_idx = idx as i32;
                            cached_ref = occ_ref.to_ref_id();
                            if self.config.accumulate_location {
                                child_loc = acc_loc.multiplied(&entry.local_location);
                            }
                            found = true;
                            break;
                        }
                        active += 1;
                    }
                    let _ = found;
                    self.stack[top].next_child_idx = idx + 1;
                }
                _ => {
                    self.stack[top].next_child_idx = 0;
                }
            }

            if !child_node.is_valid() {
                self.pop_frame();
                continue;
            }

            if self.matches_avoid(child_node) {
                if self.config.emit_avoid_kind
                    && child_node.is_valid_in(self.storage().nb(child_node.kind))
                    && !self.storage().is_node_removed(child_node)
                {
                    self.push_frame(StackFrame {
                        node: child_node,
                        next_child_idx: 0,
                        step_from_parent: step_idx,
                        ref_id: cached_ref,
                        acc_location: child_loc,
                        acc_orientation: child_ori,
                    });
                    self.set_current_from_frame(self.stack.len() as i32 - 1);
                    return;
                }
                continue;
            }

            if self.should_emit(child_node) {
                if !child_node.is_valid_in(self.storage().nb(child_node.kind))
                    || self.storage().is_node_removed(child_node)
                {
                    continue;
                }
                self.push_frame(StackFrame {
                    node: child_node,
                    next_child_idx: 0,
                    step_from_parent: step_idx,
                    ref_id: cached_ref,
                    acc_location: child_loc,
                    acc_orientation: child_ori,
                });
                self.set_current_from_frame(self.stack.len() as i32 - 1);
                return;
            }

            if !child_node.is_valid_in(self.storage().nb(child_node.kind))
                || self.storage().is_node_removed(child_node)
            {
                continue;
            }

            if self.config.mode == ChildTraversalMode::Recursive
                && ((self.config.target_kind.is_some()
                    && can_contain_target(child_node.kind, self.config.target_kind.unwrap()))
                    || (self.config.target_kind.is_none() && can_have_children(child_node.kind)))
            {
                self.push_frame(StackFrame {
                    node: child_node,
                    next_child_idx: 0,
                    step_from_parent: step_idx,
                    ref_id: cached_ref,
                    acc_location: child_loc,
                    acc_orientation: child_ori,
                });
            }
        }
    }
}

/// `canContainTarget` (`cxx:897-903` + anonymous helper `:26-67`).
fn can_contain_target(parent: NodeKind, target: NodeKind) -> bool {
    match parent {
        NodeKind::Product | NodeKind::Occurrence => {
            target == NodeKind::Occurrence
                || target == NodeKind::Product
                || target.is_topology()
        }
        NodeKind::Compound => target.is_topology(),
        NodeKind::CompSolid => matches!(
            target,
            NodeKind::Solid
                | NodeKind::Shell
                | NodeKind::Face
                | NodeKind::Wire
                | NodeKind::CoEdge
                | NodeKind::Edge
                | NodeKind::Vertex
        ),
        NodeKind::Solid => matches!(
            target,
            NodeKind::Shell
                | NodeKind::Face
                | NodeKind::Wire
                | NodeKind::CoEdge
                | NodeKind::Edge
                | NodeKind::Vertex
        ),
        NodeKind::Shell => matches!(
            target,
            NodeKind::Face | NodeKind::Wire | NodeKind::CoEdge | NodeKind::Edge | NodeKind::Vertex
        ),
        NodeKind::Face => {
            matches!(
                target,
                NodeKind::Wire | NodeKind::CoEdge | NodeKind::Edge | NodeKind::Vertex
            )
        }
        NodeKind::Wire => {
            matches!(target, NodeKind::CoEdge | NodeKind::Edge | NodeKind::Vertex)
        }
        NodeKind::CoEdge => matches!(target, NodeKind::Edge | NodeKind::Vertex),
        NodeKind::Edge => target == NodeKind::Vertex,
        NodeKind::Vertex => false,
    }
}

/// `canHaveChildren` (`cxx:905-910`).
fn can_have_children(kind: NodeKind) -> bool {
    !matches!(kind, NodeKind::Vertex)
}

/// Collect all recursive descendants (convenience over explorer).
pub fn collect_descendants(graph: &BRepGraph, root: NodeId) -> Vec<NodeId> {
    let mut out = Vec::new();
    let mut it = ChildExplorer::recursive(graph, root);
    while it.more() {
        out.push(it.current());
        it.next();
    }
    out
}

/// Collect direct children via explorer (parity with `cascade::direct_children`
/// plus Product/Occurrence).
pub fn collect_direct_children(graph: &BRepGraph, root: NodeId) -> Vec<NodeId> {
    let mut out = Vec::new();
    let mut it = ChildExplorer::direct_children(graph, root);
    while it.more() {
        out.push(it.current());
        it.next();
    }
    out
}
