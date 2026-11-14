//! `BRepGraph_ParentExplorer` — stack-based upward hierarchy walker.
//!
//! Source: `BRepGraph_ParentExplorer.hxx` / `.cxx` (`startTraversal` `:168-184`,
//! `advance` `:264-352`, `nextParentFrame` `:441+`, emit helpers `:356-397`).
//! DirectParents / Recursive modes. Parent discovery reuses
//! `cascade::direct_parents` (same relation scans as TopoView reverse lists).

use occt_core::toploc::TopLocLocation;

use crate::abs::Orientation;

use super::cascade;
use super::graph::BRepGraph;
use super::node_id::{NodeId, NodeKind};
use super::ref_id::RefId;
use super::storage::Storage;

/// `ParentExplorer::LinkKind` (`hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ParentLinkKind {
    #[default]
    None,
    Reference,
    Structural,
}

/// `ParentExplorer::TraversalMode` (`hxx`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ParentTraversalMode {
    #[default]
    Recursive,
    DirectParents,
}

/// `ParentExplorer::Config` (`hxx`).
#[derive(Debug, Clone)]
pub struct ParentExplorerConfig {
    pub mode: ParentTraversalMode,
    pub target_kind: Option<NodeKind>,
    pub avoid_kind: Option<NodeKind>,
    pub emit_avoid_kind: bool,
}

impl Default for ParentExplorerConfig {
    fn default() -> Self {
        Self {
            mode: ParentTraversalMode::Recursive,
            target_kind: None,
            avoid_kind: None,
            emit_avoid_kind: false,
        }
    }
}

#[derive(Clone)]
struct StackFrame {
    node: NodeId,
    next_parent_idx: u32,
    step_to_child: i32,
    ref_to_child: RefId,
    acc_location: TopLocLocation,
    acc_orientation: Orientation,
}

/// `BRepGraph_ParentExplorer`.
pub struct ParentExplorer<'a> {
    graph: &'a BRepGraph,
    start: NodeId,
    config: ParentExplorerConfig,
    stack: Vec<StackFrame>,
    emit_index: i32,
    has_more: bool,
    current: NodeId,
    current_frame: i32,
    location: TopLocLocation,
    orientation: Orientation,
}

impl<'a> ParentExplorer<'a> {
    pub fn new(graph: &'a BRepGraph, node: NodeId, mut config: ParentExplorerConfig) -> Self {
        config.avoid_kind =
            normalize_avoid_kind(node, config.target_kind, config.avoid_kind);
        let mut explorer = Self {
            graph,
            start: node,
            config,
            stack: Vec::new(),
            emit_index: -1,
            has_more: false,
            current: NodeId::default(),
            current_frame: -1,
            location: TopLocLocation::identity(),
            orientation: Orientation::Forward,
        };
        explorer.start_traversal();
        explorer
    }

    pub fn recursive(graph: &'a BRepGraph, node: NodeId) -> Self {
        Self::new(graph, node, ParentExplorerConfig::default())
    }

    pub fn direct_parents(graph: &'a BRepGraph, node: NodeId) -> Self {
        let mut config = ParentExplorerConfig::default();
        config.mode = ParentTraversalMode::DirectParents;
        Self::new(graph, node, config)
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

    /// `CurrentChild` (`cxx:195-203`).
    pub fn current_child(&self) -> NodeId {
        if !self.has_more || self.current_frame <= 0 {
            return NodeId::default();
        }
        self.stack[(self.current_frame - 1) as usize].node
    }

    /// `CurrentLinkKind` (`cxx:207-215`).
    pub fn current_link_kind(&self) -> ParentLinkKind {
        if !self.has_more || self.current_frame < 0 {
            return ParentLinkKind::None;
        }
        if self.stack[self.current_frame as usize].step_to_child >= 0 {
            ParentLinkKind::Reference
        } else {
            ParentLinkKind::Structural
        }
    }

    /// `CurrentRef` (`cxx:219-238`) — returns cached ref when available.
    pub fn current_ref(&self) -> RefId {
        if !self.has_more || self.current_frame < 0 {
            return RefId::default();
        }
        let frame = &self.stack[self.current_frame as usize];
        if frame.step_to_child < 0 {
            return RefId::default();
        }
        frame.ref_to_child
    }

    /// `LeafLocation` (`cxx:242-246`).
    pub fn leaf_location(&self) -> TopLocLocation {
        if self.has_more && !self.stack.is_empty() {
            self.stack[0].acc_location.clone()
        } else {
            TopLocLocation::identity()
        }
    }

    /// `LeafOrientation` (`cxx:250-253`).
    pub fn leaf_orientation(&self) -> Orientation {
        if self.has_more && !self.stack.is_empty() {
            self.stack[0].acc_orientation
        } else {
            Orientation::Forward
        }
    }

    /// `IsCurrentBranchRoot` (`cxx:257-260`).
    pub fn is_current_branch_root(&self) -> bool {
        self.has_more && self.current_frame == self.branch_root_frame()
    }

    fn storage(&self) -> &Storage {
        self.graph.storage()
    }

    fn start_traversal(&mut self) {
        self.stack.clear();
        self.emit_index = -1;
        self.current_frame = -1;
        self.current = NodeId::default();
        self.location = TopLocLocation::identity();
        self.orientation = Orientation::Forward;
        self.has_more = false;
        if self.start.is_valid() {
            self.push_frame(StackFrame {
                node: self.start,
                next_parent_idx: 0,
                step_to_child: -1,
                ref_to_child: RefId::default(),
                acc_location: TopLocLocation::identity(),
                acc_orientation: Orientation::Forward,
            });
        }
        self.advance();
    }

    fn push_frame(&mut self, frame: StackFrame) {
        self.stack.push(frame);
    }

    fn pop_frame(&mut self) {
        self.stack.pop();
    }

    fn top_index(&self) -> Option<usize> {
        if self.stack.is_empty() {
            None
        } else {
            Some(self.stack.len() - 1)
        }
    }

    fn branch_root_frame(&self) -> i32 {
        if self.stack.is_empty() {
            -1
        } else {
            (self.stack.len() - 1) as i32
        }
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
        if self.matches_avoid(node) {
            return self.config.emit_avoid_kind;
        }
        self.matches_target(node)
    }

    fn prepare_current_branch(&mut self) {
        // AccLocation / AccOrientation stay as pushed; leaf is stack[0].
    }

    fn advance(&mut self) {
        self.has_more = false;
        self.current = NodeId::default();
        self.current_frame = -1;

        if self.config.mode == ParentTraversalMode::DirectParents {
            if self.stack.len() > 1 {
                self.pop_frame();
            }
            while !self.stack.is_empty() {
                let Some(parent_frame) = self.next_parent_frame_from_top() else {
                    self.pop_frame();
                    break;
                };
                self.push_frame(parent_frame);
                self.prepare_current_branch();
                let top = self.stack.len() - 1;
                if !self.should_emit(self.stack[top].node) {
                    self.pop_frame();
                    continue;
                }
                self.current_frame = top as i32;
                self.current = self.stack[top].node;
                self.location = self.stack[top].acc_location.clone();
                self.orientation = self.stack[top].acc_orientation;
                self.has_more = true;
                return;
            }
            return;
        }

        if self.emit_index >= 1 {
            if self.emit_next_from_current_branch() {
                return;
            }
            self.backtrack_after_branch_emission();
        }

        while !self.stack.is_empty() {
            if let Some(parent_frame) = self.next_parent_frame_from_top() {
                if self.matches_avoid(parent_frame.node) {
                    self.push_frame(parent_frame);
                    self.prepare_current_branch();
                    self.emit_index = 1;
                    if self.emit_next_from_current_branch() {
                        return;
                    }
                    self.pop_frame();
                    self.emit_index = -1;
                    continue;
                }
                self.push_frame(parent_frame);
                continue;
            }

            if self.stack.len() > 1 {
                self.prepare_current_branch();
                self.emit_index = 1;
                if self.emit_next_from_current_branch() {
                    return;
                }
                self.pop_frame();
                self.emit_index = -1;
                continue;
            }

            self.pop_frame();
        }
    }

    fn backtrack_after_branch_emission(&mut self) {
        self.emit_index = -1;
        while !self.stack.is_empty() {
            self.pop_frame();
            if self.stack.is_empty() {
                return;
            }
            // Probe whether more parents remain on the new top.
            let idx = self.stack[self.stack.len() - 1].next_parent_idx;
            let node = self.stack[self.stack.len() - 1].node;
            let parents = cascade::direct_parents(self.storage(), node);
            if (idx as usize) < parents.len() {
                return;
            }
        }
    }

    fn emit_next_from_current_branch(&mut self) -> bool {
        let top = self.stack.len() as i32;
        while self.emit_index >= 1 && self.emit_index <= top - 0 {
            if self.emit_index as usize >= self.stack.len() {
                break;
            }
            let frame_idx = self.emit_index;
            self.emit_index += 1;
            let frame = &self.stack[frame_idx as usize];
            if !self.should_emit(frame.node) {
                continue;
            }
            self.current_frame = frame_idx;
            self.current = frame.node;
            self.location = frame.acc_location.clone();
            self.orientation = frame.acc_orientation;
            self.has_more = true;
            return true;
        }
        false
    }

    /// `nextParentFrame` via `cascade::direct_parents` (`cxx:441+`).
    fn next_parent_frame_from_top(&mut self) -> Option<StackFrame> {
        let top = self.top_index()?;
        let child_node = self.stack[top].node;
        let parent_idx = self.stack[top].next_parent_idx;
        let parents = cascade::direct_parents(self.storage(), child_node);
        if (parent_idx as usize) >= parents.len() {
            self.stack[top].next_parent_idx = parent_idx + 1;
            return None;
        }
        let parent_node = parents[parent_idx as usize];
        self.stack[top].next_parent_idx = parent_idx + 1;

        // Structural link for CoEdge->Wire / Edge->CoEdge; otherwise Reference.
        let step_to_child = match (parent_node.kind, child_node.kind) {
            (NodeKind::CoEdge, NodeKind::Edge) | (NodeKind::Wire, NodeKind::CoEdge) => -1,
            (NodeKind::Occurrence, _) => -1,
            _ => parent_idx as i32,
        };

        Some(StackFrame {
            node: parent_node,
            next_parent_idx: 0,
            step_to_child,
            ref_to_child: RefId::default(),
            acc_location: self.stack[top].acc_location.clone(),
            acc_orientation: self.stack[top].acc_orientation,
        })
    }
}

fn normalize_avoid_kind(
    node: NodeId,
    target_kind: Option<NodeKind>,
    avoid_kind: Option<NodeKind>,
) -> Option<NodeKind> {
    let avoid = avoid_kind?;
    if !node.is_valid() {
        return avoid_kind;
    }
    let Some(target) = target_kind else {
        return avoid_kind;
    };
    if avoid == target {
        return None;
    }
    if !can_contain_target(target, avoid) {
        return None;
    }
    if node.kind == avoid || can_contain_target(avoid, node.kind) {
        Some(avoid)
    } else {
        None
    }
}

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

/// Collect direct parents via explorer.
pub fn collect_direct_parents(graph: &BRepGraph, node: NodeId) -> Vec<NodeId> {
    let mut out = Vec::new();
    let mut it = ParentExplorer::direct_parents(graph, node);
    while it.more() {
        out.push(it.current());
        it.next();
    }
    out
}

/// Collect recursive ancestor chain emissions.
pub fn collect_ancestors(graph: &BRepGraph, node: NodeId) -> Vec<NodeId> {
    let mut out = Vec::new();
    let mut it = ParentExplorer::recursive(graph, node);
    while it.more() {
        out.push(it.current());
        it.next();
    }
    out
}
