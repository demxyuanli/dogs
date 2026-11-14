//! `BRepGraph_CacheDerivedState` — OwnGen-backed cache over derived queries.
//!
//! Source: `BRepGraph_CacheDerivedState.hxx` / `.cxx` (`Clear` `:250-269`,
//! `CopyFreshTo` `:273-364`, `ensureEdgeEntry` `:490-531`,
//! `ensureCoEdgeSameRangeEntry` `:535-617`, `IsDegenerated` `:621-629`,
//! `SameParameter` `:633-640`, `SameRange` `:645-652`, `IsClosed` `:657-665`,
//! `GetWireIsClosed` `:863-889`, `IsShellClosed` `:893-923`,
//! `SetWireIsClosed` `:935-946`).
//!
//! Compute paths live in [`super::derived_state`]; this module only caches.

use super::cache::{Cache, NodeEntry, CACHE_DERIVED_STATE_ID};
use super::copy_remap::CopyRemap;
use super::derived_state::{
    coedge_same_parameter, coedge_same_range, edge_geom_status, edge_is_closed,
    shell_closure_status, wire_is_closed, EdgeGeomStatus, ShellClosureStatus,
};
use super::graph::BRepGraph;
use super::layer_lock::OwnerId;
use super::node_id::NodeKind;
use super::storage::Storage;
use super::{CoEdgeId, EdgeId, ShellId, WireId};

#[derive(Clone, Default)]
struct EdgeCacheEntry {
    node: NodeEntry,
    status: Option<EdgeGeomStatus>,
    is_closed: bool,
}

#[derive(Clone, Default)]
struct CoEdgeCacheEntry {
    node: NodeEntry,
    same_range: Option<bool>,
    same_param: Option<bool>,
}

#[derive(Clone, Default)]
struct WireCacheEntry {
    node: NodeEntry,
    is_closed: Option<bool>,
}

#[derive(Clone, Default)]
struct ShellCacheEntry {
    node: NodeEntry,
    status: Option<ShellClosureStatus>,
}

/// `BRepGraph_CacheDerivedState` OwnGen cache (`hxx:33`).
#[derive(Clone, Default)]
pub struct CacheDerivedState {
    edge_entries: Vec<EdgeCacheEntry>,
    coedge_entries: Vec<CoEdgeCacheEntry>,
    wire_entries: Vec<WireCacheEntry>,
    shell_entries: Vec<ShellCacheEntry>,
}

impl CacheDerivedState {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Clear` (`cxx:250-269`).
    pub fn clear(&mut self) {
        for e in &mut self.edge_entries {
            *e = EdgeCacheEntry::default();
        }
        for e in &mut self.coedge_entries {
            *e = CoEdgeCacheEntry::default();
        }
        for e in &mut self.wire_entries {
            *e = WireCacheEntry::default();
        }
        for e in &mut self.shell_entries {
            *e = ShellCacheEntry::default();
        }
    }

    /// `CopyFreshTo` (`cxx:273-364`).
    pub fn copy_fresh_to(&self, copy: &mut CopyRemap<'_>) {
        let source_storage = copy.source_graph().storage();

        let mut edge_copies: Vec<(EdgeId, EdgeCacheEntry)> = Vec::new();
        for (i, entry) in self.edge_entries.iter().enumerate() {
            if entry.status.is_none() || !entry.node.is_fresh(source_storage) {
                continue;
            }
            let src = EdgeId::new(i as u32);
            edge_copies.push((src, entry.clone()));
        }
        let mut coedge_copies: Vec<(CoEdgeId, CoEdgeCacheEntry)> = Vec::new();
        for (i, entry) in self.coedge_entries.iter().enumerate() {
            if !entry.node.is_fresh(source_storage) {
                continue;
            }
            if entry.same_range.is_none() && entry.same_param.is_none() {
                continue;
            }
            let src = CoEdgeId::new(i as u32);
            coedge_copies.push((src, entry.clone()));
        }
        let mut wire_copies: Vec<(WireId, WireCacheEntry)> = Vec::new();
        for (i, entry) in self.wire_entries.iter().enumerate() {
            if entry.is_closed.is_none() || !entry.node.is_fresh(source_storage) {
                continue;
            }
            let src = WireId::new(i as u32);
            wire_copies.push((src, entry.clone()));
        }
        let mut shell_copies: Vec<(ShellId, ShellCacheEntry)> = Vec::new();
        for (i, entry) in self.shell_entries.iter().enumerate() {
            if entry.status.is_none() || !entry.node.is_fresh(source_storage) {
                continue;
            }
            let src = ShellId::new(i as u32);
            shell_copies.push((src, entry.clone()));
        }

        for (src, mut entry) in edge_copies {
            let dst_node = copy.target_node(src.to_node_id());
            if !dst_node.is_valid() || dst_node.kind != NodeKind::Edge {
                continue;
            }
            let dst = EdgeId::from_node_id(dst_node);
            if !dst.is_valid_in(copy.target_graph_const().storage().nb(NodeKind::Edge)) {
                continue;
            }
            let target = copy.target_graph();
            if !entry
                .node
                .bind_own_gen(target.storage(), dst.to_node_id())
            {
                continue;
            }
            let cache = target.cache_derived_state_mut();
            cache.ensure_edge_slot(dst.index as usize);
            cache.edge_entries[dst.index as usize] = entry;
        }

        for (src, mut entry) in coedge_copies {
            let dst_node = copy.target_node(src.to_node_id());
            if !dst_node.is_valid() || dst_node.kind != NodeKind::CoEdge {
                continue;
            }
            let dst = CoEdgeId::from_node_id(dst_node);
            if !dst.is_valid_in(copy.target_graph_const().storage().nb(NodeKind::CoEdge)) {
                continue;
            }
            let target = copy.target_graph();
            if !entry
                .node
                .bind_own_gen(target.storage(), dst.to_node_id())
            {
                continue;
            }
            let cache = target.cache_derived_state_mut();
            cache.ensure_coedge_slot(dst.index as usize);
            cache.coedge_entries[dst.index as usize] = entry;
        }

        for (src, mut entry) in wire_copies {
            let dst_node = copy.target_node(src.to_node_id());
            if !dst_node.is_valid() || dst_node.kind != NodeKind::Wire {
                continue;
            }
            let dst = WireId::from_node_id(dst_node);
            if !dst.is_valid_in(copy.target_graph_const().storage().nb(NodeKind::Wire)) {
                continue;
            }
            let target = copy.target_graph();
            if !entry
                .node
                .bind_own_gen(target.storage(), dst.to_node_id())
            {
                continue;
            }
            let cache = target.cache_derived_state_mut();
            cache.ensure_wire_slot(dst.index as usize);
            cache.wire_entries[dst.index as usize] = entry;
        }

        for (src, mut entry) in shell_copies {
            let dst_node = copy.target_node(src.to_node_id());
            if !dst_node.is_valid() || dst_node.kind != NodeKind::Shell {
                continue;
            }
            let dst = ShellId::from_node_id(dst_node);
            if !dst.is_valid_in(copy.target_graph_const().storage().nb(NodeKind::Shell)) {
                continue;
            }
            let target = copy.target_graph();
            if !entry
                .node
                .bind_own_gen(target.storage(), dst.to_node_id())
            {
                continue;
            }
            let cache = target.cache_derived_state_mut();
            cache.ensure_shell_slot(dst.index as usize);
            cache.shell_entries[dst.index as usize] = entry;
        }
    }

    /// `IsDegenerated` (`cxx:621-629`) via `ensureEdgeEntry`.
    pub fn is_degenerated(&mut self, graph: &BRepGraph, edge_id: EdgeId) -> bool {
        match self.ensure_edge_entry(graph, edge_id) {
            Some(e) => e.status == Some(EdgeGeomStatus::DegenerateOnSurface),
            None => false,
        }
    }

    /// `IsClosed` (`cxx:657-665`).
    pub fn is_closed(&mut self, graph: &BRepGraph, edge_id: EdgeId) -> bool {
        match self.ensure_edge_entry(graph, edge_id) {
            Some(e) => e.is_closed,
            None => false,
        }
    }

    /// `SameRange` (`cxx:645-652`).
    pub fn same_range(&mut self, graph: &BRepGraph, coedge_id: CoEdgeId) -> bool {
        match self.ensure_coedge_entry(graph, coedge_id, true, false) {
            Some(e) => e.same_range.unwrap_or(false),
            None => false,
        }
    }

    /// `SameParameter` (`cxx:633-640`).
    pub fn same_parameter(&mut self, graph: &BRepGraph, coedge_id: CoEdgeId) -> bool {
        match self.ensure_coedge_entry(graph, coedge_id, false, true) {
            Some(e) => e.same_param.unwrap_or(false),
            None => false,
        }
    }

    /// `GetWireIsClosed` (`cxx:863-889`).
    pub fn get_wire_is_closed(&mut self, graph: &BRepGraph, wire_id: WireId) -> Option<bool> {
        let storage = graph.storage();
        if wire_id.is_valid_in(storage.nb(NodeKind::Wire)) {
            let idx = wire_id.index as usize;
            if let Some(cached) = self.wire_entries.get(idx) {
                if cached.is_closed.is_some() && cached.node.is_fresh(storage) {
                    return cached.is_closed;
                }
            }
        }
        let closed = wire_is_closed(graph, wire_id);
        self.ensure_wire_slot(wire_id.index as usize);
        let entry = &mut self.wire_entries[wire_id.index as usize];
        if !entry.node.bind_own_gen(graph.storage(), wire_id.to_node_id()) {
            entry.node.reset();
            return None;
        }
        entry.is_closed = Some(closed);
        Some(closed)
    }

    /// `SetWireIsClosed` (`cxx:935-946`).
    pub fn set_wire_is_closed(&mut self, storage: &Storage, wire_id: WireId, closed: bool) {
        self.ensure_wire_slot(wire_id.index as usize);
        let entry = &mut self.wire_entries[wire_id.index as usize];
        if !entry.node.bind_own_gen(storage, wire_id.to_node_id()) {
            entry.node.reset();
            return;
        }
        entry.is_closed = Some(closed);
    }

    /// `IsShellClosed` (`cxx:893-923`).
    pub fn is_shell_closed(&mut self, graph: &BRepGraph, shell_id: ShellId) -> bool {
        let storage = graph.storage();
        if shell_id.is_valid_in(storage.nb(NodeKind::Shell)) {
            let idx = shell_id.index as usize;
            if let Some(cached) = self.shell_entries.get(idx) {
                if cached.status.is_some() && cached.node.is_fresh(storage) {
                    return cached.status == Some(ShellClosureStatus::Closed);
                }
            }
        }
        let status = shell_closure_status(graph, shell_id);
        self.ensure_shell_slot(shell_id.index as usize);
        let entry = &mut self.shell_entries[shell_id.index as usize];
        if entry.status.is_some() && entry.node.is_fresh(graph.storage()) {
            return entry.status == Some(ShellClosureStatus::Closed);
        }
        if !entry.node.bind_own_gen(graph.storage(), shell_id.to_node_id()) {
            entry.node.reset();
            return false;
        }
        entry.status = Some(status);
        status == ShellClosureStatus::Closed
    }

    fn ensure_edge_entry(
        &mut self,
        graph: &BRepGraph,
        edge_id: EdgeId,
    ) -> Option<EdgeCacheEntry> {
        let storage = graph.storage();
        if edge_id.is_valid_in(storage.nb(NodeKind::Edge)) {
            let idx = edge_id.index as usize;
            if let Some(cached) = self.edge_entries.get(idx) {
                if cached.status.is_some() && cached.node.is_fresh(storage) {
                    return Some(cached.clone());
                }
            }
        }
        if !edge_id.is_valid_in(storage.nb(NodeKind::Edge))
            || storage.is_node_removed(edge_id.to_node_id())
        {
            return None;
        }
        let status = edge_geom_status(graph, edge_id)?;
        let is_closed = edge_is_closed(graph, edge_id);
        self.ensure_edge_slot(edge_id.index as usize);
        let entry = &mut self.edge_entries[edge_id.index as usize];
        if entry.status.is_some() && entry.node.is_fresh(graph.storage()) {
            return Some(entry.clone());
        }
        entry.status = Some(status);
        entry.is_closed = is_closed;
        if !entry.node.bind_own_gen(graph.storage(), edge_id.to_node_id()) {
            entry.node.reset();
            return None;
        }
        Some(entry.clone())
    }

    fn ensure_coedge_entry(
        &mut self,
        graph: &BRepGraph,
        coedge_id: CoEdgeId,
        need_range: bool,
        need_param: bool,
    ) -> Option<CoEdgeCacheEntry> {
        let storage = graph.storage();
        if coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge)) {
            let idx = coedge_id.index as usize;
            if let Some(cached) = self.coedge_entries.get(idx) {
                if cached.node.is_fresh(storage)
                    && (!need_range || cached.same_range.is_some())
                    && (!need_param || cached.same_param.is_some())
                {
                    return Some(cached.clone());
                }
            }
        }
        if !coedge_id.is_valid_in(storage.nb(NodeKind::CoEdge))
            || storage.is_node_removed(coedge_id.to_node_id())
        {
            return None;
        }
        self.ensure_coedge_slot(coedge_id.index as usize);
        let mut entry = self.coedge_entries[coedge_id.index as usize].clone();
        if !entry.node.is_fresh(graph.storage()) {
            entry = CoEdgeCacheEntry::default();
        }
        // `cxx:572-581`: SameParameter may require SameRange first.
        if (need_range || need_param) && entry.same_range.is_none() {
            entry.same_range = Some(coedge_same_range(graph, coedge_id));
        }
        if need_param && entry.same_param.is_none() {
            entry.same_param = Some(coedge_same_parameter(graph, coedge_id));
        }
        if !entry
            .node
            .bind_own_gen(graph.storage(), coedge_id.to_node_id())
        {
            entry.node.reset();
            return None;
        }
        self.coedge_entries[coedge_id.index as usize] = entry.clone();
        Some(entry)
    }

    fn ensure_edge_slot(&mut self, index: usize) {
        if self.edge_entries.len() <= index {
            self.edge_entries.resize(index + 1, EdgeCacheEntry::default());
        }
    }

    fn ensure_coedge_slot(&mut self, index: usize) {
        if self.coedge_entries.len() <= index {
            self.coedge_entries
                .resize(index + 1, CoEdgeCacheEntry::default());
        }
    }

    fn ensure_wire_slot(&mut self, index: usize) {
        if self.wire_entries.len() <= index {
            self.wire_entries.resize(index + 1, WireCacheEntry::default());
        }
    }

    fn ensure_shell_slot(&mut self, index: usize) {
        if self.shell_entries.len() <= index {
            self.shell_entries
                .resize(index + 1, ShellCacheEntry::default());
        }
    }
}

impl Cache for CacheDerivedState {
    fn id(&self) -> OwnerId {
        CACHE_DERIVED_STATE_ID
    }

    fn name(&self) -> &str {
        "BRepGraph_CacheDerivedState"
    }

    fn clear(&mut self) {
        CacheDerivedState::clear(self);
    }

    fn copy_fresh_to(&self, copy: &mut CopyRemap<'_>) {
        CacheDerivedState::copy_fresh_to(self, copy);
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn std::any::Any {
        self
    }

    fn clone_box(&self) -> Box<dyn Cache> {
        Box::new(self.clone())
    }
}
