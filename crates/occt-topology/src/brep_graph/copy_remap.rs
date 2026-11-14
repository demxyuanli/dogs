//! `BRepGraph_CopyRemap` — layer copy context over ItemId.
//!
//! Source: `BRepGraph_CopyRemap.hxx` / `.cxx`.

use std::collections::HashMap;

use super::graph::BRepGraph;
use super::item_id::ItemId;
use super::node_id::NodeId;
use super::uid::ItemUid;

/// `BRepGraph_CopyRemap::Mode`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CopyMode {
    Copy = 0,
    Compact = 1,
}

/// `BRepGraph_CopyRemap::MappingKind`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MappingKind {
    Explicit = 0,
    Identity = 1,
}

/// `BRepGraph_CopyRemap` (`hxx`) — ItemId remap context.
///
/// Compact in-place (`LayerRegistry::CopyLayersTo` Compact) uses
/// [`Self::compact_in_place`]: source equals target, so `source` is `None`
/// and [`Self::source_graph`] reads through the target (OCCT same-graph
/// pointer).
pub struct CopyRemap<'a> {
    /// `None` means source graph is the target (Compact in-place).
    source: Option<&'a BRepGraph>,
    target: &'a mut BRepGraph,
    item_remap: Option<&'a HashMap<ItemId, ItemId>>,
    mode: CopyMode,
    mapping_kind: MappingKind,
}

impl<'a> CopyRemap<'a> {
    /// Explicit item remap constructor (`cxx:21-31`).
    pub fn with_map(
        source: &'a BRepGraph,
        target: &'a mut BRepGraph,
        item_remap: &'a HashMap<ItemId, ItemId>,
        mode: CopyMode,
    ) -> Self {
        Self {
            source: Some(source),
            target,
            item_remap: Some(item_remap),
            mode,
            mapping_kind: MappingKind::Explicit,
        }
    }

    /// Identity-mapping constructor (`cxx:35-45`).
    pub fn identity(source: &'a BRepGraph, target: &'a mut BRepGraph, mode: CopyMode) -> Self {
        Self {
            source: Some(source),
            target,
            item_remap: None,
            mode,
            mapping_kind: MappingKind::Identity,
        }
    }

    /// Compact in-place remap (`LayerRegistry.cxx:411`) — source == target.
    pub fn compact_in_place(
        target: &'a mut BRepGraph,
        item_remap: &'a HashMap<ItemId, ItemId>,
    ) -> Self {
        Self {
            source: None,
            target,
            item_remap: Some(item_remap),
            mode: CopyMode::Compact,
            mapping_kind: MappingKind::Explicit,
        }
    }

    pub fn copy_mode(&self) -> CopyMode {
        self.mode
    }

    pub fn is_compact(&self) -> bool {
        self.mode == CopyMode::Compact
    }

    pub fn source_graph(&self) -> &BRepGraph {
        self.source.unwrap_or(self.target)
    }

    pub fn target_graph(&mut self) -> &mut BRepGraph {
        self.target
    }

    pub fn target_graph_const(&self) -> &BRepGraph {
        self.target
    }

    /// `TargetItem` (`cxx:49-64`).
    pub fn target_item(&self, source: ItemId) -> ItemId {
        if !source.is_valid() {
            return ItemId::invalid();
        }
        match self.mapping_kind {
            MappingKind::Identity => source,
            MappingKind::Explicit => self
                .item_remap
                .and_then(|m| m.get(&source).copied())
                .unwrap_or_default(),
        }
    }

    /// `TargetItemOrInvalid` (`cxx:68-72`).
    pub fn target_item_or_invalid(&self, source: ItemId) -> ItemId {
        self.target_item(source)
    }

    /// `HasTargetItem` (`cxx:76-79`).
    pub fn has_target_item(&self, source: ItemId) -> bool {
        self.target_item(source).is_valid()
    }

    /// Node convenience over `TargetItem`.
    pub fn target_node(&self, source: NodeId) -> NodeId {
        self.target_item(ItemId::from_node(source)).node_id()
    }

    pub fn has_target_node(&self, source: NodeId) -> bool {
        self.target_node(source).is_valid()
    }

    /// `SourceUID` (`cxx:83-86`).
    pub fn source_uid(&self, source: ItemId) -> ItemUid {
        self.source_graph().uids().of_item(source)
    }

    /// `TargetUID` (`cxx:90-93`).
    pub fn target_uid(&self, target: ItemId) -> ItemUid {
        self.target.uids().of_item(target)
    }

    /// `TargetUIDFromSource` (`cxx:97-101`).
    pub fn target_uid_from_source(&self, source: ItemId) -> ItemUid {
        self.target_uid(self.target_item_or_invalid(source))
    }
}
