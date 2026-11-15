//! Model-table stand-in for `Interface_Graph` / `Interface_EntityIterator`.
//!
//! Full `Interface_Graph` (sharing / roots / ModeStat map) is not ported yet.
//! Call sites that need Graph-only services cite the OCCT source and return
//! empty / identity results — no invented heuristics.

use std::collections::HashSet;
use std::sync::Arc;

use super::model::InterfaceModel;

/// 1-based model entity number (`Interface_InterfaceModel::Number`).
pub type EntityId = i32;

/// `Interface_EntityIterator` — ordered entity ids, uniqueness optional.
#[derive(Debug, Clone, Default)]
pub struct EntityIterator {
    items: Vec<EntityId>,
    cursor: usize,
}

impl EntityIterator {
    pub fn new() -> Self {
        Self::default()
    }

    /// `GetOneItem` / `AddItem`.
    pub fn add_item(&mut self, id: EntityId) {
        if id > 0 {
            self.items.push(id);
        }
    }

    pub fn get_one_item(&mut self, id: EntityId) {
        self.add_item(id);
    }

    pub fn clear(&mut self) {
        self.items.clear();
        self.cursor = 0;
    }

    pub fn nb_entities(&self) -> i32 {
        self.items.len() as i32
    }

    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    pub fn start(&mut self) {
        self.cursor = 0;
    }

    pub fn more(&self) -> bool {
        self.cursor < self.items.len()
    }

    pub fn next(&mut self) {
        self.cursor += 1;
    }

    pub fn value(&self) -> EntityId {
        self.items[self.cursor]
    }

    pub fn items(&self) -> &[EntityId] {
        &self.items
    }

    /// Unique by id (map flatten used by `Selection::UniqueResult`).
    pub fn unique(self) -> Self {
        let mut seen = HashSet::new();
        let mut out = EntityIterator::new();
        for id in self.items {
            if seen.insert(id) {
                out.add_item(id);
            }
        }
        out
    }

    pub fn from_ids(ids: impl IntoIterator<Item = EntityId>) -> Self {
        let mut it = Self::new();
        for id in ids {
            it.add_item(id);
        }
        it
    }

    pub fn contains(&self, id: EntityId) -> bool {
        self.items.contains(&id)
    }
}

/// Lightweight graph view over an [`InterfaceModel`].
///
/// `Interface_Graph::Size` / `Model` / `ModeStat` are available. Sharing walks
/// (`Shareds`, `RootEntities`, `GetFromEntity`) remain UNPORTED.
#[derive(Clone)]
pub struct GraphView {
    model: Arc<dyn InterfaceModel>,
    mode_stat: bool,
}

impl GraphView {
    pub fn new(model: Arc<dyn InterfaceModel>) -> Self {
        Self {
            model,
            mode_stat: false,
        }
    }

    pub fn with_mode_stat(mut self, mode_stat: bool) -> Self {
        self.mode_stat = mode_stat;
        self
    }

    pub fn model(&self) -> &Arc<dyn InterfaceModel> {
        &self.model
    }

    /// `Interface_Graph::Size` — entity count.
    pub fn size(&self) -> i32 {
        self.model.nb_entities()
    }

    /// `Interface_Graph::ModeStat`.
    pub fn mode_stat(&self) -> bool {
        self.mode_stat
    }

    /// `Interface_Graph::EntityNumber` identity: the id is the number.
    pub fn entity_number(&self, id: EntityId) -> EntityId {
        id
    }

    /// All model entities (`Interface_InterfaceModel::Entities`).
    pub fn model_entities(&self) -> EntityIterator {
        let mut it = EntityIterator::new();
        let nb = self.model.nb_entities();
        for n in 1..=nb {
            it.add_item(n);
        }
        it
    }

    /// `Interface_Graph::RootEntities` — needs sharing graph.
    ///
    /// UNPORTED: `Interface_Graph.cxx` RootEntities; returns empty until Graph
    /// sharing is available.
    pub fn root_entities(&self) -> EntityIterator {
        // UNPORTED: Interface_Graph::RootEntities (Interface_Graph.cxx)
        EntityIterator::new()
    }
}
