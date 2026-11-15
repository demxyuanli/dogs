//! `Interface_EntityIterator` (`Interface_EntityIterator.cxx`).

use super::entity_cluster::EntityHandle;

/// Ordered list of entities with cursor (`Interface_EntityIterator`).
#[derive(Debug, Clone, Default)]
pub struct EntityIterator {
    ents: Vec<EntityHandle>,
    curr: usize,
}

impl EntityIterator {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.ents.clear();
        self.curr = 0;
    }

    pub fn add(&mut self, ent: EntityHandle) {
        self.ents.push(ent);
    }

    pub fn add_list(&mut self, list: &[EntityHandle]) {
        self.ents.extend(list.iter().cloned());
    }

    pub fn get_one_item(&mut self, ent: EntityHandle) {
        self.clear();
        self.add(ent);
    }

    pub fn nb_entities(&self) -> usize {
        self.ents.len()
    }

    pub fn start(&mut self) {
        self.curr = 0;
    }

    pub fn more(&self) -> bool {
        self.curr < self.ents.len()
    }

    pub fn next(&mut self) {
        self.curr += 1;
    }

    pub fn value(&self) -> Option<&EntityHandle> {
        self.ents.get(self.curr)
    }

    pub fn content(&self) -> &[EntityHandle] {
        &self.ents
    }

    /// Select entities matching a predicate (SelectType residual).
    pub fn select_where(&self, pred: impl Fn(&EntityHandle) -> bool) -> Self {
        let mut out = Self::new();
        for e in &self.ents {
            if pred(e) {
                out.add(e.clone());
            }
        }
        out
    }
}
