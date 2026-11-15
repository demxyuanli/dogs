//! `Interface_EntityList` (`Interface_EntityList.cxx`).

use super::entity_cluster::{EntityCluster, EntityHandle};
use super::entity_iterator::EntityIterator;

/// Compact entity list: single handle or EntityCluster chain (`cxx:22-26`).
#[derive(Clone, Default)]
pub struct EntityList {
    /// None = empty; Some without cluster = single entity; Some(cluster) = list.
    single: Option<EntityHandle>,
    cluster: Option<EntityCluster>,
}

impl std::fmt::Debug for EntityList {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("EntityList")
            .field("nb", &self.nb_entities())
            .finish()
    }
}

impl EntityList {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn clear(&mut self) {
        self.single = None;
        self.cluster = None;
    }

    /// `Append` (`cxx:36-58`).
    pub fn append(&mut self, ent: EntityHandle) {
        if self.single.is_none() && self.cluster.is_none() {
            self.single = Some(ent);
            return;
        }
        if let Some(c) = self.cluster.as_mut() {
            c.append(ent);
            return;
        }
        // Promote single entity to cluster.
        let first = self.single.take().unwrap();
        let mut c = EntityCluster::with_entity(first);
        c.append(ent);
        self.cluster = Some(c);
    }

    /// `Add` (`cxx:65-94`) — optimize full cluster by prepending new cluster.
    pub fn add(&mut self, ent: EntityHandle) {
        if self.single.is_none() && self.cluster.is_none() {
            self.single = Some(ent);
            return;
        }
        if let Some(c) = self.cluster.as_mut() {
            if c.is_local_full() {
                let old = std::mem::take(c);
                *c = EntityCluster::with_entity_next(ent, old);
            } else {
                c.append(ent);
            }
            return;
        }
        let first = self.single.take().unwrap();
        let mut c = EntityCluster::with_entity(first);
        c.append(ent);
        self.cluster = Some(c);
    }

    /// `Remove(ent)` (`cxx:100-120`).
    pub fn remove_entity(&mut self, ent: &EntityHandle) {
        if let Some(s) = &self.single {
            if Arc::ptr_eq(s, ent) {
                self.single = None;
            }
            return;
        }
        if let Some(c) = self.cluster.as_mut() {
            let empty = c.remove_entity(ent);
            if empty && !c.has_next() && c.nb_local() == 0 {
                self.cluster = None;
            }
        }
    }

    /// `Remove(num)` 1-based.
    pub fn remove_rank(&mut self, num: i32) {
        if let Some(s) = &self.single {
            let _ = s;
            if num == 1 {
                self.single = None;
            }
            return;
        }
        if let Some(c) = self.cluster.as_mut() {
            let _ = c.remove_rank(num);
            if c.nb_entities() == 0 {
                self.cluster = None;
            }
        }
    }

    pub fn nb_entities(&self) -> i32 {
        if self.single.is_some() {
            return 1;
        }
        self.cluster.as_ref().map(|c| c.nb_entities()).unwrap_or(0)
    }

    pub fn value(&self, num: i32) -> Option<&EntityHandle> {
        if let Some(s) = &self.single {
            return if num == 1 { Some(s) } else { None };
        }
        self.cluster.as_ref().and_then(|c| c.value(num))
    }

    pub fn set_value(&mut self, num: i32, ent: EntityHandle) {
        if self.single.is_some() {
            if num == 1 {
                self.single = Some(ent);
            }
            return;
        }
        if let Some(c) = self.cluster.as_mut() {
            c.set_value(num, ent);
        }
    }

    pub fn fill_iterator(&self, iter: &mut EntityIterator) {
        if let Some(s) = &self.single {
            iter.add(s.clone());
            return;
        }
        if let Some(c) = &self.cluster {
            let mut tmp = Vec::new();
            c.fill_iterator(&mut tmp);
            iter.add_list(&tmp);
        }
    }

    pub fn is_empty(&self) -> bool {
        self.nb_entities() == 0
    }
}

use std::sync::Arc;
