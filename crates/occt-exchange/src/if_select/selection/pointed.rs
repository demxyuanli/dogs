//! `IFSelect_SelectPointed` (`IFSelect_SelectPointed.hxx` / `.cxx`).

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};

use super::iterator::SelectionIterator;
use super::select_base::fill_iterator_empty;
use super::selection::Selection;

/// `IFSelect_SelectPointed`.
#[derive(Debug, Clone, Default)]
pub struct SelectPointed {
    items: Vec<EntityId>,
    set: bool,
}

impl SelectPointed {
    pub fn new() -> Self {
        Self::default()
    }

    /// `Clear` (`cxx:31-35`).
    pub fn clear(&mut self) {
        self.items.clear();
        self.set = false;
    }

    /// `IsSet` (`cxx:37-40`).
    pub fn is_set(&self) -> bool {
        self.set
    }

    /// `SetEntity` (`cxx:42-51`).
    pub fn set_entity(&mut self, item: Option<EntityId>) {
        self.items.clear();
        self.set = true;
        if let Some(id) = item {
            if id > 0 {
                self.items.push(id);
            }
        }
    }

    /// `SetList` (`cxx:53-67`).
    pub fn set_list(&mut self, list: &[EntityId]) {
        self.items.clear();
        self.set = true;
        self.items.extend(list.iter().copied().filter(|&id| id > 0));
    }

    /// `Add` (`cxx:71-87`).
    pub fn add(&mut self, item: EntityId) -> bool {
        if item <= 0 {
            return false;
        }
        if self.items.contains(&item) {
            return false;
        }
        self.items.push(item);
        self.set = true;
        true
    }

    /// `Remove` (`cxx:89-104`).
    pub fn remove(&mut self, item: EntityId) -> bool {
        if item <= 0 {
            return false;
        }
        if let Some(pos) = self.items.iter().position(|&x| x == item) {
            self.items.remove(pos);
            return true;
        }
        // OCCT returns true even when not found (`cxx:103`).
        true
    }

    /// `Toggle` (`cxx:106-129`).
    pub fn toggle(&mut self, item: EntityId) -> bool {
        if item <= 0 {
            return false;
        }
        if let Some(pos) = self.items.iter().position(|&x| x == item) {
            self.items.remove(pos);
            false
        } else {
            self.items.push(item);
            true
        }
    }

    /// `Rank` — 1-based, 0 if absent.
    pub fn rank(&self, item: EntityId) -> i32 {
        self.items
            .iter()
            .position(|&x| x == item)
            .map(|i| (i + 1) as i32)
            .unwrap_or(0)
    }

    pub fn items(&self) -> &[EntityId] {
        &self.items
    }
}

impl Selection for SelectPointed {
    /// `RootResult` — pointed list, filtered to entities present in the model.
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let nb = g.size();
        let mut out = EntityIterator::new();
        for &id in &self.items {
            if id > 0 && id <= nb {
                out.add_item(id);
            }
        }
        out
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        fill_iterator_empty(iter);
    }

    fn label(&self) -> String {
        "Pointed Entities".to_string()
    }
}
