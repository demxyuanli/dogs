//! `IFSelect_SelectExplore` (`IFSelect_SelectExplore.hxx` / `.cxx`).

use std::collections::HashSet;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};

use super::deduct::SelectDeductState;
use super::iterator::SelectionIterator;
use super::selection::Selection;

/// State for SelectExplore (`thelevel` + deduct).
pub struct SelectExploreState {
    pub deduct: SelectDeductState,
    pub level: i32,
}

impl SelectExploreState {
    pub fn new(level: i32) -> Self {
        Self {
            deduct: SelectDeductState::default(),
            level,
        }
    }

    pub fn level(&self) -> i32 {
        self.level
    }

    /// `RootResult` (`cxx:35-120`) — IndexedMap BFS over Explore.
    pub fn root_result_with<F>(&self, g: &GraphView, mut explore: F) -> EntityIterator
    where
        F: FnMut(i32, EntityId, &GraphView, &mut EntityIterator) -> bool,
    {
        let nb = g.size();
        let mut entrees: Vec<EntityId> = Vec::with_capacity(nb as usize);
        let mut entree_set: HashSet<EntityId> = HashSet::new();
        let mut result: Vec<EntityId> = Vec::new();
        let mut result_set: HashSet<EntityId> = HashSet::new();

        let mut input = self.deduct.input_result(g);
        input.start();
        while input.more() {
            let v = input.value();
            if entree_set.insert(v) {
                entrees.push(v);
            }
            input.next();
        }
        let mut level = 1i32;
        let mut ilev = entrees.len();

        let mut i = 0usize;
        while i < entrees.len() {
            if i as i32 > nb {
                break;
            }
            if i >= ilev {
                level += 1;
                if level > self.level && self.level > 0 {
                    break;
                }
                ilev = entrees.len();
            }
            let ent = entrees[i];
            i += 1;
            if ent <= 0 {
                continue;
            }
            let mut exp = EntityIterator::new();
            if !explore(level, ent, g, &mut exp) {
                continue;
            }
            if exp.nb_entities() == 0 {
                if result_set.insert(ent) {
                    result.push(ent);
                }
            } else if level == self.level {
                exp.start();
                while exp.more() {
                    let v = exp.value();
                    if result_set.insert(v) {
                        result.push(v);
                    }
                    exp.next();
                }
            } else {
                exp.start();
                while exp.more() {
                    let v = exp.value();
                    if entree_set.insert(v) {
                        entrees.push(v);
                    }
                    exp.next();
                }
            }
        }

        EntityIterator::from_ids(result)
    }

    pub fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.deduct.fill_iterator(iter);
    }

    /// `Label` (`cxx:122-137`).
    pub fn label_with(&self, explore_label: &str) -> String {
        let prefix = if self.level == 0 {
            "(Recursive)".to_string()
        } else if self.level > 0 {
            format!("(Level {})", self.level)
        } else {
            String::new()
        };
        format!("{prefix}{explore_label}")
    }
}

/// `IFSelect_SelectExplore` virtual Explore / ExploreLabel.
pub trait SelectExplore: Selection {
    fn explore_state(&self) -> &SelectExploreState;

    fn explore(
        &self,
        level: i32,
        ent: EntityId,
        g: &GraphView,
        explored: &mut EntityIterator,
    ) -> bool;

    fn explore_label(&self) -> String;
}
