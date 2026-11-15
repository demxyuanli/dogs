//! `IFSelect_SelectionIterator` (`IFSelect_SelectionIterator.cxx`).

use std::sync::Arc;

use super::selection::Selection;

/// `IFSelect_SelectionIterator`.
#[derive(Default)]
pub struct SelectionIterator {
    list: Vec<Arc<dyn Selection>>,
    curr: usize,
}

impl SelectionIterator {
    pub fn new() -> Self {
        Self {
            list: Vec::new(),
            curr: 0,
        }
    }

    /// From a selection's FillIterator (`cxx:24-29`).
    pub fn from_selection(sel: &dyn Selection) -> Self {
        let mut it = Self::new();
        sel.fill_iterator(&mut it);
        it
    }

    /// `AddFromIter` (`cxx:31-37`).
    pub fn add_from_iter(&mut self, other: &mut SelectionIterator) {
        while other.more() {
            self.add_item(other.value());
            other.next();
        }
    }

    /// `AddItem` (`cxx:39-45`).
    pub fn add_item(&mut self, sel: Arc<dyn Selection>) {
        self.list.push(sel);
    }

    /// `AddList` (`cxx:47-55`).
    pub fn add_list(&mut self, list: &[Arc<dyn Selection>]) {
        self.list.extend_from_slice(list);
    }

    pub fn more(&self) -> bool {
        self.curr < self.list.len()
    }

    pub fn next(&mut self) {
        self.curr += 1;
    }

    pub fn value(&self) -> Arc<dyn Selection> {
        self.list[self.curr].clone()
    }

    pub(crate) fn len(&self) -> usize {
        self.list.len()
    }

    pub(crate) fn get(&self, idx: usize) -> Arc<dyn Selection> {
        self.list[idx].clone()
    }
}
