//! `IFSelect_SelectControl` / `SelectDiff`.

use std::collections::HashSet;
use std::sync::Arc;

use crate::if_select::graph::{EntityIterator, GraphView};

use super::iterator::SelectionIterator;
use super::selection::Selection;

/// `IFSelect_SelectControl` (`IFSelect_SelectControl.cxx`).
pub struct SelectControl {
    main: Option<Arc<dyn Selection>>,
    second: Option<Arc<dyn Selection>>,
}

impl SelectControl {
    pub fn new() -> Self {
        Self {
            main: None,
            second: None,
        }
    }

    pub fn main_input(&self) -> Option<Arc<dyn Selection>> {
        self.main.clone()
    }

    pub fn second_input(&self) -> Option<Arc<dyn Selection>> {
        self.second.clone()
    }

    pub fn has_second_input(&self) -> bool {
        self.second.is_some()
    }

    pub fn set_main_input(&mut self, sel: Option<Arc<dyn Selection>>) {
        self.main = sel;
    }

    pub fn set_second_input(&mut self, sel: Option<Arc<dyn Selection>>) {
        self.second = sel;
    }

    pub fn fill_iterator(&self, iter: &mut SelectionIterator) {
        if let Some(m) = &self.main {
            iter.add_item(m.clone());
        }
        if let Some(s) = &self.second {
            iter.add_item(s.clone());
        }
    }
}

impl Default for SelectControl {
    fn default() -> Self {
        Self::new()
    }
}

/// `IFSelect_SelectDiff` (`IFSelect_SelectDiff.cxx`) — first-only set difference.
pub struct SelectDiff {
    pub control: SelectControl,
}

impl SelectDiff {
    pub fn new() -> Self {
        Self {
            control: SelectControl::new(),
        }
    }
}

impl Default for SelectDiff {
    fn default() -> Self {
        Self::new()
    }
}

impl Selection for SelectDiff {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let Some(main) = self.control.main_input() else {
            return EntityIterator::new();
        };
        let mut first = HashSet::new();
        let mut order = Vec::new();
        let mut ir = main.root_result(g);
        ir.start();
        while ir.more() {
            let v = ir.value();
            if first.insert(v) {
                order.push(v);
            }
            ir.next();
        }
        if let Some(second) = self.control.second_input() {
            let mut ir2 = second.root_result(g);
            ir2.start();
            while ir2.more() {
                first.remove(&ir2.value());
                ir2.next();
            }
        }
        EntityIterator::from_ids(order.into_iter().filter(|id| first.contains(id)))
    }

    fn has_unique_result(&self) -> bool {
        true // cxx:36-39
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.control.fill_iterator(iter);
    }

    fn label(&self) -> String {
        "Differences".to_string()
    }
}
