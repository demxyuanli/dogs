//! `IFSelect_SelectDeduct` (`IFSelect_SelectDeduct.hxx` / `.cxx`).

use std::sync::{Arc, Mutex};

use crate::if_select::graph::{EntityIterator, GraphView};

use super::iterator::SelectionIterator;
use super::pointed::SelectPointed;
use super::selection::Selection;

/// Shared state for SelectDeduct input / alternate (`thesel`/`thealt`).
pub struct SelectDeductState {
    pub input: Option<Arc<dyn Selection>>,
    /// Alternate SelectPointed; Mutex matches OCCT Clear-after-query mutability.
    pub alternate: Mutex<Option<SelectPointed>>,
}

impl Default for SelectDeductState {
    fn default() -> Self {
        Self {
            input: None,
            alternate: Mutex::new(None),
        }
    }
}

impl SelectDeductState {
    /// `SetInput` (`cxx:24-27`).
    pub fn set_input(&mut self, sel: Option<Arc<dyn Selection>>) {
        self.input = sel;
    }

    /// `Input` (`cxx:29-32`).
    pub fn input(&self) -> Option<Arc<dyn Selection>> {
        self.input.clone()
    }

    /// `HasInput` (`cxx:34-37`).
    pub fn has_input(&self) -> bool {
        self.input.is_some()
    }

    /// `HasAlternate` (`cxx:39-46`).
    pub fn has_alternate(&self) -> bool {
        self.alternate
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .as_ref()
            .map(|a| a.is_set())
            .unwrap_or(false)
    }

    /// `Alternate` (`cxx:48-55`) — creates on first access.
    pub fn ensure_alternate(&self) {
        let mut slot = self.alternate.lock().unwrap_or_else(|e| e.into_inner());
        if slot.is_none() {
            *slot = Some(SelectPointed::new());
        }
    }

    /// `InputResult` (`cxx:57-74`).
    pub fn input_result(&self, g: &GraphView) -> EntityIterator {
        {
            let mut alt = self.alternate.lock().unwrap_or_else(|e| e.into_inner());
            if let Some(ref mut pointed) = *alt {
                if pointed.is_set() {
                    let res = pointed.unique_result(g);
                    pointed.clear();
                    return res;
                }
            }
        }
        match &self.input {
            Some(sel) => sel.unique_result(g),
            None => EntityIterator::new(),
        }
    }

    /// `FillIterator` (`cxx:76-79`).
    pub fn fill_iterator(&self, iter: &mut SelectionIterator) {
        if let Some(sel) = &self.input {
            iter.add_item(sel.clone());
        }
    }

    /// `Alternate()->SetEntity` used by `IFSelect_GraphCounter::AddWithGraph`.
    pub fn set_alternate_entity(&self, ent: crate::if_select::graph::EntityId) {
        self.ensure_alternate();
        let mut slot = self.alternate.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(ref mut pointed) = *slot {
            pointed.set_entity(Some(ent));
        }
    }
}

/// Marker for types built on SelectDeduct.
pub trait SelectDeduct: Selection {
    fn deduct_state(&self) -> &SelectDeductState;
}
