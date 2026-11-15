//! `IFSelect_SelectExtract` (`IFSelect_SelectExtract.hxx` / `.cxx`).

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::InterfaceModel;

use super::deduct::SelectDeductState;
use super::iterator::SelectionIterator;
use super::selection::Selection;

/// Shared Direct/Reverse sort flag + deduct input (`thesort`).
pub struct SelectExtractState {
    pub deduct: SelectDeductState,
    /// `thesort` — true = Direct (pick), false = Reverse (remove).
    pub direct: bool,
}

impl Default for SelectExtractState {
    fn default() -> Self {
        Self {
            deduct: SelectDeductState::default(),
            direct: true, // `cxx:24-27`
        }
    }
}

impl SelectExtractState {
    pub fn is_direct(&self) -> bool {
        self.direct
    }

    pub fn set_direct(&mut self, direct: bool) {
        self.direct = direct;
    }

    /// `RootResult` (`cxx:39-54`).
    pub fn root_result_with<F>(&self, g: &GraphView, mut sort_in_graph: F) -> EntityIterator
    where
        F: FnMut(i32, EntityId, &GraphView) -> bool,
    {
        let mut iter = EntityIterator::new();
        let mut inputer = self.deduct.input_result(g);
        let mut rank = 0i32;
        inputer.start();
        while inputer.more() {
            let ent = inputer.value();
            rank += 1;
            if sort_in_graph(rank, ent, g) == self.direct {
                iter.get_one_item(ent);
            }
            inputer.next();
        }
        iter
    }

    pub fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.deduct.fill_iterator(iter);
    }

    /// `Label` (`cxx:63-76`).
    pub fn label_with(&self, extract_label: &str) -> String {
        if self.direct {
            format!("Picked: {extract_label}")
        } else {
            format!("Removed: {extract_label}")
        }
    }
}

/// `IFSelect_SelectExtract` virtual Sort / ExtractLabel.
pub trait SelectExtract: Selection {
    fn extract_state(&self) -> &SelectExtractState;

    /// `Sort` (`hxx:62-64`).
    fn sort(&self, rank: i32, ent: EntityId, model: &dyn InterfaceModel) -> bool;

    /// `SortInGraph` (`cxx:56-61`) — default calls Sort on model.
    fn sort_in_graph(&self, rank: i32, ent: EntityId, g: &GraphView) -> bool {
        self.sort(rank, ent, g.model().as_ref())
    }

    /// `ExtractLabel` (`hxx:79`).
    fn extract_label(&self) -> String;
}
