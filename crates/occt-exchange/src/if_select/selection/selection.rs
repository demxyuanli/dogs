//! `IFSelect_Selection` (`IFSelect_Selection.hxx` / `.cxx`).

use crate::if_select::graph::{EntityIterator, GraphView};

use super::iterator::SelectionIterator;

/// `IFSelect_Selection` — virtual RootResult / FillIterator / Label.
pub trait Selection: Send + Sync {
    /// `RootResult` (`hxx:47`).
    fn root_result(&self, g: &GraphView) -> EntityIterator;

    /// `HasUniqueResult` (`cxx:23-26`); default false.
    fn has_unique_result(&self) -> bool {
        false
    }

    /// `UniqueResult` (`cxx:30-40`).
    fn unique_result(&self, g: &GraphView) -> EntityIterator {
        let iter = self.root_result(g);
        if self.has_unique_result() || !g.mode_stat() {
            return iter;
        }
        // `Interface_Graph GG(G); GG.GetFromIter(iter, 0);` uniqueness flatten.
        iter.unique()
    }

    /// `CompleteResult` (`cxx:44-55`) — UniqueResult plus shareds at all levels.
    fn complete_result(&self, g: &GraphView) -> EntityIterator {
        let mut unique = self.unique_result(g);
        let mut gg = g.clone();
        if !gg.mode_stat() {
            gg = gg.with_mode_stat(true);
        } else {
            gg.reset_status();
        }
        unique.start();
        while unique.more() {
            gg.get_from_entity(unique.value(), true, 0);
            unique.next();
        }
        gg.present_entities()
    }

    /// `FillIterator` (`hxx:61`).
    fn fill_iterator(&self, iter: &mut SelectionIterator);

    /// `Label` (`hxx:66`).
    fn label(&self) -> String;
}
