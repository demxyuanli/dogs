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

    /// `CompleteResult` (`cxx:44-55`).
    ///
    /// UNPORTED sharing walk (`GG.GetFromEntity(ent, true)`); returns
    /// `UniqueResult` until `Interface_Graph` sharing is available.
    fn complete_result(&self, g: &GraphView) -> EntityIterator {
        // UNPORTED: Interface_Graph::GetFromEntity sharing propagation
        // (IFSelect_Selection.cxx:48-54)
        self.unique_result(g)
    }

    /// `FillIterator` (`hxx:61`).
    fn fill_iterator(&self, iter: &mut SelectionIterator);

    /// `Label` (`hxx:66`).
    fn label(&self) -> String;
}
