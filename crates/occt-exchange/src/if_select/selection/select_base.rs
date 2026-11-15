//! `IFSelect_SelectBase` (`IFSelect_SelectBase.hxx` / `.cxx`).

use super::iterator::SelectionIterator;
use super::selection::Selection;

/// `IFSelect_SelectBase` — FillIterator is empty (`SelectBase.cxx`).
pub trait SelectBase: Selection {}

/// Helper: empty FillIterator for SelectBase types.
pub fn fill_iterator_empty(_iter: &mut SelectionIterator) {
    // SelectBase.cxx: FillIterator leaves the iterator empty
}
