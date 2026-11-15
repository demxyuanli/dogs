//! Selection tree: `IFSelect_Selection` and subclasses.

mod combine;
mod control;
mod deduct;
mod explore;
mod extract;
mod graph_select;
mod iterator;
mod pointed;
mod select_base;
mod select_concrete;
mod select_signature;
mod selection;

pub use combine::{SelectCombine, SelectIntersection, SelectUnion};
pub use control::{SelectControl, SelectDiff};
pub use deduct::{SelectDeduct, SelectDeductState};
pub use explore::{SelectExplore, SelectExploreState};
pub use extract::{SelectExtract, SelectExtractState};
pub use graph_select::{SelectRootComps, SelectRoots, SelectShared, SelectSharing};
// Re-exported for IGESSelect / Session consumers.
pub use iterator::SelectionIterator;
pub use pointed::SelectPointed;
pub use select_base::SelectBase;
pub use select_concrete::{
    SelectEntityNumber, SelectErrorEntities, SelectModelEntities, SelectModelRoots, SelectRange,
    SelectUnknownEntities,
};
pub use select_signature::SelectSignature;
pub use selection::Selection;
