//! `STEPSelections_SelectForTransfer` (`STEPSelections_SelectForTransfer.cxx`).
//!
//! Extends XSControl_SelectForTransfer: RootResult lists TransientProcess
//! RootsForTransfer instead of sorting the whole graph.

use std::sync::Arc;

use crate::if_select::graph::{EntityIterator, GraphView};
use crate::if_select::selection::{Selection, SelectionIterator};
use crate::xs_control::select_for_transfer::SelectForTransfer as XsSelectForTransfer;
use crate::xs_control::TransferReader;

/// STEP-specialized SelectForTransfer.
pub struct SelectForTransfer {
    base: XsSelectForTransfer,
}

impl Default for SelectForTransfer {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectForTransfer {
    pub fn new() -> Self {
        Self {
            base: XsSelectForTransfer::new(),
        }
    }

    pub fn with_reader(tr: Arc<TransferReader>) -> Self {
        Self {
            base: XsSelectForTransfer::with_reader(tr),
        }
    }

    pub fn set_reader(&mut self, tr: Option<Arc<TransferReader>>) {
        self.base.set_reader(tr);
    }

    pub fn reader(&self) -> Option<Arc<TransferReader>> {
        self.base.reader()
    }

    pub fn base(&self) -> &XsSelectForTransfer {
        &self.base
    }

    pub fn base_mut(&mut self) -> &mut XsSelectForTransfer {
        &mut self.base
    }
}

impl Selection for SelectForTransfer {
    /// `RootResult` (`cxx:40-52`) — TP RootsForTransfer.
    fn root_result(&self, _g: &GraphView) -> EntityIterator {
        let mut iter = EntityIterator::new();
        let Some(tr) = self.base.reader() else {
            return iter;
        };
        let Some(tp) = tr.transient_process() else {
            return iter;
        };
        for ent in tp.roots_for_transfer() {
            iter.add_item(ent);
        }
        iter
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.base.fill_iterator(iter);
    }

    fn label(&self) -> String {
        self.base.label()
    }
}
