//! `XSControl_SelectForTransfer` (`XSControl_SelectForTransfer.cxx`).

use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::selection::{SelectExtractState, Selection, SelectionIterator};
use crate::transfer::actor::ActorOfTransientProcess;

use super::transfer_reader::TransferReader;

/// `XSControl_SelectForTransfer`.
pub struct SelectForTransfer {
    pub extract: SelectExtractState,
    reader: Option<Arc<TransferReader>>,
    actor: Option<Arc<dyn ActorOfTransientProcess>>,
}

impl SelectForTransfer {
    /// `XSControl_SelectForTransfer()` (`cxx:24`).
    pub fn new() -> Self {
        Self {
            extract: SelectExtractState::default(),
            reader: None,
            actor: None,
        }
    }

    /// `XSControl_SelectForTransfer(TR)` (`cxx:26-30`).
    pub fn with_reader(tr: Arc<TransferReader>) -> Self {
        let mut s = Self::new();
        s.reader = Some(tr);
        s
    }

    /// `SetReader` (`cxx:32-35`).
    pub fn set_reader(&mut self, tr: Option<Arc<TransferReader>>) {
        self.reader = tr;
    }

    /// `SetActor` (`cxx:37-40`).
    pub fn set_actor(&mut self, act: Option<Arc<dyn ActorOfTransientProcess>>) {
        self.actor = act;
    }

    /// `Actor` (`cxx:42-45`).
    pub fn actor(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        self.actor.clone()
    }

    /// `Reader` (`cxx:47-50`).
    pub fn reader(&self) -> Option<Arc<TransferReader>> {
        self.reader.clone()
    }

    /// `Sort` (`cxx:52-66`).
    fn sort(&self, _rank: i32, ent: EntityId, _model: &dyn InterfaceModel) -> bool {
        let act = if let Some(a) = &self.actor {
            Some(a.clone())
        } else if let Some(tr) = &self.reader {
            tr.actor()
        } else {
            None
        };
        match act {
            Some(a) => a.recognize(ent),
            None => false,
        }
    }

    fn extract_label(&self) -> String {
        if self.reader.is_some() {
            "Recognized for Transfer (current actor)".into()
        } else {
            "Recognized for Transfer".into()
        }
    }
}

impl Default for SelectForTransfer {
    fn default() -> Self {
        Self::new()
    }
}

impl Selection for SelectForTransfer {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.extract
            .root_result_with(g, |rank, ent, g| self.sort(rank, ent, g.model().as_ref()))
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.extract.fill_iterator(iter);
    }

    fn label(&self) -> String {
        self.extract.label_with(&self.extract_label())
    }
}
