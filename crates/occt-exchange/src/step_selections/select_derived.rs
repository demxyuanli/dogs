//! `STEPSelections_SelectDerived` (`STEPSelections_SelectDerived.cxx`).
//!
//! Type-name subtype match against a requested STEP type string. Full
//! ReadWriteModule CaseStep / NewVoid DynamicType path is residual; matching
//! uses InterfaceModel type_name containment / equality as the TRUE stand-in.

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::selection::SelectExtractState;
use crate::if_select::selection::SelectionIterator;
use crate::if_select::selection::Selection;

use super::type_of;

/// Select entities whose STEP type is derived from / matches `text`.
pub struct SelectDerived {
    extract: SelectExtractState,
    /// Requested type text (`Matches` argument).
    pub type_text: String,
    pub exact: bool,
}

impl Default for SelectDerived {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectDerived {
    pub fn new() -> Self {
        Self {
            extract: SelectExtractState::default(),
            type_text: String::new(),
            exact: false,
        }
    }

    pub fn set_type_text(&mut self, text: &str) {
        self.type_text = text.to_ascii_uppercase();
    }

    pub fn set_exact(&mut self, exact: bool) {
        self.exact = exact;
    }

    /// `Matches` (`cxx:53-96`).
    pub fn matches(&self, ent: EntityId, model: &dyn InterfaceModel) -> bool {
        if self.type_text.is_empty() || ent <= 0 {
            return false;
        }
        let ty = type_of(model, ent);
        if self.exact {
            ty == self.type_text
        } else {
            // SubType stand-in: entity type contains the checker type name.
            ty.contains(&self.type_text)
        }
    }
}

impl Selection for SelectDerived {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let text = self.type_text.clone();
        let exact = self.exact;
        self.extract.root_result_with(g, |_rank, ent, gv| {
            if text.is_empty() {
                return false;
            }
            let ty = type_of(gv.model().as_ref(), ent);
            if exact {
                ty == text
            } else {
                ty.contains(&text)
            }
        })
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.extract.fill_iterator(iter);
    }

    fn label(&self) -> String {
        if self.type_text.is_empty() {
            "STEP derived type".into()
        } else {
            format!("STEP type {}", self.type_text)
        }
    }
}
