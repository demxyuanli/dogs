//! IGESSelect SelectDeduct subclasses — View/Drawing relations (skeleton).

use crate::if_select::graph::{EntityIterator, GraphView};
use crate::if_select::selection::{SelectDeductState, Selection, SelectionIterator};

macro_rules! deduct_sel {
    ($name:ident, $label:expr) => {
        pub struct $name {
            state: SelectDeductState,
        }
        impl Default for $name {
            fn default() -> Self {
                Self::new()
            }
        }
        impl $name {
            pub fn new() -> Self {
                Self {
                    state: SelectDeductState::default(),
                }
            }
            pub fn state_mut(&mut self) -> &mut SelectDeductState {
                &mut self.state
            }
        }
        impl Selection for $name {
            fn root_result(&self, g: &GraphView) -> EntityIterator {
                // UNPORTED: view/drawing graph walk (IGESSelect_$name.cxx)
                self.state.input_result(g)
            }
            fn fill_iterator(&self, iter: &mut SelectionIterator) {
                self.state.fill_iterator(iter);
            }
            fn label(&self) -> String {
                $label.to_string()
            }
        }
    };
}

deduct_sel!(SelectDrawingFrom, "Drawings from Views");
deduct_sel!(SelectFromDrawing, "Entities attached to a Drawing");
deduct_sel!(SelectFromSingleView, "Entities attached to a Single View");
deduct_sel!(SelectSingleViewFrom, "Single Views from Drawings");
