//! IGESSelect DispPer* dispatchers.

use std::sync::Arc;

use crate::if_select::graph::{EntityIterator, GraphView};
use crate::if_select::io::{Dispatch, DispatchState, PacketParts};
use crate::if_select::selection::Selection;

/// `IGESSelect_DispPerDrawing`.
pub struct DispPerDrawing {
    state: DispatchState,
}

impl Default for DispPerDrawing {
    fn default() -> Self {
        Self::new()
    }
}

impl DispPerDrawing {
    pub fn new() -> Self {
        Self {
            state: DispatchState::default(),
        }
    }
    pub fn state_mut(&mut self) -> &mut DispatchState {
        &mut self.state
    }
}

impl Dispatch for DispPerDrawing {
    fn has_root_name(&self) -> bool {
        self.state.has_root_name()
    }
    fn root_name(&self) -> Option<&str> {
        self.state.root_name.as_deref()
    }
    fn final_selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.final_sel.clone()
    }
    fn can_have_remainder(&self) -> bool {
        true
    }
    fn label(&self) -> String {
        "One File per Drawing".to_string()
    }
    fn packets(&self, g: &GraphView) -> PacketParts {
        // UNPORTED: ViewSorter SortDrawings (IGESSelect_DispPerDrawing.cxx:38-58)
        let ents = self.get_entities(g);
        PacketParts {
            packets: vec![ents.items().to_vec()],
        }
    }
    fn remainder(&self, _g: &GraphView) -> EntityIterator {
        EntityIterator::new()
    }
}

/// `IGESSelect_DispPerSingleView`.
pub struct DispPerSingleView {
    state: DispatchState,
}

impl Default for DispPerSingleView {
    fn default() -> Self {
        Self::new()
    }
}

impl DispPerSingleView {
    pub fn new() -> Self {
        Self {
            state: DispatchState::default(),
        }
    }
    pub fn state_mut(&mut self) -> &mut DispatchState {
        &mut self.state
    }
}

impl Dispatch for DispPerSingleView {
    fn has_root_name(&self) -> bool {
        self.state.has_root_name()
    }
    fn root_name(&self) -> Option<&str> {
        self.state.root_name.as_deref()
    }
    fn final_selection(&self) -> Option<Arc<dyn Selection>> {
        self.state.final_sel.clone()
    }
    fn can_have_remainder(&self) -> bool {
        true
    }
    fn label(&self) -> String {
        "One File per single View".to_string()
    }
    fn packets(&self, g: &GraphView) -> PacketParts {
        // UNPORTED: ViewSorter SortSingleViews
        let ents = self.get_entities(g);
        PacketParts {
            packets: vec![ents.items().to_vec()],
        }
    }
    fn remainder(&self, _g: &GraphView) -> EntityIterator {
        EntityIterator::new()
    }
}
