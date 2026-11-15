//! IGESSelect DispPer* dispatchers.

use std::sync::{Arc, Mutex};

use crate::if_select::graph::{EntityIterator, GraphView};
use crate::if_select::io::{Dispatch, DispatchState, PacketParts};
use crate::if_select::selection::Selection;

use super::view_sorter::ViewSorter;

/// `IGESSelect_DispPerDrawing`.
pub struct DispPerDrawing {
    state: DispatchState,
    sorter: Mutex<ViewSorter>,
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
            sorter: Mutex::new(ViewSorter::new()),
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
    /// `Packets` (`IGESSelect_DispPerDrawing.cxx:38-58`).
    fn packets(&self, g: &GraphView) -> PacketParts {
        let Some(sel) = self.final_selection() else {
            return PacketParts::default();
        };
        let list = sel.unique_result(g);
        let Ok(mut sorter) = self.sorter.lock() else {
            return PacketParts::default();
        };
        sorter.set_model(g.model().clone());
        sorter.clear();
        sorter.add_list(&list);
        sorter.sort_drawings(g);
        let Some(sets) = sorter.sets(true) else {
            return PacketParts::default();
        };
        PacketParts {
            packets: (1..=sets.nb_packets())
                .map(|i| sets.entities(i).items().to_vec())
                .collect(),
        }
    }
    fn remainder(&self, g: &GraphView) -> EntityIterator {
        // Duplicated(0,false) from sorter sets — approximate empty until dup API.
        let _ = g;
        EntityIterator::new()
    }
}

/// `IGESSelect_DispPerSingleView`.
pub struct DispPerSingleView {
    state: DispatchState,
    sorter: Mutex<ViewSorter>,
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
            sorter: Mutex::new(ViewSorter::new()),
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
    /// Packets via ViewSorter::SortSingleViews.
    fn packets(&self, g: &GraphView) -> PacketParts {
        let Some(sel) = self.final_selection() else {
            return PacketParts::default();
        };
        let list = sel.unique_result(g);
        let Ok(mut sorter) = self.sorter.lock() else {
            return PacketParts::default();
        };
        sorter.set_model(g.model().clone());
        sorter.clear();
        sorter.add_list(&list);
        sorter.sort_single_views(true);
        let Some(sets) = sorter.sets(true) else {
            return PacketParts::default();
        };
        PacketParts {
            packets: (1..=sets.nb_packets())
                .map(|i| sets.entities(i).items().to_vec())
                .collect(),
        }
    }
    fn remainder(&self, _g: &GraphView) -> EntityIterator {
        EntityIterator::new()
    }
}
