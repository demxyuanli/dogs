//! `STEPSelections_SelectAssembly` (`STEPSelections_SelectAssembly.cxx`).

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::selection::{SelectExplore, SelectExploreState, Selection, SelectionIterator};

use super::is_kind;

/// Explore assembly CDSR / MappedItem components.
pub struct SelectAssembly {
    state: SelectExploreState,
}

impl Default for SelectAssembly {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectAssembly {
    pub fn new() -> Self {
        Self {
            state: SelectExploreState::new(-1),
        }
    }
}

impl Selection for SelectAssembly {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |level, ent, graph, explored| {
                self.explore(level, ent, graph, explored)
            })
    }

    fn label(&self) -> String {
        self.state.label_with(&self.explore_label())
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
}

impl SelectExplore for SelectAssembly {
    fn explore_state(&self) -> &SelectExploreState {
        &self.state
    }

    fn explore(
        &self,
        _level: i32,
        start: EntityId,
        g: &GraphView,
        explored: &mut EntityIterator,
    ) -> bool {
        if start <= 0 {
            return false;
        }
        let model = g.model();
        if is_kind(model.as_ref(), start, "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
            for &pds in g.shareds(start).items() {
                if !is_kind(model.as_ref(), pds, "PRODUCT_DEFINITION_SHAPE") {
                    continue;
                }
                for &ent in g.shareds(pds).items() {
                    if is_kind(model.as_ref(), ent, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
                        return true;
                    }
                }
            }
            return false;
        }
        if is_kind(model.as_ref(), start, "MAPPED_ITEM") {
            let mut shrep = 0i32;
            for &s in g.sharings(start).items() {
                if is_kind(model.as_ref(), s, "SHAPE_REPRESENTATION") {
                    shrep = s;
                    break;
                }
            }
            if shrep <= 0 {
                return false;
            }
            let mut shdefrep = 0i32;
            for &s in g.sharings(shrep).items() {
                if is_kind(model.as_ref(), s, "SHAPE_DEFINITION_REPRESENTATION") {
                    shdefrep = s;
                    break;
                }
            }
            if shdefrep <= 0 {
                return false;
            }
            for &pds in g.shareds(shdefrep).items() {
                if !is_kind(model.as_ref(), pds, "PRODUCT_DEFINITION_SHAPE") {
                    continue;
                }
                for &ent in g.shareds(pds).items() {
                    if is_kind(model.as_ref(), ent, "NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
                        return true;
                    }
                }
            }
            return false;
        }
        let subs = g.shareds(start);
        let is_some = !subs.is_empty();
        for &s in subs.items() {
            explored.add_item(s);
        }
        is_some
    }

    fn explore_label(&self) -> String {
        "Assembly components".into()
    }
}
