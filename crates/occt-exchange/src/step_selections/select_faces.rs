//! `STEPSelections_SelectFaces` (`STEPSelections_SelectFaces.cxx`).

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::selection::{SelectExplore, SelectExploreState, Selection, SelectionIterator};

use super::is_kind;

/// Explore faces / free surfaces in GeometricSet.
pub struct SelectFaces {
    state: SelectExploreState,
}

impl Default for SelectFaces {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectFaces {
    pub fn new() -> Self {
        Self {
            state: SelectExploreState::new(-1),
        }
    }
}

impl Selection for SelectFaces {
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

impl SelectExplore for SelectFaces {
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
        if is_kind(model.as_ref(), start, "FACE_SURFACE")
            || is_kind(model.as_ref(), start, "ADVANCED_FACE")
        {
            return true;
        }
        let mut is_in_face_or_surface = false;
        if is_kind(model.as_ref(), start, "SURFACE") {
            for &s in g.sharings(start).items() {
                if is_kind(model.as_ref(), s, "GEOMETRIC_SET") {
                    return true;
                }
                if is_kind(model.as_ref(), s, "SURFACE")
                    || is_kind(model.as_ref(), s, "FACE_SURFACE")
                {
                    is_in_face_or_surface = true;
                }
            }
            return !is_in_face_or_surface;
        }
        let subs = g.shareds(start);
        let is_some = !subs.is_empty();
        for &s in subs.items() {
            explored.add_item(s);
        }
        is_some
    }

    fn explore_label(&self) -> String {
        "Faces".into()
    }
}
