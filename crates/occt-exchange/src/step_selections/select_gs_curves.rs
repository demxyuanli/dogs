//! `STEPSelections_SelectGSCurves` (`STEPSelections_SelectGSCurves.cxx`).

use std::sync::atomic::{AtomicBool, Ordering};

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::selection::{SelectExplore, SelectExploreState, Selection, SelectionIterator};

use super::is_kind;

/// Explore curves belonging to a GeometricSet.
pub struct SelectGsCurves {
    state: SelectExploreState,
    /// Thread-local `flag` stand-in (`cxx:32`) — once-per-explore GS inject.
    gs_flag: AtomicBool,
}

impl Default for SelectGsCurves {
    fn default() -> Self {
        Self::new()
    }
}

impl SelectGsCurves {
    pub fn new() -> Self {
        Self {
            state: SelectExploreState::new(-1),
            gs_flag: AtomicBool::new(true),
        }
    }
}

impl Selection for SelectGsCurves {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.gs_flag.store(true, Ordering::Relaxed);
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

impl SelectExplore for SelectGsCurves {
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
        if is_kind(model.as_ref(), start, "CURVE") {
            if is_kind(model.as_ref(), start, "COMPOSITE_CURVE") {
                let mut is_in_geom_set = false;
                for &s in g.sharings(start).items() {
                    if is_kind(model.as_ref(), s, "GEOMETRIC_SET") {
                        if self.gs_flag.swap(false, Ordering::Relaxed) {
                            explored.add_item(s);
                        }
                        is_in_geom_set = true;
                        break;
                    }
                }
                if is_in_geom_set {
                    let shareds = g.shareds(start);
                    let is_some = !shareds.is_empty();
                    for &s in shareds.items() {
                        explored.add_item(s);
                    }
                    return is_some;
                }
                return false;
            }
            for &s in g.sharings(start).items() {
                if is_kind(model.as_ref(), s, "GEOMETRIC_SET")
                    || is_kind(model.as_ref(), s, "COMPOSITE_CURVE_SEGMENT")
                {
                    return true;
                }
            }
        }
        let subs = g.shareds(start);
        let is_some = !subs.is_empty();
        for &s in subs.items() {
            explored.add_item(s);
        }
        is_some
    }

    fn explore_label(&self) -> String {
        "Curves in GS".into()
    }
}
