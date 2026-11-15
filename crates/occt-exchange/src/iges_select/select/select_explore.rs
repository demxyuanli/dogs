//! IGESSelect SelectExplore subclasses.

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::selection::{
    SelectExplore, SelectExploreState, Selection, SelectionIterator,
};

use crate::iges_select::iges_entity_info::as_iges_info;

/// `IGESSelect_SelectFaces` (`cxx:30-134`).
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
            .root_result_with(g, |level, ent, gv, exp| self.explore(level, ent, gv, exp))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.explore_label())
    }
}

impl SelectExplore for SelectFaces {
    fn explore_state(&self) -> &SelectExploreState {
        &self.state
    }
    fn explore(
        &self,
        _level: i32,
        ent: EntityId,
        g: &GraphView,
        explored: &mut EntityIterator,
    ) -> bool {
        let Some(info) = as_iges_info(g.model().as_ref()) else {
            return false;
        };
        let Some(igt) = info.iges_type_number(ent) else {
            return false;
        };
        let form = info.iges_form_number(ent).unwrap_or(0);

        // Faces typed as such (`cxx:49-52`).
        if igt == 510 || igt == 144 || igt == 143 {
            return true;
        }
        // Free surfaces (`cxx:55-58`).
        if matches!(igt, 114 | 118 | 120 | 122 | 128 | 140) {
            return true;
        }
        // Plane (`cxx:61-65`).
        if igt == 108 {
            return info.has_bounding_curve(ent);
        }
        // SingleParent 402 form 9 / Groups / ManifoldSolid / Shell:
        // child expansion needs entity content accessors — mark explored empty
        // and return true only when type matches container (`cxx:69-125`).
        if igt == 402 && form == 9 {
            // UNPORTED: SingleParent children walk without entity content table
            let _ = explored;
            return true;
        }
        if igt == 402 {
            let _ = explored;
            return true;
        }
        if igt == 186 || igt == 514 {
            let _ = explored;
            return true;
        }
        false
    }
    fn explore_label(&self) -> String {
        "Faces".to_string()
    }
}

/// `IGESSelect_SelectBypassGroup`.
pub struct SelectBypassGroup {
    state: SelectExploreState,
}

impl SelectBypassGroup {
    pub fn new(level: i32) -> Self {
        Self {
            state: SelectExploreState::new(level),
        }
    }
}

impl Selection for SelectBypassGroup {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |level, ent, gv, exp| self.explore(level, ent, gv, exp))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.explore_label())
    }
}

impl SelectExplore for SelectBypassGroup {
    fn explore_state(&self) -> &SelectExploreState {
        &self.state
    }
    fn explore(
        &self,
        _level: i32,
        ent: EntityId,
        g: &GraphView,
        _explored: &mut EntityIterator,
    ) -> bool {
        // Non-group: keep as leaf (`cxx:38-41` return true with empty explored).
        // Group: expand children — UNPORTED without group content.
        let Some(info) = as_iges_info(g.model().as_ref()) else {
            return true;
        };
        let _ = (ent, info);
        true
    }
    fn explore_label(&self) -> String {
        "Content of Groups".to_string()
    }
}

/// `IGESSelect_SelectBypassSubfigure` — skeleton.
pub struct SelectBypassSubfigure {
    state: SelectExploreState,
}

impl SelectBypassSubfigure {
    pub fn new(level: i32) -> Self {
        Self {
            state: SelectExploreState::new(level),
        }
    }
}

impl Selection for SelectBypassSubfigure {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |level, ent, gv, exp| self.explore(level, ent, gv, exp))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.explore_label())
    }
}

impl SelectExplore for SelectBypassSubfigure {
    fn explore_state(&self) -> &SelectExploreState {
        &self.state
    }
    fn explore(
        &self,
        _level: i32,
        _ent: EntityId,
        _g: &GraphView,
        _explored: &mut EntityIterator,
    ) -> bool {
        true
    }
    fn explore_label(&self) -> String {
        "Content of Subfigures".to_string()
    }
}

/// `IGESSelect_SelectBasicGeom` — skeleton with type filter.
pub struct SelectBasicGeom {
    state: SelectExploreState,
    mode: i32,
}

impl SelectBasicGeom {
    pub fn new(mode: i32) -> Self {
        Self {
            state: SelectExploreState::new(-1),
            mode,
        }
    }
}

impl Selection for SelectBasicGeom {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |level, ent, gv, exp| self.explore(level, ent, gv, exp))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.explore_label())
    }
}

impl SelectExplore for SelectBasicGeom {
    fn explore_state(&self) -> &SelectExploreState {
        &self.state
    }
    fn explore(
        &self,
        _level: i32,
        ent: EntityId,
        g: &GraphView,
        _explored: &mut EntityIterator,
    ) -> bool {
        let Some(info) = as_iges_info(g.model().as_ref()) else {
            return false;
        };
        let Some(igt) = info.iges_type_number(ent) else {
            return false;
        };
        // Basic geom type window used by OCCT SelectBasicGeom.
        let _ = self.mode;
        (100..200).contains(&igt) || igt == 514 || igt == 510
    }
    fn explore_label(&self) -> String {
        "Basic Geometry".to_string()
    }
}

/// `IGESSelect_SelectPCurves` — skeleton.
pub struct SelectPCurves {
    state: SelectExploreState,
    basic: bool,
}

impl SelectPCurves {
    pub fn new(basic: bool) -> Self {
        Self {
            state: SelectExploreState::new(-1),
            basic,
        }
    }
}

impl Selection for SelectPCurves {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        self.state
            .root_result_with(g, |level, ent, gv, exp| self.explore(level, ent, gv, exp))
    }
    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.state.fill_iterator(iter);
    }
    fn label(&self) -> String {
        self.state.label_with(&self.explore_label())
    }
}

impl SelectExplore for SelectPCurves {
    fn explore_state(&self) -> &SelectExploreState {
        &self.state
    }
    fn explore(
        &self,
        _level: i32,
        ent: EntityId,
        g: &GraphView,
        _explored: &mut EntityIterator,
    ) -> bool {
        let _ = self.basic;
        let Some(info) = as_iges_info(g.model().as_ref()) else {
            return false;
        };
        matches!(info.iges_type_number(ent), Some(141 | 142 | 143 | 144))
    }
    fn explore_label(&self) -> String {
        "Parametric Curves".to_string()
    }
}
