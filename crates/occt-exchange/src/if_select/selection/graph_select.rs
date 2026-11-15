//! Graph-backed deduct / extract selections:
//! `SelectSharing` / `SelectShared` / `SelectRoots` / `SelectRootComps`.

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::interface::Cumulate;
use crate::if_select::model::InterfaceModel;

use super::deduct::{SelectDeduct, SelectDeductState};
use super::extract::SelectExtractState;
use super::iterator::SelectionIterator;
use super::selection::Selection;

/// `IFSelect_SelectSharing` (`IFSelect_SelectSharing.cxx`).
#[derive(Default)]
pub struct SelectSharing {
    pub deduct: SelectDeductState,
}

impl SelectSharing {
    pub fn new() -> Self {
        Self::default()
    }
}

impl Selection for SelectSharing {
    /// `RootResult` (`cxx:26-35`).
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let mut iter = self.deduct.input_result(g);
        let mut gg = g.clone();
        if !gg.mode_stat() {
            gg = gg.with_mode_stat(true);
        } else {
            gg.reset_status();
        }
        iter.start();
        while iter.more() {
            let sharings = g.sharings(iter.value());
            gg.get_from_iter(&sharings, 0);
            iter.next();
        }
        gg.present_entities()
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.deduct.fill_iterator(iter);
    }

    fn label(&self) -> String {
        "Sharing Entities (one level)".to_string()
    }
}

impl SelectDeduct for SelectSharing {
    fn deduct_state(&self) -> &SelectDeductState {
        &self.deduct
    }
}

/// `IFSelect_SelectShared` (`IFSelect_SelectShared.cxx`).
#[derive(Default)]
pub struct SelectShared {
    pub deduct: SelectDeductState,
}

impl SelectShared {
    pub fn new() -> Self {
        Self::default()
    }
}

impl Selection for SelectShared {
    /// `RootResult` (`cxx:26-35`).
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let mut iter = self.deduct.input_result(g);
        let mut gg = g.clone();
        if !gg.mode_stat() {
            gg = gg.with_mode_stat(true);
        } else {
            gg.reset_status();
        }
        iter.start();
        while iter.more() {
            let shareds = g.shareds(iter.value());
            gg.get_from_iter(&shareds, 0);
            iter.next();
        }
        gg.present_entities()
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.deduct.fill_iterator(iter);
    }

    fn label(&self) -> String {
        "Shared Entities (one level)".to_string()
    }
}

impl SelectDeduct for SelectShared {
    fn deduct_state(&self) -> &SelectDeductState {
        &self.deduct
    }
}

/// `IFSelect_SelectRoots` (`IFSelect_SelectRoots.cxx`).
#[derive(Default)]
pub struct SelectRoots {
    pub extract: SelectExtractState,
}

impl SelectRoots {
    pub fn new() -> Self {
        Self::default()
    }
}

impl Selection for SelectRoots {
    /// `RootResult` (`cxx:29-52`).
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let mut input = self.extract.deduct.input_result(g);
        let mut out = EntityIterator::new();
        let mut gc = Cumulate::new(g);
        input.start();
        while input.more() {
            gc.get_from_entity(input.value());
            input.next();
        }
        input.start();
        while input.more() {
            let ent = input.value();
            if (gc.nb_times(ent) <= 1) == self.extract.is_direct() {
                out.get_one_item(ent);
            }
            input.next();
        }
        out
    }

    fn has_unique_result(&self) -> bool {
        true
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.extract.fill_iterator(iter);
    }

    fn label(&self) -> String {
        self.extract.label_with("Local Roots")
    }
}

impl SelectRoots {
    #[allow(dead_code)]
    fn sort(&self, _rank: i32, _ent: EntityId, _model: &dyn InterfaceModel) -> bool {
        true
    }
}

/// `IFSelect_SelectRootComps` (`IFSelect_SelectRootComps.cxx`).
///
/// Uses the same StrongComponants Evaluate as current OCCT (`cxx:24-39`): one
/// part per loaded entity (SortedStrongs commented out in OCCT).
#[derive(Default)]
pub struct SelectRootComps {
    pub extract: SelectExtractState,
}

impl SelectRootComps {
    pub fn new() -> Self {
        Self::default()
    }
}

impl Selection for SelectRootComps {
    /// `RootResult` (`cxx:32-64`).
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let mut ie_input = self.extract.deduct.input_result(g);
        let mut out = EntityIterator::new();
        // StrongComponants Evaluate: one component per present input entity.
        let mut comps: Vec<EntityId> = Vec::new();
        ie_input.start();
        while ie_input.more() {
            comps.push(ie_input.value());
            ie_input.next();
        }
        let mut gc = Cumulate::new(g);
        let mut inp1 = EntityIterator::new();
        for &ent in &comps {
            gc.get_from_entity(ent);
            inp1.get_one_item(ent);
        }
        inp1.start();
        while inp1.more() {
            let ent = inp1.value();
            if (gc.nb_times(ent) <= 1) == self.extract.is_direct() {
                out.get_one_item(ent);
            }
            inp1.next();
        }
        out
    }

    fn has_unique_result(&self) -> bool {
        true
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        self.extract.fill_iterator(iter);
    }

    fn label(&self) -> String {
        self.extract.label_with("Local Root Components")
    }
}
