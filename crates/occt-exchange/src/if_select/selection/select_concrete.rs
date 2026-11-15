//! Key concrete `Select*` used by IGESSelect / session basics.

use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::session::int_param::IntParam;

use super::extract::SelectExtractState;
use super::iterator::SelectionIterator;
use super::select_base::fill_iterator_empty;
use super::selection::Selection;

/// `IFSelect_SelectModelEntities` (`IFSelect_SelectModelEntities.cxx`).
#[derive(Debug, Default, Clone)]
pub struct SelectModelEntities;

impl Selection for SelectModelEntities {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        g.model_entities()
    }

    fn complete_result(&self, g: &GraphView) -> EntityIterator {
        g.model_entities()
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        fill_iterator_empty(iter);
    }

    fn label(&self) -> String {
        "All Entities from Model".to_string()
    }
}

/// `IFSelect_SelectModelRoots` (`IFSelect_SelectModelRoots.cxx`).
///
/// Needs `Interface_Graph::RootEntities` — UNPORTED without sharing Graph.
#[derive(Debug, Default, Clone)]
pub struct SelectModelRoots;

impl Selection for SelectModelRoots {
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        // UNPORTED: Interface_Graph::RootEntities (SelectModelRoots.cxx:26)
        g.root_entities()
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        fill_iterator_empty(iter);
    }

    fn label(&self) -> String {
        "Root (not shared) Entities from Model".to_string()
    }
}

/// `IFSelect_SelectErrorEntities` (`IFSelect_SelectErrorEntities.cxx`).
#[derive(Default)]
pub struct SelectErrorEntities {
    pub extract: SelectExtractState,
}

impl SelectErrorEntities {
    pub fn new() -> Self {
        Self::default()
    }
}

impl Selection for SelectErrorEntities {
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

impl SelectErrorEntities {
    fn sort(&self, _rank: i32, ent: EntityId, model: &dyn InterfaceModel) -> bool {
        model.is_error_entity(ent)
    }

    fn extract_label(&self) -> String {
        "Error Entities".to_string()
    }
}

/// `IFSelect_SelectUnknownEntities` (`IFSelect_SelectUnknownEntities.cxx`).
#[derive(Default)]
pub struct SelectUnknownEntities {
    pub extract: SelectExtractState,
}

impl SelectUnknownEntities {
    pub fn new() -> Self {
        Self::default()
    }
}

impl Selection for SelectUnknownEntities {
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

impl SelectUnknownEntities {
    fn sort(&self, _rank: i32, ent: EntityId, model: &dyn InterfaceModel) -> bool {
        model.is_unknown_entity(ent)
    }

    fn extract_label(&self) -> String {
        "Unrecognized type Entities".to_string()
    }
}

/// `IFSelect_SelectRange` (`IFSelect_SelectRange.cxx`).
#[derive(Default)]
pub struct SelectRange {
    pub extract: SelectExtractState,
    lower: Option<Arc<IntParam>>,
    upper: Option<Arc<IntParam>>,
}

impl SelectRange {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set_range(&mut self, rank_from: Arc<IntParam>, rank_to: Arc<IntParam>) {
        self.lower = Some(rank_from);
        self.upper = Some(rank_to);
    }

    pub fn set_one(&mut self, rank: Arc<IntParam>) {
        self.lower = Some(rank.clone());
        self.upper = Some(rank);
    }

    pub fn set_from(&mut self, rank_from: Arc<IntParam>) {
        self.lower = Some(rank_from);
        self.upper = None;
    }

    pub fn set_until(&mut self, rank_to: Arc<IntParam>) {
        self.lower = None;
        self.upper = Some(rank_to);
    }

    pub fn has_lower(&self) -> bool {
        self.lower.is_some()
    }

    pub fn has_upper(&self) -> bool {
        self.upper.is_some()
    }

    pub fn lower_value(&self) -> i32 {
        self.lower.as_ref().map(|p| p.value()).unwrap_or(0)
    }

    pub fn upper_value(&self) -> i32 {
        self.upper.as_ref().map(|p| p.value()).unwrap_or(0)
    }

    fn sort(&self, rank: i32, _ent: EntityId, _model: &dyn InterfaceModel) -> bool {
        let rank_from = self.lower_value();
        let rank_to = self.upper_value();
        rank >= rank_from && (rank_to == 0 || rank_to >= rank)
    }

    fn extract_label(&self) -> String {
        let rank_from = self.lower_value();
        let rank_to = self.upper_value();
        if rank_from == rank_to {
            format!("Rank no {rank_from}")
        } else if rank_from == 0 {
            format!("Until no {rank_to}")
        } else if rank_to == 0 {
            // OCCT sprintf uses rankto for "From" branch (SelectRange.cxx:128)
            format!("From no {rank_to}")
        } else {
            format!("From {rank_from} Until {rank_to}")
        }
    }
}

impl Selection for SelectRange {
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

/// `IFSelect_SelectEntityNumber` (`IFSelect_SelectEntityNumber.cxx`) — SelectBase.
#[derive(Default)]
pub struct SelectEntityNumber {
    number: Option<Arc<IntParam>>,
}

impl SelectEntityNumber {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn set_number(&mut self, num: Arc<IntParam>) {
        self.number = Some(num);
    }

    pub fn number_value(&self) -> i32 {
        self.number.as_ref().map(|p| p.value()).unwrap_or(0)
    }
}

impl Selection for SelectEntityNumber {
    /// `RootResult` (`cxx:36-53`).
    fn root_result(&self, g: &GraphView) -> EntityIterator {
        let mut iter = EntityIterator::new();
        let num = self.number_value();
        if num < 1 {
            return iter;
        }
        if num <= g.size() {
            iter.get_one_item(num);
        }
        iter
    }

    fn fill_iterator(&self, iter: &mut SelectionIterator) {
        fill_iterator_empty(iter);
    }

    fn label(&self) -> String {
        format!("Entity Number {}", self.number_value())
    }
}
