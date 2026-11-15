//! `IFSelect_Dispatch` (`IFSelect_Dispatch.hxx` / `.cxx`).

use std::collections::HashSet;
use std::sync::Arc;

use crate::if_select::graph::{EntityIterator, GraphView};
use crate::if_select::selection::{Selection, SelectionIterator};

/// Packet produced by a Dispatch (`IFGraph_SubPartsIterator` stand-in).
#[derive(Debug, Clone, Default)]
pub struct PacketParts {
    pub packets: Vec<Vec<i32>>,
}

/// `IFSelect_Dispatch`.
pub trait Dispatch: Send + Sync {
    fn has_root_name(&self) -> bool;
    fn root_name(&self) -> Option<&str>;
    fn final_selection(&self) -> Option<Arc<dyn Selection>>;
    fn can_have_remainder(&self) -> bool {
        false
    }
    fn limited_max(&self, _nbent: i32) -> Option<i32> {
        None
    }
    fn label(&self) -> String;
    fn packets(&self, g: &GraphView) -> PacketParts;
    fn remainder(&self, _g: &GraphView) -> EntityIterator {
        EntityIterator::new()
    }

    /// `GetEntities` (`cxx:73-76`).
    fn get_entities(&self, g: &GraphView) -> EntityIterator {
        match self.final_selection() {
            Some(sel) => sel.unique_result(g),
            None => EntityIterator::new(),
        }
    }

    /// `Packeted` (`cxx:78-91`).
    fn packeted(&self, g: &GraphView) -> EntityIterator {
        let total = self.get_entities(g);
        let remainder = self.remainder(g);
        if remainder.nb_entities() == 0 {
            return total;
        }
        let rem: HashSet<i32> = remainder.items().iter().copied().collect();
        EntityIterator::from_ids(total.items().iter().copied().filter(|id| !rem.contains(id)))
    }

    /// `Selections` (`cxx:51-60`).
    fn selections(&self) -> SelectionIterator {
        let mut iter = SelectionIterator::new();
        if let Some(sel) = self.final_selection() {
            iter.add_item(sel.clone());
            let mut idx = 0usize;
            while idx < iter.len() {
                let cur = iter.get(idx);
                idx += 1;
                let mut child = SelectionIterator::new();
                cur.fill_iterator(&mut child);
                while child.more() {
                    iter.add_item(child.value());
                    child.next();
                }
            }
        }
        iter
    }
}

/// Shared Dispatch fields for concrete subclasses.
#[derive(Default)]
pub struct DispatchState {
    pub root_name: Option<String>,
    pub final_sel: Option<Arc<dyn Selection>>,
}

impl DispatchState {
    pub fn set_root_name(&mut self, name: Option<String>) {
        self.root_name = name;
    }

    pub fn has_root_name(&self) -> bool {
        self.root_name.is_some()
    }

    pub fn root_name(&self) -> Option<&str> {
        self.root_name.as_deref()
    }

    pub fn set_final_selection(&mut self, sel: Option<Arc<dyn Selection>>) {
        self.final_sel = sel;
    }

    pub fn final_selection(&self) -> Option<Arc<dyn Selection>> {
        self.final_sel.clone()
    }
}
