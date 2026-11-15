//! `IFSelect_GraphCounter` (`IFSelect_GraphCounter.cxx`).

use std::sync::Arc;

use crate::if_select::graph::{EntityId, GraphView};
use crate::if_select::selection::SelectDeduct;

use super::sign_counter::SignCounter;

/// `IFSelect_GraphCounter` — counts applied SelectDeduct result size per entity.
pub struct GraphCounter {
    counter: SignCounter,
    applied: Option<Arc<dyn SelectDeduct>>,
}

impl GraphCounter {
    /// `IFSelect_GraphCounter(withmap, withlist)` (`cxx:24-27`).
    pub fn new(with_map: bool, with_list: bool) -> Self {
        Self {
            counter: SignCounter::new(with_map, with_list),
            applied: None,
        }
    }

    pub fn applied(&self) -> Option<Arc<dyn SelectDeduct>> {
        self.applied.clone()
    }

    pub fn set_applied(&mut self, applied: Option<Arc<dyn SelectDeduct>>) {
        self.applied = applied;
    }

    pub fn counter(&self) -> &SignCounter {
        &self.counter
    }

    pub fn counter_mut(&mut self) -> &mut SignCounter {
        &mut self.counter
    }

    /// `AddWithGraph` (`cxx:39-98`).
    pub fn add_with_graph(&mut self, list: &[EntityId], graph: &GraphView) {
        let Some(applied) = &self.applied else {
            for &ent in list {
                self.counter.add_sign(ent, graph.model().as_ref());
            }
            return;
        };
        for &ent in list {
            applied.deduct_state().set_alternate_entity(ent);
            let iter = applied.unique_result(graph);
            let n = iter.nb_entities();
            let sign = match n {
                0..=9 => n.to_string(),
                _ => n.to_string(),
            };
            self.counter.list_mut().add(Some(ent), &sign);
        }
    }
}
