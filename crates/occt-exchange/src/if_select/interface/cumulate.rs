//! `IFGraph_Cumulate` (`IFGraph_Cumulate.cxx`) — status cumulation for SelectRoots.

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};

/// `IFGraph_Cumulate` — counts how many times each entity is reached via shareds.
pub struct Cumulate {
    graph: GraphView,
}

impl Cumulate {
    /// `IFGraph_Cumulate(agraph)` (`cxx:28-31`).
    pub fn new(agraph: &GraphView) -> Self {
        let mut graph = agraph.clone();
        if !graph.mode_stat() {
            graph = graph.with_mode_stat(true);
        } else {
            graph.reset_status();
        }
        Self { graph }
    }

    /// `GetFromEntity` (`cxx:33-37`) via `IFGraph_AllShared` then `GetFromIter`.
    pub fn get_from_entity(&mut self, ent: EntityId) {
        // AllShared(graph, ent): GetFromEntity(ent, true) then Evaluate -> present set.
        let mut walk = self.graph.clone();
        if !walk.mode_stat() {
            walk = walk.with_mode_stat(true);
        } else {
            walk.reset_status();
        }
        walk.get_from_entity(ent, true, 0);
        let present = walk.present_entities();
        self.get_from_iter(&present);
    }

    /// `GetFromIter` (`cxx:45-49`).
    pub fn get_from_iter(&mut self, iter: &EntityIterator) {
        self.graph.get_from_iter_overlap(iter, 1, 1, true);
        self.graph.change_status(1, 2);
    }

    /// `ResetData` (`cxx:39-43`).
    pub fn reset_data(&mut self) {
        self.graph.reset();
        self.graph.reset_status();
    }

    /// `NbTimes` (`cxx:99-108`) — `status - 1`.
    pub fn nb_times(&self, ent: EntityId) -> i32 {
        let num = self.graph.entity_number(ent);
        if num == 0 {
            return 0;
        }
        self.graph.status(num) - 1
    }
}
