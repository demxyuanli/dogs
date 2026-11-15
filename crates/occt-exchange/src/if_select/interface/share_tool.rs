//! `Interface_ShareTool` (`Interface_ShareTool.cxx`).

use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::InterfaceModel;

/// `Interface_ShareTool` — Graph wrapper for Shareds / Sharings / Roots.
#[derive(Clone)]
pub struct ShareTool {
    graph: GraphView,
}

impl ShareTool {
    /// From model (`cxx:47-50`) — builds Graph with ModeStat.
    pub fn from_model(model: Arc<dyn InterfaceModel>) -> Self {
        Self {
            graph: GraphView::new(model).with_mode_stat(true),
        }
    }

    /// From existing Graph (`cxx:52-55`).
    pub fn from_graph(agraph: &GraphView) -> Self {
        Self {
            graph: agraph.clone(),
        }
    }

    pub fn model(&self) -> Arc<dyn InterfaceModel> {
        self.graph.model().clone()
    }

    pub fn graph(&self) -> &GraphView {
        &self.graph
    }

    /// `RootEntities` (`cxx:95-98`).
    pub fn root_entities(&self) -> EntityIterator {
        self.graph.root_entities()
    }

    /// `IsShared` (`cxx:100-106`) — has non-empty Shareds list.
    pub fn is_shared(&self, ent: EntityId) -> bool {
        !self.graph.shareds(ent).is_empty()
    }

    /// `Shareds` (`cxx:108-112`).
    pub fn shareds(&self, ent: EntityId) -> EntityIterator {
        self.graph.shareds(ent)
    }

    /// `Sharings` (`cxx:114-118`).
    pub fn sharings(&self, ent: EntityId) -> EntityIterator {
        self.graph.sharings(ent)
    }

    /// `All` — entity plus shareds at every level (`cxx:All`).
    pub fn all(&self, ent: EntityId, _root_last: bool) -> EntityIterator {
        let mut g = self.graph.clone_with_stats();
        g.reset_status();
        g.get_from_entity(ent, true, 0);
        g.present_entities()
    }
}
