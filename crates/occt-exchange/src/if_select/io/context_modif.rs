//! `IFSelect_ContextModif` (`IFSelect_ContextModif.hxx`).

use std::collections::HashSet;
use std::sync::Arc;

use crate::if_select::graph::{EntityId, EntityIterator, GraphView};
use crate::if_select::model::Protocol;

/// `IFSelect_ContextModif` — original graph + optional selection filter.
pub struct ContextModif {
    graph: GraphView,
    protocol: Option<Arc<dyn Protocol>>,
    filename: String,
    /// Selected starting entity ids; empty means "all transferred".
    selected: HashSet<EntityId>,
    filter_active: bool,
    checks: Vec<String>,
}

impl ContextModif {
    pub fn new(graph: GraphView, filename: &str) -> Self {
        Self {
            graph,
            protocol: None,
            filename: filename.to_string(),
            selected: HashSet::new(),
            filter_active: false,
            checks: Vec::new(),
        }
    }

    pub fn select(&mut self, list: &EntityIterator) {
        self.selected.clear();
        for &id in list.items() {
            self.selected.insert(id);
        }
        self.filter_active = true;
    }

    pub fn original_graph(&self) -> &GraphView {
        &self.graph
    }

    pub fn set_protocol(&mut self, proto: Arc<dyn Protocol>) {
        self.protocol = Some(proto);
    }

    pub fn protocol(&self) -> Option<Arc<dyn Protocol>> {
        self.protocol.clone()
    }

    pub fn file_name(&self) -> &str {
        &self.filename
    }

    pub fn is_selected(&self, id: EntityId) -> bool {
        if !self.filter_active {
            return true;
        }
        self.selected.contains(&id)
    }

    pub fn is_for_all(&self) -> bool {
        !self.filter_active
    }

    /// `IsForNone` — selection filter active but empty.
    pub fn is_for_none(&self) -> bool {
        self.filter_active && self.selected.is_empty()
    }

    pub fn add_fail(&mut self, msg: &str) {
        self.checks.push(format!("FAIL: {msg}"));
    }

    pub fn add_warning(&mut self, msg: &str) {
        self.checks.push(format!("WARN: {msg}"));
    }

    pub fn checks(&self) -> &[String] {
        &self.checks
    }
}
