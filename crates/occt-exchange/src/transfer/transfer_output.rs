//! `Transfer_TransferOutput` (`Transfer_TransferOutput.hxx` / `.cxx`).

use std::sync::Arc;

use crate::if_select::graph::{EntityId, GraphView};
use crate::if_select::model::{InterfaceModel, Protocol};

use super::actor::ActorOfTransientProcess;
use super::process::TransientProcess;
use super::status::StatusExec;

/// `Transfer_TransferOutput`.
pub struct TransferOutput {
    tp: Arc<TransientProcess>,
    model: Arc<dyn InterfaceModel>,
}

impl TransferOutput {
    /// From actor + model (`cxx` ctor).
    pub fn from_actor(
        actor: Arc<dyn ActorOfTransientProcess>,
        amodel: Arc<dyn InterfaceModel>,
    ) -> Self {
        let tp = TransientProcess::new(amodel.nb_entities().max(100));
        tp.set_model(Some(amodel.clone()));
        tp.set_actor(Some(actor));
        Self { tp, model: amodel }
    }

    pub fn new(tp: Arc<TransientProcess>, model: Arc<dyn InterfaceModel>) -> Self {
        tp.set_model(Some(model.clone()));
        Self { tp, model }
    }

    pub fn model(&self) -> Arc<dyn InterfaceModel> {
        self.model.clone()
    }

    pub fn transient_process(&self) -> Arc<TransientProcess> {
        self.tp.clone()
    }

    /// `Transfer` one entity (`cxx`).
    pub fn transfer(&self, ent: EntityId) {
        if ent <= 0 || ent > self.model.nb_entities() {
            return;
        }
        let _ = self.tp.transfer(ent);
    }

    /// `TransferRoots` from protocol (ShareFlags UNPORTED — uses graph roots).
    pub fn transfer_roots_protocol(&self, _protocol: &dyn Protocol, g: &GraphView) {
        self.transfer_roots_graph(g);
    }

    /// `TransferRoots` from Graph.
    pub fn transfer_roots_graph(&self, g: &GraphView) {
        let roots = g.root_entities();
        for &ent in roots.items() {
            if ent <= 0 || ent > self.model.nb_entities() {
                continue;
            }
            let _ = self.tp.transfer(ent);
            self.tp.set_root(ent);
        }
    }

    /// `TransferRoots` with active protocol stand-in — all model entities as roots
    /// when no graph supplied.
    pub fn transfer_roots(&self, g: Option<&GraphView>) {
        if let Some(g) = g {
            self.transfer_roots_graph(g);
            return;
        }
        for ent in 1..=self.model.nb_entities() {
            let _ = self.tp.transfer(ent);
            self.tp.set_root(ent);
        }
    }

    /// `ListForStatus` (`cxx`).
    pub fn list_for_status(&self, normal: bool, roots: bool) -> Vec<EntityId> {
        let mut out = Vec::new();
        if roots {
            for i in 1..=self.tp.nb_roots() {
                let ent = self.tp.root(i);
                if self.entity_matches_status(ent, normal) {
                    out.push(ent);
                }
            }
        } else {
            for i in 1..=self.tp.nb_mapped() {
                let ent = self.tp.mapped(i);
                if self.entity_matches_status(ent, normal) {
                    out.push(ent);
                }
            }
        }
        out
    }

    fn entity_matches_status(&self, ent: EntityId, normal: bool) -> bool {
        let Some(b) = self.tp.find(ent) else {
            return !normal;
        };
        let st = b.status_exec();
        let abnormal = st != StatusExec::Initial && st != StatusExec::Done || !b.fails().is_empty();
        if normal {
            !abnormal
        } else {
            abnormal
        }
    }

    /// `ModelForStatus` — returns entity ids for a fresh model fill (NewEmptyModel UNPORTED).
    pub fn model_for_status(
        &self,
        _protocol: &dyn Protocol,
        normal: bool,
        roots: bool,
    ) -> Vec<EntityId> {
        self.list_for_status(normal, roots)
    }
}
