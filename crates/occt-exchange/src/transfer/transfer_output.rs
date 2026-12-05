//! `Transfer_TransferOutput` (`Transfer_TransferOutput.hxx` / `.cxx`).

use std::sync::Arc;

use occt_core::message::{ProgressRange, ProgressScope};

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

    /// `Transfer(obj, theProgress)` (`Transfer_TransferOutput.cxx:63-88`).
    pub fn transfer(&self, ent: EntityId) {
        self.transfer_with_progress(ent, &ProgressRange::default());
    }

    /// `Transfer(obj, theProgress)` with the caller's range (`cxx:63-88`).
    pub fn transfer_with_progress(&self, ent: EntityId, the_progress: &ProgressRange) {
        if ent <= 0 || ent > self.model.nb_entities() {
            return;
        }
        let _ = self.tp.transfer_with_progress(ent, the_progress);
    }

    /// `TransferRoots` from protocol (ShareFlags UNPORTED — uses graph roots).
    pub fn transfer_roots_protocol(&self, _protocol: &dyn Protocol, g: &GraphView) {
        self.transfer_roots_graph(g);
    }

    /// `TransferRoots` from Graph.
    pub fn transfer_roots_graph(&self, g: &GraphView) {
        self.transfer_roots_graph_with_progress(g, &ProgressRange::default());
    }

    /// `TransferRoots(G, theProgress)` (`Transfer_TransferOutput.cxx:119-138`).
    ///
    /// `Message_ProgressScope aPS(theProgress, nullptr, list.NbEntities())` (`cxx:126`),
    /// loop condition `list.More() && aPS.More()` (`cxx:127`), `theproc->Transfer(ent,
    /// aPS.Next())` (`cxx:132`).
    pub fn transfer_roots_graph_with_progress(&self, g: &GraphView, the_progress: &ProgressRange) {
        let roots = g.root_entities();
        let a_ps = ProgressScope::new(
            the_progress,
            None,
            roots.items().len() as f64,
            false,
        );
        for &ent in roots.items() {
            if !a_ps.more() {
                break;
            }
            if ent <= 0 || ent > self.model.nb_entities() {
                continue;
            }
            let _ = self.tp.transfer_with_progress(ent, &a_ps.next_step());
            self.tp.set_root(ent);
        }
    }

    /// `TransferRoots` with active protocol stand-in — all model entities as roots
    /// when no graph supplied.
    pub fn transfer_roots(&self, g: Option<&GraphView>) {
        self.transfer_roots_with_progress(g, &ProgressRange::default());
    }

    /// `TransferRoots` with progress (`Transfer_TransferOutput.cxx:94-117`).
    pub fn transfer_roots_with_progress(&self, g: Option<&GraphView>, the_progress: &ProgressRange) {
        if let Some(g) = g {
            self.transfer_roots_graph_with_progress(g, the_progress);
            return;
        }
        let a_ps = ProgressScope::new(
            the_progress,
            None,
            self.model.nb_entities() as f64,
            false,
        );
        for ent in 1..=self.model.nb_entities() {
            if !a_ps.more() {
                break;
            }
            let _ = self.tp.transfer_with_progress(ent, &a_ps.next_step());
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
