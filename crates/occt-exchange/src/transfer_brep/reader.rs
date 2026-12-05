//! `TransferBRep_Reader` (`TransferBRep_Reader.cxx`).

use std::sync::Arc;

use occt_core::message::{ProgressRange, ProgressScope};
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;
use crate::if_select::model::{InterfaceModel, Protocol};
use crate::if_select::session::model_copier::CheckIterator;
use crate::transfer::actor::ActorOfTransientProcess;
use crate::transfer::process::TransientProcess;

use super::shapes::{shape_result, shapes_from_process};

/// `TransferBRep_Reader` — lite session reader over TransientProcess.
pub struct TransferBRepReader {
    process: Option<Arc<TransientProcess>>,
    model: Option<Arc<dyn InterfaceModel>>,
    protocol: Option<Arc<dyn Protocol>>,
    actor: Option<Arc<dyn ActorOfTransientProcess>>,
    done: bool,
    file_status: i32,
    mode_new_transfer: bool,
    shapes: Vec<TopoShape>,
    transients: Vec<EntityId>,
}

impl TransferBRepReader {
    /// Ctor (`cxx:30-37`).
    pub fn new() -> Self {
        Self {
            process: None,
            model: None,
            protocol: None,
            actor: None,
            done: false,
            file_status: 0,
            mode_new_transfer: false,
            shapes: Vec::new(),
            transients: Vec::new(),
        }
    }

    pub fn set_protocol(&mut self, protocol: Arc<dyn Protocol>) {
        self.protocol = Some(protocol);
    }

    pub fn protocol(&self) -> Option<Arc<dyn Protocol>> {
        self.protocol.clone()
    }

    pub fn set_actor(&mut self, actor: Arc<dyn ActorOfTransientProcess>) {
        self.actor = Some(actor);
    }

    pub fn actor(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        self.actor.clone()
    }

    pub fn set_file_status(&mut self, status: i32) {
        self.file_status = status;
    }

    pub fn file_status(&self) -> i32 {
        self.file_status
    }

    pub fn file_not_found(&self) -> bool {
        self.file_status < 0
    }

    pub fn syntax_error(&self) -> bool {
        self.file_status > 0
    }

    /// `SetModel` (`cxx:79-83`) — clears results.
    pub fn set_model(&mut self, model: Arc<dyn InterfaceModel>) {
        self.model = Some(model);
        self.clear();
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.model.clone()
    }

    /// `Clear` (`cxx:90-95`).
    pub fn clear(&mut self) {
        self.done = false;
        self.shapes.clear();
        self.transients.clear();
    }

    pub fn mode_new_transfer(&self) -> bool {
        self.mode_new_transfer
    }

    pub fn set_mode_new_transfer(&mut self, v: bool) {
        self.mode_new_transfer = v;
    }

    /// `BeginTransfer` (`cxx:121-142`).
    pub fn begin_transfer(&mut self) -> bool {
        self.done = false;
        let Some(model) = self.model.clone() else {
            return false;
        };
        let nb = model.nb_entities();
        if self.mode_new_transfer || self.process.is_none() {
            let tp = TransientProcess::new(nb);
            tp.set_model(Some(model));
            if let Some(actor) = &self.actor {
                tp.set_actor(Some(actor.clone()));
            }
            self.process = Some(tp);
        } else if let Some(tp) = &self.process {
            tp.clear();
            tp.set_model(Some(model));
            if let Some(actor) = &self.actor {
                tp.set_actor(Some(actor.clone()));
            }
        }
        self.prepare_transfer();
        true
    }

    /// `PrepareTransfer` (`cxx:160`) — empty hook for subclasses.
    pub fn prepare_transfer(&mut self) {}

    /// `EndTransfer` (`cxx:144-158`).
    pub fn end_transfer(&mut self) {
        let Some(tp) = self.process.clone() else {
            return;
        };
        self.shapes.extend(shapes_from_process(tp.as_ref(), true));
        for i in 1..=tp.nb_roots() {
            let ent = tp.root(i);
            if tp.find_transient(ent).is_some() {
                self.transients.push(ent);
            }
        }
        self.done = true;
    }

    /// `TransferRoots` (`cxx:162-173`).
    pub fn transfer_roots(&mut self) {
        self.transfer_roots_with_progress(&ProgressRange::default())
    }

    /// `TransferRoots(theProgress)` (`cxx:162-173`): `TP.TransferRoots(theProto,
    /// theProgress)` (`cxx:171`) hands the range to each root transfer.
    pub fn transfer_roots_with_progress(&mut self, the_progress: &ProgressRange) {
        self.clear();
        if !self.begin_transfer() {
            return;
        }
        let Some(tp) = self.process.clone() else {
            return;
        };
        let Some(model) = self.model.clone() else {
            return;
        };
        // `TransferBRep_Reader::TransferRoots` — ShareFlags roots (entities not
        // shared), not every model entity (`TransferBRep_Reader.cxx`).
        let mut flags = crate::if_select::ShareFlags::new();
        let nb = model.nb_entities();
        flags.recompute(nb);
        if let Some(tp_graph) = tp.graph() {
            for i in 1..=nb {
                let shareds = tp_graph.shareds(i);
                for &s in shareds.items() {
                    flags.set_shared(s, true);
                }
            }
        } else {
            // No graph: fall back to Graph-equivalent empty sharings => all roots.
        }
        flags.compute_roots();
        for &root in flags.roots() {
            tp.set_root(root);
            if let Some(actor) = &self.actor {
                let _ = actor.transfer(root, tp.as_ref(), the_progress);
            }
        }
        self.end_transfer();
    }

    /// `Transfer(num)` (`cxx:175-199`).
    pub fn transfer_one(&mut self, num: i32) -> bool {
        self.transfer_one_with_progress(num, &ProgressRange::default())
    }

    /// `Transfer(num, theProgress)` (`cxx:175-199`): `TP.Transfer(ent, theProgress)`
    /// (`cxx:195`).
    pub fn transfer_one_with_progress(&mut self, num: i32, the_progress: &ProgressRange) -> bool {
        if !self.begin_transfer() {
            return false;
        }
        let Some(model) = self.model.clone() else {
            return false;
        };
        if num <= 0 || num > model.nb_entities() {
            return false;
        }
        let Some(tp) = self.process.clone() else {
            return false;
        };
        let ent = num as EntityId;
        if let Some(actor) = &self.actor {
            let _ = actor.transfer(ent, tp.as_ref(), the_progress);
        }
        tp.set_root(ent);
        self.end_transfer();
        true
    }

    /// `TransferList` (`cxx:201-241`).
    pub fn transfer_list(&mut self, list: &[EntityId]) {
        self.transfer_list_with_progress(list, &ProgressRange::default())
    }

    /// `TransferList(theProgress)` (`cxx:201-241`): one scope over the list
    /// length (`cxx:221`), one step per item (`cxx:224`).
    pub fn transfer_list_with_progress(&mut self, list: &[EntityId], the_progress: &ProgressRange) {
        if !self.begin_transfer() {
            return;
        }
        let Some(model) = self.model.clone() else {
            return;
        };
        let Some(tp) = self.process.clone() else {
            return;
        };
        // `cxx:221`: `Message_ProgressScope aPS(theProgress, nullptr, nb)`.
        let a_ps = ProgressScope::new(the_progress, None, list.len() as f64, false);
        // `cxx:222`: `for (i = 1; i <= nb && aPS.More(); i++)`.
        for &ent in list {
            if !a_ps.more() {
                break;
            }
            // `cxx:224`: `Message_ProgressRange aRange = aPS.Next()`.
            let a_range = a_ps.next_step();
            if ent <= 0 || ent > model.nb_entities() {
                continue;
            }
            if let Some(actor) = &self.actor {
                let _ = actor.transfer(ent, tp.as_ref(), &a_range);
            }
            tp.set_root(ent);
        }
        self.end_transfer();
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn nb_shapes(&self) -> usize {
        self.shapes.len()
    }

    pub fn shapes(&self) -> &[TopoShape] {
        &self.shapes
    }

    pub fn shape(&self, num: i32) -> Option<&TopoShape> {
        if num <= 0 || num as usize > self.shapes.len() {
            return None;
        }
        Some(&self.shapes[(num as usize) - 1])
    }

    /// `OneShape` (`cxx:265-288`).
    pub fn one_shape(&self) -> Option<TopoShape> {
        match self.shapes.len() {
            0 => None,
            1 => Some(self.shapes[0].clone()),
            _ => {
                Some(TopoBuilder::new().make_compound_of(&self.shapes).0)
            }
        }
    }

    pub fn shape_result(&self, ent: EntityId) -> Option<TopoShape> {
        let tp = self.process.as_ref()?;
        shape_result(tp.as_ref(), ent)
    }

    pub fn nb_transients(&self) -> usize {
        self.transients.len()
    }

    pub fn transient(&self, num: i32) -> Option<EntityId> {
        if num <= 0 || num as usize > self.transients.len() {
            return None;
        }
        Some(self.transients[(num as usize) - 1])
    }

    pub fn check_status_result(&self, _with_print: bool) -> bool {
        let Some(tp) = &self.process else {
            return true;
        };
        tp.check_list(false).is_empty_fails()
    }

    pub fn check_list_result(&self) -> CheckIterator {
        if let Some(tp) = &self.process {
            tp.check_list(false)
        } else {
            CheckIterator::default()
        }
    }

    pub fn transient_process(&self) -> Option<Arc<TransientProcess>> {
        self.process.clone()
    }

    pub fn set_transient_process(&mut self, tp: Arc<TransientProcess>) {
        self.process = Some(tp);
    }

    pub fn mark_done(&mut self) {
        self.done = true;
    }
}

impl Default for TransferBRepReader {
    fn default() -> Self {
        Self::new()
    }
}
