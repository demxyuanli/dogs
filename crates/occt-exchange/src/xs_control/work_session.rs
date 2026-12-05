//! `XSControl_WorkSession` (`XSControl_WorkSession.cxx`).
//!
//! Composes `if_select::WorkSession` and adds Controller / TransferReader /
//! TransferWriter / Vars.

use std::collections::HashMap;
use std::path::Path;
use std::sync::{Arc, Mutex, OnceLock};

use occt_core::message::ProgressRange;
use occt_topo::shape::TopoShape;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;
use crate::if_select::selection::Selection;
use crate::if_select::session::model_copier::CheckIterator;
use crate::if_select::session::WorkSession as IfWorkSession;
use crate::if_select::signature::Signature;
use crate::transfer::binder::SimpleBinderOfTransient;
use crate::transfer::process::TransientProcess;
use crate::transfer::result::ResultFromModel;

use super::controller::{recorded, Controller};
use super::transfer_reader::TransferReader;
use super::transfer_writer::TransferWriter;
use super::vars::Vars;

fn global_mutex() -> &'static Mutex<()> {
    static M: OnceLock<Mutex<()>> = OnceLock::new();
    M.get_or_init(|| Mutex::new(()))
}

/// `XSControl_WorkSession`.
pub struct XsWorkSession {
    base: IfWorkSession,
    controller: Option<Arc<dyn Controller>>,
    transfer_reader: Arc<TransferReader>,
    transfer_writer: Arc<TransferWriter>,
    context: HashMap<String, Arc<dyn std::any::Any + Send + Sync>>,
    vars: Arc<Vars>,
}

impl XsWorkSession {
    /// `XSControl_WorkSession()` (`cxx:50-55`).
    pub fn new() -> Self {
        Self {
            base: IfWorkSession::new(),
            controller: None,
            transfer_reader: TransferReader::new(),
            transfer_writer: TransferWriter::new(),
            context: HashMap::new(),
            vars: Vars::new(),
        }
    }

    pub fn base(&self) -> &IfWorkSession {
        &self.base
    }

    pub fn base_mut(&mut self) -> &mut IfWorkSession {
        &mut self.base
    }

    /// `ClearData` (`cxx:59-81`).
    pub fn clear_data(&mut self, mode: i32) {
        if (1..=4).contains(&mode) {
            // IFSelect ClearData — partial: clear model/graph for mode 1.
            if mode == 1 {
                self.base.set_model(
                    Arc::new(crate::if_select::model::EmptyModel) as Arc<dyn InterfaceModel>,
                    true,
                );
            }
        }
        if mode == 5 || mode == 7 {
            self.transfer_reader.clear(-1);
            self.transfer_writer.clear(-1);
        }
        if mode == 6 {
            self.transfer_reader.clear(1);
        }
        self.transfer_reader.set_graph(self.base.graph().cloned());
    }

    /// `SelectNorm` (`cxx:85-104`).
    pub fn select_norm(&mut self, normname: &str) -> bool {
        let _lock = global_mutex().lock().unwrap_or_else(|e| e.into_inner());
        self.transfer_reader.clear(-1);
        let Some(newadapt) = recorded(normname) else {
            return false;
        };
        if let Some(ref cur) = self.controller {
            if Arc::ptr_eq(cur, &newadapt) {
                return true;
            }
        }
        self.set_controller(newadapt);
        true
    }

    /// `SetController` (`cxx:108-126`).
    pub fn set_controller(&mut self, ctl: Arc<dyn Controller>) {
        self.controller = Some(ctl.clone());
        if let Some(lib) = ctl.work_library() {
            self.base.set_library(lib);
        }
        if let Some(proto) = ctl.protocol() {
            self.base.set_protocol(proto);
        }
        // ClearItems / ClearFinalModifiers / ClearShareOut / ClearFile — partial.
        self.base.share_out_mut().clear(false);

        ctl.customise(self);

        self.transfer_reader
            .set_controller(Some(ctl.clone()));
        self.transfer_writer.set_controller(Some(ctl));
    }

    pub fn selected_norm(&self, rsc: bool) -> String {
        match &self.controller {
            Some(c) => c.name(rsc).to_string(),
            None => String::new(),
        }
    }

    pub fn norm_adaptor(&self) -> Option<Arc<dyn Controller>> {
        self.controller.clone()
    }

    pub fn context(&self) -> &HashMap<String, Arc<dyn std::any::Any + Send + Sync>> {
        &self.context
    }

    pub fn set_all_context(
        &mut self,
        ctx: HashMap<String, Arc<dyn std::any::Any + Send + Sync>>,
    ) {
        self.context = ctx.clone();
        self.transfer_reader.set_context_map(ctx);
    }

    pub fn clear_context(&mut self) {
        self.context.clear();
        self.transfer_reader.set_context_map(HashMap::new());
    }

    /// `InitTransferReader` (`cxx:317-378`).
    pub fn init_transfer_reader(&mut self, mode: i32) {
        if mode == 0 || mode == 5 {
            self.transfer_reader.clear(-1);
        }
        self.set_transfer_reader(self.transfer_reader.clone());

        if mode == 1 {
            self.transfer_reader.clear(-1);
        }
        if mode == 2 {
            let tp = match self.transfer_reader.transient_process() {
                Some(tp) => tp,
                None => {
                    let tp = TransientProcess::new(100);
                    self.transfer_reader.set_transient_process(Some(tp.clone()));
                    tp.set_graph(self.base.graph().cloned());
                    tp
                }
            };
            for ent in self.transfer_reader.recorded_list() {
                tp.set_root(ent);
            }
        }
        if mode == 3 {
            let Some(tp) = self.transfer_reader.transient_process() else {
                return;
            };
            for i in 1..=tp.nb_roots() {
                self.transfer_reader.record_result(tp.root(i));
            }
        }
        if mode == 4 || mode == 5 {
            self.transfer_reader.begin_transfer();
        }
    }

    /// `SetTransferReader` (`cxx:382-403`).
    pub fn set_transfer_reader(&mut self, tr: Arc<TransferReader>) {
        self.transfer_reader = tr.clone();
        tr.set_controller(self.controller.clone());
        tr.set_graph(self.base.graph().cloned());
        if tr.transient_process().is_some() {
            return;
        }
        let nb = self
            .base
            .model()
            .map(|m| m.nb_entities() + 100)
            .unwrap_or(100);
        let tp = TransientProcess::new(nb);
        tp.set_graph(self.base.graph().cloned());
        tp.set_error_handle(true);
        tr.set_transient_process(Some(tp));
    }

    pub fn transfer_reader(&self) -> Arc<TransferReader> {
        self.transfer_reader.clone()
    }

    pub fn transfer_writer(&self) -> Arc<TransferWriter> {
        self.transfer_writer.clone()
    }

    pub fn map_reader(&self) -> Option<Arc<TransientProcess>> {
        self.transfer_reader.transient_process()
    }

    pub fn set_map_reader(&mut self, tp: Arc<TransientProcess>) -> bool {
        if tp.model().is_none() {
            tp.set_model(self.base.model());
        }
        tp.set_graph(self.base.graph().cloned());
        match (tp.model(), self.base.model()) {
            (Some(a), Some(b)) if Arc::ptr_eq(&a, &b) => {}
            (Some(_), Some(_)) => return false,
            _ => {}
        }
        self.transfer_reader.clear(-1);
        self.set_transfer_reader(self.transfer_reader.clone());
        self.transfer_reader.set_transient_process(Some(tp));
        true
    }

    /// `Result` (`cxx:442-480`).
    pub fn result(
        &self,
        ent: EntityId,
        mode: i32,
    ) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        let ouca = mode % 10;
        let kica = mode / 10;
        let mut resu: Option<Arc<ResultFromModel>> = None;
        if ouca != 1 {
            resu = self.transfer_reader.final_result(ent);
        }
        if mode == 20 {
            // ResultFromModel returned as opaque Any via Arc wrap of entity number + flag.
            return resu.map(|r| {
                let n = r.main_number();
                Arc::new(n) as Arc<dyn std::any::Any + Send + Sync>
            });
        }
        let mut binder = resu.and_then(|r| r.main_result()).and_then(|m| m.binder());
        if binder.is_none() && ouca > 0 {
            binder = self
                .transfer_reader
                .transient_process()
                .and_then(|tp| tp.find(ent));
        }
        if kica == 1 {
            return binder.map(|b| b.as_any_arc());
        }
        if let Some(b) = &binder {
            if let Some(simple) = b.as_any().downcast_ref::<SimpleBinderOfTransient>() {
                if let Some(r) = simple.result() {
                    return Some(r);
                }
            }
        }
        binder.map(|b| b.as_any_arc())
    }

    /// `TransferReadOne` (`cxx:488-506`).
    pub fn transfer_read_one(&mut self, ents: &[EntityId]) -> i32 {
        if ents.is_empty() {
            return self.transfer_read_roots();
        }
        if ents.len() == 1 {
            return self.transfer_reader.transfer_one(ents[0], true);
        }
        self.transfer_reader.transfer_list(ents, true)
    }

    /// `TransferReadRoots` (`cxx:510-513`).
    pub fn transfer_read_roots(&mut self) -> i32 {
        let Some(g) = self.base.graph().cloned() else {
            return 0;
        };
        self.transfer_reader.transfer_roots(&g)
    }

    /// `NewModel` (`cxx:521-541`).
    pub fn new_model(&mut self) -> Option<Arc<dyn InterfaceModel>> {
        let _lock = global_mutex().lock().unwrap_or_else(|e| e.into_inner());
        let ctl = self.controller.as_ref()?;
        let newmod = ctl.new_model()?;
        self.base.set_model(newmod.clone(), true);
        if let Some(tp) = self.transfer_reader.transient_process() {
            tp.clear();
        }
        self.transfer_reader.clear(3);
        self.transfer_writer.clear(-1);
        Some(newmod)
    }

    /// `TransferWriteShape` (`cxx:545-576`).
    pub fn transfer_write_shape(&mut self, shape: &TopoShape, compgraph: bool) -> ReturnStatus {
        self.transfer_write_shape_with_progress(shape, compgraph, &ProgressRange::default())
    }

    /// `TransferWriteShape(shape, compgraph, theProgress)` (`cxx:545-575`).
    pub fn transfer_write_shape_with_progress(
        &mut self,
        shape: &TopoShape,
        compgraph: bool,
        the_progress: &ProgressRange,
    ) -> ReturnStatus {
        let _lock = global_mutex().lock().unwrap_or_else(|e| e.into_inner());
        if self.controller.is_none() {
            return ReturnStatus::RetError;
        }
        let Some(model) = self.base.model() else {
            return ReturnStatus::RetVoid;
        };
        let status =
            self.transfer_writer
                .transfer_write_shape_with_progress(model, shape, the_progress);
        if compgraph {
            self.base.compute_graph();
        }
        status
    }

    pub fn transfer_write_check_list(&self) -> CheckIterator {
        match self.base.model() {
            Some(m) => self.transfer_writer.result_check_list(m.as_ref()),
            None => CheckIterator::default(),
        }
    }

    pub fn vars(&self) -> Arc<Vars> {
        self.vars.clone()
    }

    pub fn set_vars(&mut self, vars: Arc<Vars>) {
        self.vars = vars;
    }

    // ---- Delegates used by Reader / Customise ----

    pub fn read_file(&mut self, filename: &Path) -> ReturnStatus {
        self.base.read_file(filename)
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.base.model()
    }

    pub fn send_all(&mut self, filename: &str) -> ReturnStatus {
        self.base.send_all(filename, true)
    }

    pub fn add_named_selection(&mut self, name: &str, sel: Arc<dyn Selection>) {
        self.base.add_named_selection(name, sel);
    }

    pub fn named_selection(&self, name: &str) -> Option<Arc<dyn Selection>> {
        self.base.named_selection(name)
    }

    pub fn add_named_signature(&mut self, name: &str, sig: Arc<dyn Signature>) {
        // Store via set_sign_type path for one; others via WorkSession names if extended.
        let _ = (name, sig);
        // Partial: only sign_type slot fully wired in if_select WorkSession.
    }

    pub fn set_sign_type(&mut self, sig: Option<Arc<dyn Signature>>) {
        self.base.set_sign_type(sig);
    }

    pub fn print_transfer_status(&self, num: i32, wri: bool) -> bool {
        if num == 0 {
            return false;
        }
        if wri {
            let fp = self.transfer_writer.finder_process();
            let max = fp.nb_mapped();
            if num > 0 && num > max {
                return false;
            }
            println!("Transfer Write item n0.{num} of {max}");
            true
        } else {
            let Some(tp) = self.transfer_reader.transient_process() else {
                return false;
            };
            let max = tp.nb_mapped();
            if num > 0 && num > max {
                return false;
            }
            println!("Transfer Read item n0.{num} of {max}");
            true
        }
    }
}

impl Default for XsWorkSession {
    fn default() -> Self {
        Self::new()
    }
}
