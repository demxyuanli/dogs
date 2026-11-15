//! `IFSelect_WorkSession` hub (`IFSelect_WorkSession.cxx` core).

use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

use crate::if_select::enums::ReturnStatus;
use crate::if_select::graph::{EntityIterator, GraphView};
use crate::if_select::io::{PacketList, ShareOut, ShareOutEvaluator, WorkLibrary};
use crate::if_select::model::{InterfaceModel, Protocol};
use crate::if_select::selection::{SelectPointed, Selection};
use crate::if_select::session::model_copier::{CheckIterator, ModelCopier};
use crate::if_select::signature::Signature;

/// Named session item (Selection / Dispatch / etc.).
pub enum SessionItem {
    Selection(Arc<dyn Selection>),
    Signature(Arc<dyn Signature>),
    IntParam(crate::if_select::session::IntParam),
    TextParam(String),
    Other,
}

/// `IFSelect_WorkSession` — foundational hub (not full 4k-line surface).
pub struct WorkSession {
    share_out: ShareOut,
    library: Option<Arc<dyn WorkLibrary>>,
    protocol: Option<Arc<dyn Protocol>>,
    model: Option<Arc<dyn InterfaceModel>>,
    loaded_file: String,
    err_hand: bool,
    model_stat: bool,
    sign_type: Option<Arc<dyn Signature>>,
    names: HashMap<String, SessionItem>,
    graph: Option<GraphView>,
    /// Anonymous IntParams for SessionFile (`ItemIdents(IntParam)`).
    anon_int_params: Vec<crate::if_select::session::IntParam>,
    /// Anonymous text params for SessionFile.
    anon_text_params: Vec<String>,
    file_prefix: String,
    default_file_root: String,
    file_extension: String,
    copier: ModelCopier,
    check_run: CheckIterator,
}

impl WorkSession {
    /// `IFSelect_WorkSession` ctor (`cxx:83-92`).
    pub fn new() -> Self {
        let share_out = ShareOut::new();
        let mut copier = ModelCopier::new();
        copier.set_share_out(share_out.clone_shallow());
        Self {
            share_out,
            library: None,
            protocol: None,
            model: None,
            loaded_file: String::new(),
            err_hand: true,
            model_stat: false,
            sign_type: None,
            names: HashMap::new(),
            graph: None,
            anon_int_params: Vec::new(),
            anon_text_params: Vec::new(),
            file_prefix: String::new(),
            default_file_root: String::new(),
            file_extension: String::new(),
            copier,
            check_run: CheckIterator::default(),
        }
    }

    pub fn set_error_handle(&mut self, to_handle: bool) {
        self.err_hand = to_handle;
    }

    pub fn error_handle(&self) -> bool {
        self.err_hand
    }

    pub fn share_out(&self) -> &ShareOut {
        &self.share_out
    }

    pub fn share_out_mut(&mut self) -> &mut ShareOut {
        &mut self.share_out
    }

    pub fn set_mode_stat(&mut self, mode: bool) {
        self.model_stat = mode;
    }

    pub fn get_mode_stat(&self) -> bool {
        self.model_stat
    }

    pub fn set_library(&mut self, lib: Arc<dyn WorkLibrary>) {
        self.library = Some(lib);
    }

    pub fn work_library(&self) -> Option<Arc<dyn WorkLibrary>> {
        self.library.clone()
    }

    pub fn set_protocol(&mut self, protocol: Arc<dyn Protocol>) {
        self.protocol = Some(protocol);
    }

    pub fn protocol(&self) -> Option<Arc<dyn Protocol>> {
        self.protocol.clone()
    }

    pub fn set_sign_type(&mut self, sig: Option<Arc<dyn Signature>>) {
        match &sig {
            None => {
                self.names.remove("xst-sign-type");
            }
            Some(s) => {
                self.names
                    .insert("xst-sign-type".into(), SessionItem::Signature(s.clone()));
            }
        }
        self.sign_type = sig;
    }

    pub fn sign_type(&self) -> Option<Arc<dyn Signature>> {
        self.sign_type.clone()
    }

    pub fn has_model(&self) -> bool {
        self.model.is_some()
    }

    /// `SetModel` (`cxx:143-168`) — clears graph; recomputes if protocol set.
    pub fn set_model(&mut self, model: Arc<dyn InterfaceModel>, _clear_pointed: bool) {
        self.loaded_file.clear();
        self.model = Some(model.clone());
        self.graph = None;
        self.compute_graph();
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.model.clone()
    }

    pub fn set_loaded_file(&mut self, name: &str) {
        self.loaded_file = name.to_string();
    }

    pub fn loaded_file(&self) -> &str {
        &self.loaded_file
    }

    /// `ComputeGraph` — model-table GraphView when model present.
    pub fn compute_graph(&mut self) -> bool {
        let Some(model) = &self.model else {
            return false;
        };
        if self.protocol.is_none() {
            return false;
        }
        self.graph = Some(GraphView::new(model.clone()).with_mode_stat(self.model_stat));
        true
    }

    pub fn graph(&self) -> Option<&GraphView> {
        self.graph.as_ref()
    }

    /// `ReadFile` (`cxx:172-220`).
    pub fn read_file(&mut self, filename: &Path) -> ReturnStatus {
        let Some(lib) = &self.library else {
            return ReturnStatus::RetVoid;
        };
        let Some(proto) = &self.protocol else {
            return ReturnStatus::RetVoid;
        };
        let (stat, model) = lib.read_file(filename, proto.as_ref());
        let status = if stat == 0 {
            ReturnStatus::RetDone
        } else if stat < 0 {
            ReturnStatus::RetError
        } else {
            ReturnStatus::RetFail
        };
        if status != ReturnStatus::RetDone {
            return status;
        }
        let Some(model) = model else {
            return ReturnStatus::RetVoid;
        };
        self.set_model(model, true);
        self.set_loaded_file(&filename.to_string_lossy());
        status
    }

    pub fn nb_starting_entities(&self) -> i32 {
        self.model.as_ref().map(|m| m.nb_entities()).unwrap_or(0)
    }

    pub fn add_named_selection(&mut self, name: &str, sel: Arc<dyn Selection>) {
        self.names
            .insert(name.to_string(), SessionItem::Selection(sel));
    }

    pub fn named_selection(&self, name: &str) -> Option<Arc<dyn Selection>> {
        match self.names.get(name) {
            Some(SessionItem::Selection(s)) => Some(s.clone()),
            _ => None,
        }
    }

    /// Named Selection entries for SessionFile dump (`ItemIdents(Selection)` stand-in).
    pub fn named_selections(&self) -> Vec<(String, Arc<dyn Selection>)> {
        let mut out = Vec::new();
        for (name, item) in &self.names {
            if let SessionItem::Selection(s) = item {
                out.push((name.clone(), s.clone()));
            }
        }
        out.sort_by(|a, b| a.0.cmp(&b.0));
        out
    }

    /// Named + anonymous IntParams for SessionFile (`cxx:241-264`).
    pub fn int_param_entries(&self) -> Vec<(Option<String>, i32)> {
        let mut out = Vec::new();
        for (name, item) in &self.names {
            if let SessionItem::IntParam(p) = item {
                out.push((Some(name.clone()), p.value()));
            }
        }
        for p in &self.anon_int_params {
            out.push((None, p.value()));
        }
        out.sort_by(|a, b| a.0.cmp(&b.0));
        out
    }

    /// Named + anonymous TextParams for SessionFile (`cxx:266-288`).
    pub fn text_param_entries(&self) -> Vec<(Option<String>, String)> {
        let mut out = Vec::new();
        for (name, item) in &self.names {
            if let SessionItem::TextParam(t) = item {
                out.push((Some(name.clone()), t.clone()));
            }
        }
        for t in &self.anon_text_params {
            out.push((None, t.clone()));
        }
        out.sort_by(|a, b| a.0.cmp(&b.0));
        out
    }

    pub fn add_int_param(&mut self, name: Option<&str>, val: i32) {
        let mut p = crate::if_select::session::IntParam::new();
        p.set_value(val);
        match name {
            Some(n) if !n.is_empty() => {
                self.names
                    .insert(n.to_string(), SessionItem::IntParam(p));
            }
            _ => self.anon_int_params.push(p),
        }
    }

    pub fn add_text_param(&mut self, name: Option<&str>, text: &str) {
        match name {
            Some(n) if !n.is_empty() => {
                self.names
                    .insert(n.to_string(), SessionItem::TextParam(text.to_string()));
            }
            _ => self.anon_text_params.push(text.to_string()),
        }
    }

    pub fn file_prefix(&self) -> &str {
        &self.file_prefix
    }
    pub fn set_file_prefix(&mut self, s: &str) {
        self.file_prefix = s.to_string();
    }
    pub fn default_file_root(&self) -> &str {
        &self.default_file_root
    }
    pub fn set_default_file_root(&mut self, s: &str) {
        self.default_file_root = s.to_string();
    }
    pub fn file_extension(&self) -> &str {
        &self.file_extension
    }
    pub fn set_file_extension(&mut self, s: &str) {
        self.file_extension = s.to_string();
    }

    /// NbSources stand-in — SelectionIterator fill; returns 0 until Part A wires.
    pub fn nb_sources(&self, _sel: &dyn Selection) -> i32 {
        0
    }

    pub fn is_loaded(&self) -> bool {
        self.model.is_some() && self.graph.is_some()
    }

    pub fn copier(&self) -> &ModelCopier {
        &self.copier
    }

    pub fn copier_mut(&mut self) -> &mut ModelCopier {
        &mut self.copier
    }

    pub fn check_run(&self) -> &CheckIterator {
        &self.check_run
    }

    /// `EvaluateFile` (`cxx:2212-2251`).
    pub fn evaluate_file(&mut self) {
        if !self.is_loaded() {
            return;
        }
        let Some(lib) = self.library.clone() else {
            return;
        };
        let Some(proto) = self.protocol.clone() else {
            return;
        };
        let Some(g) = self.graph.clone() else {
            return;
        };
        let mut eval = ShareOutEvaluator::from_share_out(&self.share_out, &g);
        let checks = self.copier.copy(&mut eval, lib.as_ref(), proto);
        if !checks.is_empty_fails() {
            println!("  **    EvaluateFile has produced Check Messages :    **");
        }
        if let Some(ref mut graph) = self.graph {
            let _ = self.copier.set_remaining(graph);
        }
        self.check_run = checks;
    }

    pub fn nb_files(&self) -> i32 {
        self.copier.nb_files()
    }

    pub fn file_model(&self, num: i32) -> Option<Arc<dyn InterfaceModel>> {
        self.copier.file_model(num)
    }

    pub fn file_name(&self, num: i32) -> &str {
        self.copier.file_name(num)
    }

    /// `BeginSentFiles` (`cxx:2286-2289`).
    pub fn begin_sent_files(&mut self, record: bool) {
        self.copier
            .begin_sent_files(Some(&mut self.share_out), record);
    }

    pub fn sent_files(&self) -> Option<&[String]> {
        self.copier.sent_files()
    }

    /// `ClearFile` — clear memorized split models.
    pub fn clear_file(&mut self) {
        self.copier.clear_result();
    }

    /// `SendSplit` (`cxx:2304-2414`).
    pub fn send_split(&mut self) -> bool {
        let mut checks = CheckIterator::default();
        let Some(lib) = self.library.clone() else {
            checks.add_fail("WorkLibrary undefined");
            self.check_run = checks;
            return false;
        };
        if !self.is_loaded() {
            println!(" ***  Data for SendSplit not available  ***");
            checks.add_fail("Data not available");
            self.check_run = checks;
            return false;
        }
        let proto = self.protocol.clone();
        if self.nb_files() > 0 {
            let Some(proto) = proto else {
                checks.add_fail("Protocol undefined");
                self.check_run = checks;
                return false;
            };
            checks = self.copier.send_copied(lib.as_ref(), proto);
        } else {
            let Some(g) = self.graph.clone() else {
                return false;
            };
            let nbd = self.share_out.nb_dispatches();
            let mut nf = 0i32;
            print!(" SendSplit .. ");
            for i in 1..=nbd {
                let Some(disp) = self.share_out.dispatch(i) else {
                    continue;
                };
                let packs = disp.packets(&g);
                for packet in packs.packets {
                    if packet.is_empty() {
                        continue;
                    }
                    let mut sp = SelectPointed::new();
                    sp.set_list(&packet);
                    nf += 1;
                    let mut filnam = format!("_{nf}");
                    if let Some(root) = disp.root_name() {
                        filnam = format!("{root}{filnam}");
                    } else if !self.default_file_root.is_empty() {
                        filnam = format!("{}{filnam}", self.default_file_root);
                    }
                    if !self.file_prefix.is_empty() {
                        filnam = format!("{}{filnam}", self.file_prefix);
                    }
                    if !self.file_extension.is_empty() {
                        filnam.push_str(&self.file_extension);
                    }
                    let stat = self.send_selected(&filnam, &sp, false);
                    if stat != ReturnStatus::RetDone {
                        println!("File {filnam} failed");
                    }
                }
            }
            println!(" .. Files Written : {nf}");
        }
        self.check_run = checks;
        true
    }

    /// `EvalSplit` (`cxx:2418-2427`).
    pub fn eval_split(&self) -> Option<PacketList> {
        if !self.is_loaded() {
            return None;
        }
        let g = self.graph.as_ref()?;
        let mut eval = ShareOutEvaluator::from_share_out(&self.share_out, g);
        Some(eval.as_packet_list(false))
    }

    /// `SentList` (`cxx:2431-2450`).
    pub fn sent_list(&self, newcount: i32) -> EntityIterator {
        let mut iter = EntityIterator::new();
        let Some(g) = &self.graph else {
            return iter;
        };
        let nb = g.size();
        for i in 1..=nb {
            let stat = g.status(i);
            if (stat > 0 && newcount < 0) || stat == newcount {
                iter.get_one_item(i);
            }
        }
        iter
    }

    /// `MaxSendingCount` (`cxx:2454-2473`).
    pub fn max_sending_count(&self) -> i32 {
        let Some(g) = &self.graph else {
            return 0;
        };
        let mut newcount = 0i32;
        for i in 1..=g.size() {
            let stat = g.status(i);
            if stat > newcount {
                newcount = stat;
            }
        }
        newcount
    }

    /// `SendAll` (`cxx:2579-2635`).
    pub fn send_all(&mut self, filename: &str, computegraph: bool) -> ReturnStatus {
        if !self.is_loaded() && !computegraph {
            return ReturnStatus::RetVoid;
        }
        let mut checks = CheckIterator::default();
        let Some(lib) = self.library.clone() else {
            checks.add_fail("WorkLibrary undefined");
            self.check_run = checks;
            return ReturnStatus::RetError;
        };
        if computegraph {
            self.compute_graph();
        }
        let Some(g) = self.graph.clone() else {
            return ReturnStatus::RetVoid;
        };
        checks = self
            .copier
            .send_all(filename, &g, lib.as_ref(), self.protocol.clone());
        if !checks.is_empty_fails() {
            // Main fail present
            if checks.fails.iter().any(|f| f.contains("Abandon")) {
                self.check_run = checks;
                return ReturnStatus::RetStop;
            }
        }
        if self.loaded_file.is_empty() {
            self.loaded_file = filename.to_string();
        }
        self.check_run = checks.clone();
        if checks.is_empty_fails() {
            ReturnStatus::RetDone
        } else {
            ReturnStatus::RetError
        }
    }

    /// `SendSelected` (`cxx:2639-2692`).
    pub fn send_selected(
        &mut self,
        filename: &str,
        sel: &dyn Selection,
        computegraph: bool,
    ) -> ReturnStatus {
        if !self.is_loaded() {
            return ReturnStatus::RetVoid;
        }
        let mut checks = CheckIterator::default();
        let Some(lib) = self.library.clone() else {
            checks.add_fail("WorkLibrary undefined");
            self.check_run = checks;
            return ReturnStatus::RetVoid;
        };
        if computegraph {
            self.compute_graph();
        }
        let Some(g) = self.graph.clone() else {
            return ReturnStatus::RetVoid;
        };
        let iter = sel.unique_result(&g);
        if iter.nb_entities() == 0 {
            return ReturnStatus::RetVoid;
        }
        checks = self.copier.send_selected(
            filename,
            &g,
            lib.as_ref(),
            self.protocol.clone(),
            &iter,
        );
        if let Some(ref mut graph) = self.graph {
            let _ = self.copier.set_remaining(graph);
        }
        self.check_run = checks.clone();
        if checks.is_empty_fails() {
            ReturnStatus::RetDone
        } else {
            ReturnStatus::RetError
        }
    }

    /// `WriteFile` all (`cxx:2696-2708`).
    pub fn write_file(&mut self, filename: &str) -> ReturnStatus {
        if self.work_library().is_none() {
            return ReturnStatus::RetVoid;
        }
        self.compute_graph();
        if !self.is_loaded() {
            return ReturnStatus::RetVoid;
        }
        self.send_all(filename, false)
    }

    /// `WriteFile` selected (`cxx:2712+`).
    pub fn write_file_selected(
        &mut self,
        filename: &str,
        sel: &dyn Selection,
    ) -> ReturnStatus {
        if self.work_library().is_none() {
            return ReturnStatus::RetVoid;
        }
        self.compute_graph();
        self.send_selected(filename, sel, false)
    }
}

impl Default for WorkSession {
    fn default() -> Self {
        Self::new()
    }
}
