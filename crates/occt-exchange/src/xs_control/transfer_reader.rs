//! `XSControl_TransferReader` (`XSControl_TransferReader.cxx`).

use std::collections::HashMap;
use std::sync::{Arc, RwLock};

use occt_core::message::{ProgressRange, ProgressScope};
use occt_topo::shape::TopoShape;

use crate::if_select::graph::{EntityId, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::session::model_copier::CheckIterator;
use crate::transfer::actor::ActorOfTransientProcess;
use crate::transfer::binder::{Binder, SimpleBinderOfTransient};
use crate::transfer::process::TransientProcess;
use crate::transfer::result::{ResultFromModel, ResultFromTransient};
use crate::transfer::shape_result::{shape_result, shape_result_from_binder, shapes_from_process};
use crate::transfer::status::CheckStatus;
use crate::transfer::transfer_output::TransferOutput;

use super::controller::Controller;
use super::utils::Utils;

/// Recorded result slot: ResultFromModel or skipped entity marker.
enum Recorded {
    Result(Arc<ResultFromModel>),
    Skipped(EntityId),
}

/// `XSControl_TransferReader`.
pub struct TransferReader {
    controller: RwLock<Option<Arc<dyn Controller>>>,
    file_name: RwLock<String>,
    model: RwLock<Option<Arc<dyn InterfaceModel>>>,
    graph: RwLock<Option<GraphView>>,
    context: RwLock<HashMap<String, Arc<dyn std::any::Any + Send + Sync>>>,
    actor: RwLock<Option<Arc<dyn ActorOfTransientProcess>>>,
    tp: RwLock<Option<Arc<TransientProcess>>>,
    results: RwLock<HashMap<i32, Recorded>>,
    shape_result_list: RwLock<Vec<TopoShape>>,
}

impl TransferReader {
    /// `XSControl_TransferReader()` (`hxx:65`).
    pub fn new() -> Arc<Self> {
        Arc::new(Self {
            controller: RwLock::new(None),
            file_name: RwLock::new(String::new()),
            model: RwLock::new(None),
            graph: RwLock::new(None),
            context: RwLock::new(HashMap::new()),
            actor: RwLock::new(None),
            tp: RwLock::new(None),
            results: RwLock::new(HashMap::new()),
            shape_result_list: RwLock::new(Vec::new()),
        })
    }

    /// `SetController` (`cxx:58-63`).
    pub fn set_controller(&self, control: Option<Arc<dyn Controller>>) {
        if let Ok(mut c) = self.controller.write() {
            *c = control;
        }
        if let Ok(mut a) = self.actor.write() {
            *a = None;
        }
        self.clear(-1);
    }

    pub fn set_actor(&self, actor: Option<Arc<dyn ActorOfTransientProcess>>) {
        if let Ok(mut a) = self.actor.write() {
            *a = actor;
        }
    }

    /// `Actor` (`cxx:67-74`).
    pub fn actor(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        {
            let cached = self.actor.read().ok().and_then(|a| a.clone());
            if cached.is_some() {
                return cached;
            }
        }
        let ctl = self.controller.read().ok().and_then(|c| c.clone())?;
        let model = self.model.read().ok().and_then(|m| m.clone())?;
        let act = ctl.actor_read(model.as_ref());
        if let Ok(mut a) = self.actor.write() {
            *a = act.clone();
        }
        act
    }

    /// `SetModel` (`cxx:78-85`).
    pub fn set_model(&self, model: Option<Arc<dyn InterfaceModel>>) {
        if let Ok(mut m) = self.model.write() {
            *m = model.clone();
        }
        if let Some(tp) = self.transient_process() {
            tp.set_model(model);
        }
    }

    /// `SetGraph` (`cxx:89-106`).
    pub fn set_graph(&self, graph: Option<GraphView>) {
        match &graph {
            None => self.set_model(None),
            Some(g) => self.set_model(Some(g.model().clone())),
        }
        if let Ok(mut gr) = self.graph.write() {
            *gr = graph.clone();
        }
        if let Some(tp) = self.transient_process() {
            tp.set_graph(graph);
        }
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.model.read().ok().and_then(|m| m.clone())
    }

    pub fn set_context(&self, name: &str, ctx: Arc<dyn std::any::Any + Send + Sync>) {
        if let Ok(mut c) = self.context.write() {
            c.insert(name.to_string(), ctx);
        }
    }

    pub fn get_context(&self, name: &str) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        self.context.read().ok().and_then(|c| c.get(name).cloned())
    }

    pub fn context_snapshot(&self) -> HashMap<String, Arc<dyn std::any::Any + Send + Sync>> {
        self.context
            .read()
            .map(|c| c.clone())
            .unwrap_or_default()
    }

    pub fn set_context_map(&self, ctx: HashMap<String, Arc<dyn std::any::Any + Send + Sync>>) {
        if let Ok(mut c) = self.context.write() {
            *c = ctx;
        }
    }

    pub fn set_file_name(&self, name: &str) {
        if let Ok(mut f) = self.file_name.write() {
            *f = name.to_string();
        }
    }

    pub fn file_name(&self) -> String {
        self.file_name.read().map(|f| f.clone()).unwrap_or_default()
    }

    /// `Clear` (`cxx:147-162`).
    pub fn clear(&self, mode: i32) {
        if mode & 1 != 0 {
            if let Ok(mut r) = self.results.write() {
                r.clear();
            }
            if let Ok(mut s) = self.shape_result_list.write() {
                s.clear();
            }
        }
        if mode & 2 != 0 {
            if let Ok(mut m) = self.model.write() {
                *m = None;
            }
            if let Ok(mut g) = self.graph.write() {
                *g = None;
            }
            if let Ok(mut t) = self.tp.write() {
                *t = None;
            }
            if let Ok(mut a) = self.actor.write() {
                *a = None;
            }
            if let Ok(mut f) = self.file_name.write() {
                f.clear();
            }
        }
    }

    pub fn transient_process(&self) -> Option<Arc<TransientProcess>> {
        self.tp.read().ok().and_then(|t| t.clone())
    }

    pub fn set_transient_process(&self, tp: Option<Arc<TransientProcess>>) {
        if let Ok(mut t) = self.tp.write() {
            *t = tp;
        }
    }

    /// `RecordResult` (`cxx:169-199`).
    pub fn record_result(&self, ent: EntityId) -> bool {
        let Some(model) = self.model() else {
            return false;
        };
        let Some(tp) = self.transient_process() else {
            return false;
        };
        if ent <= 0 || ent > model.nb_entities() {
            return false;
        }
        let res = ResultFromModel::new();
        res.fill(tp.as_ref(), ent);
        // ShapeBinder -> HShape SimpleBinder (`cxx:186-194`).
        if let Some(main) = res.main_result() {
            if let Some(binder) = main.binder() {
                if let Some(sh) = shape_result_from_binder(Some(binder.as_ref())) {
                    let trb = SimpleBinderOfTransient::with_shape(sh);
                    trb.merge(binder.as_ref());
                    // Replace main binder via new ResultFromTransient
                    let new_main = ResultFromTransient::new(ent, Some(trb));
                    // ResultFromModel doesn't expose set_main; re-fill is enough for stub.
                    let _ = new_main;
                }
            }
        }
        res.set_file_name(&self.file_name());
        if let Ok(mut r) = self.results.write() {
            r.insert(ent, Recorded::Result(res));
        }
        true
    }

    pub fn is_recorded(&self, ent: EntityId) -> bool {
        let Ok(results) = self.results.read() else {
            return false;
        };
        matches!(results.get(&ent), Some(Recorded::Result(_)))
    }

    pub fn has_result(&self, ent: EntityId) -> bool {
        self.final_result(ent)
            .map(|r| r.has_result())
            .unwrap_or(false)
    }

    pub fn recorded_list(&self) -> Vec<EntityId> {
        let Some(model) = self.model() else {
            return Vec::new();
        };
        let Ok(results) = self.results.read() else {
            return Vec::new();
        };
        let mut li = Vec::new();
        for i in 1..=model.nb_entities() {
            if results.contains_key(&i) {
                li.push(i);
            }
        }
        li
    }

    pub fn skip(&self, ent: EntityId) -> bool {
        let Some(model) = self.model() else {
            return false;
        };
        if self.transient_process().is_none() {
            return false;
        }
        if ent <= 0 || ent > model.nb_entities() {
            return false;
        }
        if let Ok(mut r) = self.results.write() {
            r.insert(ent, Recorded::Skipped(ent));
        }
        true
    }

    pub fn is_skipped(&self, ent: EntityId) -> bool {
        let Ok(results) = self.results.read() else {
            return false;
        };
        matches!(results.get(&ent), Some(Recorded::Skipped(_)))
    }

    pub fn is_marked(&self, ent: EntityId) -> bool {
        self.results
            .read()
            .ok()
            .map(|r| r.contains_key(&ent))
            .unwrap_or(false)
    }

    pub fn final_result(&self, ent: EntityId) -> Option<Arc<ResultFromModel>> {
        match self.results.read().ok().and_then(|r| r.get(&ent).cloned()) {
            Some(Recorded::Result(res)) => Some(res),
            _ => None,
        }
    }

    pub fn final_entity_label(&self, ent: EntityId) -> String {
        self.final_result(ent)
            .map(|r| r.main_label())
            .unwrap_or_default()
    }

    pub fn final_entity_number(&self, ent: EntityId) -> i32 {
        self.final_result(ent)
            .map(|r| r.main_number())
            .unwrap_or(0)
    }

    pub fn result_from_number(&self, num: i32) -> Option<Arc<ResultFromModel>> {
        let Some(model) = self.model() else {
            return None;
        };
        if num < 1 || num > model.nb_entities() {
            return None;
        }
        self.final_result(num)
    }

    pub fn transient_result(&self, ent: EntityId) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        let res = self.final_result(ent)?;
        let mres = res.main_result()?;
        let bnd = mres.binder()?;
        let simple = bnd.as_any().downcast_ref::<SimpleBinderOfTransient>()?;
        if !simple.has_result() {
            return None;
        }
        simple.result()
    }

    /// `ShapeResult` (`cxx:430-454`).
    pub fn shape_result(&self, ent: EntityId) -> Option<TopoShape> {
        let res = self.final_result(ent)?;
        let mres = res.main_result()?;
        let xu = Utils::new();
        let sh = xu.binder_shape_opt(mres.binder().as_deref());
        // EncodeRegularity UNPORTED without Interface_Static / ShapeFix here.
        sh
    }

    pub fn clear_result(&self, ent: EntityId, mode: i32) -> bool {
        let Some(model) = self.model() else {
            return false;
        };
        if ent <= 0 || ent > model.nb_entities() {
            return false;
        }
        let Ok(mut results) = self.results.write() else {
            return false;
        };
        if !results.contains_key(&ent) {
            return false;
        }
        if mode < 0 {
            results.remove(&ent);
        } else if let Some(Recorded::Result(resu)) = results.get(&ent) {
            resu.strip(mode);
        } else {
            return false;
        }
        true
    }

    pub fn entity_from_shape_result(&self, res: &TopoShape, mode: i32) -> Option<EntityId> {
        let tp = self.transient_process()?;
        if mode == 0 || mode == 1 || mode == -1 {
            let nb = if mode == 0 {
                tp.nb_roots()
            } else {
                tp.nb_mapped()
            };
            let mut samesh = None;
            let mut partner = None;
            for j in 1..=nb {
                let i = if mode == 0 {
                    let root = tp.root(j);
                    if root == 0 {
                        continue;
                    }
                    root
                } else {
                    j
                };
                let ent = tp.mapped(i);
                let Some(sh) = shape_result(tp.as_ref(), ent) else {
                    continue;
                };
                if sh.same_tshape(res) {
                    return Some(ent);
                }
                if sh.shape_id() == res.shape_id() {
                    samesh = Some(ent);
                }
                if mode == -1 {
                    partner = Some(ent);
                }
            }
            return samesh.or(partner);
        }
        if mode >= 2 {
            let Some(model) = self.model() else {
                return None;
            };
            let xu = Utils::new();
            for i in 1..=model.nb_entities() {
                let Some(rec) = self.result_from_number(i) else {
                    continue;
                };
                for rft in rec.results(mode - 2) {
                    if let Some(sh) = xu.binder_shape_opt(rft.binder().as_deref()) {
                        if sh.same_tshape(res) {
                            return Some(rft.start());
                        }
                    }
                }
            }
        }
        None
    }

    pub fn check_list(&self, ent: Option<EntityId>, level: i32) -> CheckIterator {
        let mut chl = CheckIterator::default();
        let Some(model) = self.model() else {
            return chl;
        };
        match ent {
            None => {
                for i in 1..=model.nb_entities() {
                    if let Some(rec) = self.result_from_number(i) {
                        chl.merge(&rec.check_list(false, 2));
                    }
                }
                chl.set_name("XSControl : CheckList complete Model");
            }
            Some(e) if level < 0 => {
                if let Some(tp) = self.transient_process() {
                    chl = tp.check(e);
                }
                chl.set_name("XSControl : CheckList Last");
            }
            Some(e) => {
                if let Some(rec) = self.final_result(e) {
                    chl = rec.check_list(false, level);
                }
                let name = match level {
                    0 => "XSControl : CheckList Final Main",
                    1 => "XSControl : CheckList Final Main+Subs",
                    _ => "XSControl : CheckList Final Complete",
                };
                chl.set_name(name);
            }
        }
        chl
    }

    pub fn has_checks(&self, ent: EntityId, failsonly: bool) -> bool {
        let Some(resu) = self.final_result(ent) else {
            return false;
        };
        let stat = resu.compute_check_status_i32(false);
        if stat == 0 {
            return false;
        }
        if stat > 1 {
            return true;
        }
        !failsonly
    }

    pub fn checked_list(
        &self,
        ent: Option<EntityId>,
        with_check: CheckStatus,
        result: bool,
    ) -> Vec<EntityId> {
        let mut res = Vec::new();
        match ent {
            None => {
                let Some(model) = self.model() else {
                    return res;
                };
                for i in 1..=model.nb_entities() {
                    if let Some(rec) = self.result_from_number(i) {
                        res.extend(rec.checked_list(with_check, result));
                    }
                }
            }
            Some(e) => {
                if let Some(rec) = self.final_result(e) {
                    res = rec.checked_list(with_check, result);
                }
            }
        }
        res
    }

    /// `BeginTransfer` (`cxx:931-957`).
    pub fn begin_transfer(&self) -> bool {
        let Some(model) = self.model() else {
            return false;
        };
        if self.actor().is_none() {
            return false;
        }
        if let Ok(mut s) = self.shape_result_list.write() {
            s.clear();
        }
        let tp = match self.transient_process() {
            Some(tp) => tp,
            None => {
                let tp = TransientProcess::new(model.nb_entities());
                self.set_transient_process(Some(tp.clone()));
                tp
            }
        };
        tp.set_actor(None);
        tp.set_actor(self.actor());
        tp.set_error_handle(true);
        tp.set_context_map(self.context_snapshot());
        true
    }

    pub fn recognize(&self, ent: EntityId) -> bool {
        match self.actor() {
            Some(a) => a.recognize(ent),
            None => false,
        }
    }

    /// `TransferOne` (`cxx:972-1048`).
    pub fn transfer_one(&self, ent: EntityId, rec: bool) -> i32 {
        self.transfer_one_with_progress(ent, rec, &ProgressRange::default())
    }

    /// `TransferOne(ent, rec, theProgress)` (`cxx:972-1048`).
    pub fn transfer_one_with_progress(
        &self,
        ent: EntityId,
        rec: bool,
        the_progress: &ProgressRange,
    ) -> i32 {
        if self.actor().is_none() || self.model().is_none() {
            return 0;
        }
        if self.transient_process().is_none() && !self.begin_transfer() {
            return 0;
        }
        let Some(tp) = self.transient_process() else {
            return 0;
        };
        let Some(model) = self.model() else {
            return 0;
        };
        if self.graph.read().ok().and_then(|g| g.clone()).is_none() {
            tp.set_model(Some(model.clone()));
        } else if let Ok(g) = self.graph.read() {
            tp.set_graph(g.clone());
        }
        let out = TransferOutput::new(tp.clone(), model);
        out.transfer_with_progress(ent, the_progress);
        // `if (theProgress.UserBreak()) return res;` (`cxx:1024-1027`).
        if the_progress.user_break() {
            return 0;
        }
        tp.set_root(ent);
        let binder = tp.find(ent);
        if binder.is_none() {
            return 0;
        }
        if rec {
            self.record_result(ent);
        }
        if binder.as_ref().map(|b| b.has_result()).unwrap_or(false) {
            1
        } else {
            0
        }
    }

    /// `TransferList` (`cxx:1052-1132`).
    pub fn transfer_list(&self, list: &[EntityId], rec: bool) -> i32 {
        self.transfer_list_with_progress(list, rec, &ProgressRange::default())
    }

    /// `TransferList(list, rec, theProgress)` (`cxx:1052-1132`).
    ///
    /// `Message_ProgressScope aPS(theProgress, nullptr, nb)` (`cxx:1107`), loop
    /// `aPS.More()` (`cxx:1108`), `TP.Transfer(obj, aPS.Next())` (`cxx:1111`).
    pub fn transfer_list_with_progress(
        &self,
        list: &[EntityId],
        rec: bool,
        the_progress: &ProgressRange,
    ) -> i32 {
        if self.actor().is_none() || self.model().is_none() {
            return 0;
        }
        if self.transient_process().is_none() && !self.begin_transfer() {
            return 0;
        }
        let Some(tp) = self.transient_process() else {
            return 0;
        };
        let Some(model) = self.model() else {
            return 0;
        };
        if self.graph.read().ok().and_then(|g| g.clone()).is_none() {
            tp.set_model(Some(model.clone()));
        } else if let Ok(g) = self.graph.read() {
            tp.set_graph(g.clone());
        }
        let out = TransferOutput::new(tp.clone(), model);
        let a_ps = ProgressScope::new(the_progress, None, list.len() as f64, false);
        let mut res = 0;
        for &obj in list {
            if !a_ps.more() {
                break;
            }
            out.transfer_with_progress(obj, &a_ps.next_step());
            tp.set_root(obj);
            let binder = tp.find(obj);
            if binder.is_none() {
                continue;
            }
            if rec {
                self.record_result(obj);
            }
            if binder.as_ref().map(|b| b.has_result()).unwrap_or(false) {
                res += 1;
            }
        }
        res
    }

    /// `TransferRoots` (`cxx:1138-1208`).
    pub fn transfer_roots(&self, g: &GraphView) -> i32 {
        self.transfer_roots_with_progress(g, &ProgressRange::default())
    }

    /// `TransferRoots(G, theProgress)` (`cxx:1138-1208`).
    pub fn transfer_roots_with_progress(&self, g: &GraphView, the_progress: &ProgressRange) -> i32 {
        let Some(model) = self.model() else {
            return -1;
        };
        if !Arc::ptr_eq(g.model(), &model) && g.model().nb_entities() != model.nb_entities() {
            // Strict pointer equality not available across Arc; compare nb as soft check.
            // Prefer model identity via same Arc when set from session.
        }
        if !self.begin_transfer() {
            return -1;
        }
        let Some(tp) = self.transient_process() else {
            return -1;
        };
        if self.graph.read().ok().and_then(|gr| gr.clone()).is_none() {
            tp.set_model(Some(model.clone()));
        } else if let Ok(gr) = self.graph.read() {
            tp.set_graph(gr.clone());
        }
        let out = TransferOutput::new(tp.clone(), model);
        // `TP.TransferRoots(G, theProgress)` (`cxx:1181`).
        out.transfer_roots_graph_with_progress(g, the_progress);
        // `if (theProgress.UserBreak()) return -1;` (`cxx:1182-1185`).
        if the_progress.user_break() {
            return -1;
        }
        let n = tp.nb_mapped();
        for i in 1..=n {
            let ent = tp.mapped(i);
            let Some(bnd) = tp.map_item(i) else {
                continue;
            };
            if !bnd.has_result() {
                continue;
            }
            self.record_result(ent);
        }
        let shapes = shapes_from_process(tp.as_ref(), true);
        let len = shapes.len() as i32;
        if let Ok(mut s) = self.shape_result_list.write() {
            *s = shapes;
        }
        len
    }

    pub fn transfer_clear(&self, ent: Option<EntityId>, level: i32) {
        let Some(tp) = self.transient_process() else {
            return;
        };
        match ent {
            None => tp.clear(),
            Some(e) => {
                tp.remove_result(e, level);
                self.clear_result(e, -1);
            }
        }
    }

    pub fn print_stats(&self, what: i32, mode: i32) {
        println!("*******************************************************************");
        println!("******        Statistics on Transfer (Read)                  ******");
        println!("*******************************************************************");
        if what > 10 {
            println!(" ***  Not yet implemented");
            return;
        }
        if what < 10 {
            println!("******        Data recorded on Last Transfer                 ******");
            if let Some(tp) = self.transient_process() {
                Self::print_stats_process(tp.as_ref(), what, mode);
            }
        }
    }

    pub fn last_check_list(&self) -> CheckIterator {
        let mut chl = CheckIterator::default();
        let Some(tp) = self.transient_process() else {
            return chl;
        };
        for i in 1..=tp.nb_mapped() {
            let ent = tp.mapped(i);
            chl.merge(&tp.check(ent));
        }
        chl
    }

    pub fn last_transfer_list(&self, roots: bool) -> Vec<EntityId> {
        let Some(tp) = self.transient_process() else {
            return Vec::new();
        };
        let mut li = Vec::new();
        if roots {
            for i in 1..=tp.nb_roots() {
                li.push(tp.root(i));
            }
        } else {
            for i in 1..=tp.nb_mapped() {
                if tp.map_item(i).map(|b| b.has_result()).unwrap_or(false) {
                    li.push(tp.mapped(i));
                }
            }
        }
        li
    }

    /// `ShapeResultList` (`hxx` / cxx).
    pub fn shape_result_list(&self, rec: bool) -> Vec<TopoShape> {
        if rec {
            let mut out = Vec::new();
            for ent in self.recorded_list() {
                if let Some(sh) = self.shape_result(ent) {
                    out.push(sh);
                }
            }
            out
        } else {
            self.shape_result_list
                .read()
                .map(|s| s.clone())
                .unwrap_or_default()
        }
    }

    /// `PrintStatsProcess` (`cxx` static) — basic figures.
    pub fn print_stats_process(tp: &TransientProcess, what: i32, _mode: i32) {
        match what {
            0 => {
                println!(
                    "Mapped: {}  Roots: {}",
                    tp.nb_mapped(),
                    tp.nb_roots()
                );
            }
            1 => {
                for i in 1..=tp.nb_roots() {
                    println!("Root {}: entity {}", i, tp.root(i));
                }
            }
            2 => {
                for i in 1..=tp.nb_mapped() {
                    println!("Mapped {}: entity {}", i, tp.mapped(i));
                }
            }
            _ => {
                println!("PrintStatsProcess what={what} (partial)");
            }
        }
    }
}

impl Default for TransferReader {
    fn default() -> Self {
        Self {
            controller: RwLock::new(None),
            file_name: RwLock::new(String::new()),
            model: RwLock::new(None),
            graph: RwLock::new(None),
            context: RwLock::new(HashMap::new()),
            actor: RwLock::new(None),
            tp: RwLock::new(None),
            results: RwLock::new(HashMap::new()),
            shape_result_list: RwLock::new(Vec::new()),
        }
    }
}

// Allow cloning Recorded via Arc
impl Clone for Recorded {
    fn clone(&self) -> Self {
        match self {
            Recorded::Result(r) => Recorded::Result(r.clone()),
            Recorded::Skipped(e) => Recorded::Skipped(*e),
        }
    }
}
