//! Process core: `ProcessForTransient` / `ProcessForFinder` and concrete
//! `TransientProcess` / `FinderProcess`.

mod for_finder;
mod for_transient;
mod iterator;

pub use for_finder::ProcessForFinder;
pub use for_transient::ProcessForTransient;
pub use iterator::{
    IteratorOfProcessForFinder, IteratorOfProcessForTransient, TransferIterator,
};

use std::collections::HashMap;
use std::sync::{Arc, RwLock};

use occt_core::message::ProgressRange;

use crate::if_select::graph::{EntityId, GraphView};
use crate::if_select::model::InterfaceModel;
use crate::if_select::session::model_copier::CheckIterator;

use super::actor::{ActorOfFinderProcess, ActorOfTransientProcess};
use super::binder::BinderHandle;
use super::finder::FinderHandle;
use for_finder::ProcessForFinder as FinderCore;
use for_transient::ProcessForTransient as TransientCore;

/// Context map keyed by name (`TransientProcess::Context`).
pub type ContextMap = HashMap<String, Arc<dyn std::any::Any + Send + Sync>>;

/// `Transfer_TransientProcess` — ProcessForTransient plus model/graph/context.
pub struct TransientProcess {
    core: TransientCore,
    model: RwLock<Option<Arc<dyn InterfaceModel>>>,
    graph: RwLock<Option<GraphView>>,
    actor: RwLock<Option<Arc<dyn ActorOfTransientProcess>>>,
    context: RwLock<ContextMap>,
    transfer_roots: RwLock<Vec<EntityId>>,
}

impl TransientProcess {
    pub fn new(nb: i32) -> Arc<Self> {
        Arc::new(Self {
            core: TransientCore::new(nb),
            model: RwLock::new(None),
            graph: RwLock::new(None),
            actor: RwLock::new(None),
            context: RwLock::new(HashMap::new()),
            transfer_roots: RwLock::new(Vec::new()),
        })
    }

    pub fn set_model(&self, model: Option<Arc<dyn InterfaceModel>>) {
        if let Ok(mut m) = self.model.write() {
            *m = model;
        }
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.model.read().ok().and_then(|m| m.clone())
    }

    pub fn set_graph(&self, graph: Option<GraphView>) {
        if let Some(ref g) = graph {
            self.set_model(Some(g.model().clone()));
        } else {
            self.set_model(None);
        }
        if let Ok(mut gslot) = self.graph.write() {
            *gslot = graph;
        }
    }

    pub fn graph(&self) -> Option<GraphView> {
        self.graph.read().ok().and_then(|g| g.clone())
    }

    pub fn has_graph(&self) -> bool {
        self.graph.read().map(|g| g.is_some()).unwrap_or(false)
    }

    pub fn set_actor(&self, actor: Option<Arc<dyn ActorOfTransientProcess>>) {
        // Cumulate via core actor chain when both set.
        if let Ok(mut a) = self.actor.write() {
            *a = actor.clone();
        }
        self.core.set_actor_callback(actor);
    }

    pub fn actor(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        self.actor.read().ok().and_then(|a| a.clone())
    }

    pub fn set_error_handle(&self, v: bool) {
        self.core.set_error_handle(v);
    }

    pub fn error_handle(&self) -> bool {
        self.core.error_handle()
    }

    pub fn set_trace_level(&self, level: i32) {
        self.core.set_trace_level(level);
    }

    pub fn trace_level(&self) -> i32 {
        self.core.trace_level()
    }

    pub fn context_mut(&self) -> std::sync::RwLockWriteGuard<'_, ContextMap> {
        self.context.write().unwrap_or_else(|e| e.into_inner())
    }

    pub fn context(&self) -> std::sync::RwLockReadGuard<'_, ContextMap> {
        self.context.read().unwrap_or_else(|e| e.into_inner())
    }

    pub fn set_context(&self, name: &str, ctx: Arc<dyn std::any::Any + Send + Sync>) {
        if let Ok(mut c) = self.context.write() {
            c.insert(name.to_string(), ctx);
        }
    }

    pub fn get_context(
        &self,
        name: &str,
    ) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        self.context
            .read()
            .ok()
            .and_then(|c| c.get(name).cloned())
    }

    pub fn set_context_map(&self, ctx: ContextMap) {
        if let Ok(mut c) = self.context.write() {
            *c = ctx;
        }
    }

    pub fn clear(&self) {
        self.core.clear();
        if let Ok(mut r) = self.transfer_roots.write() {
            r.clear();
        }
    }

    pub fn nb_mapped(&self) -> i32 {
        self.core.nb_mapped()
    }

    pub fn mapped(&self, num: i32) -> EntityId {
        self.core.mapped(num)
    }

    pub fn map_item(&self, num: i32) -> Option<BinderHandle> {
        self.core.map_item(num)
    }

    pub fn map_index(&self, ent: EntityId) -> i32 {
        self.core.map_index(ent)
    }

    pub fn find(&self, ent: EntityId) -> Option<BinderHandle> {
        self.core.find(ent)
    }

    pub fn is_bound(&self, ent: EntityId) -> bool {
        self.core.is_bound(ent)
    }

    pub fn bind(&self, ent: EntityId, binder: BinderHandle) {
        self.core.bind(ent, binder);
    }

    pub fn rebind(&self, ent: EntityId, binder: BinderHandle) {
        self.core.rebind(ent, binder);
    }

    pub fn unbind(&self, ent: EntityId) -> bool {
        self.core.unbind(ent)
    }

    pub fn find_else_bind(&self, ent: EntityId) -> BinderHandle {
        self.core.find_else_bind(ent)
    }

    pub fn set_root(&self, ent: EntityId) {
        self.core.set_root(ent);
    }

    pub fn set_root_management(&self, stat: bool) {
        self.core.set_root_management(stat);
    }

    pub fn nb_roots(&self) -> i32 {
        self.core.nb_roots()
    }

    pub fn root(&self, num: i32) -> EntityId {
        self.core.root(num)
    }

    pub fn root_item(&self, num: i32) -> Option<BinderHandle> {
        self.core.root_item(num)
    }

    pub fn root_index(&self, ent: EntityId) -> i32 {
        self.core.root_index(ent)
    }

    pub fn nesting_level(&self) -> i32 {
        self.core.nesting_level()
    }

    pub fn reset_nesting_level(&self) {
        self.core.reset_nesting_level();
    }

    /// Transfer one entity via actor (`Transferring` / `Transfer`).
    pub fn transfer(&self, ent: EntityId) -> Option<BinderHandle> {
        self.core.transferring(ent, self)
    }

    /// `Transfer(start, theProgress)` (`Transfer_ProcessForTransient_0.cxx:1028-1033`).
    pub fn transfer_with_progress(
        &self,
        ent: EntityId,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        self.core.transferring_with_progress(ent, self, the_progress)
    }

    pub fn recognize(&self, ent: EntityId) -> bool {
        self.core.recognize(ent)
    }

    pub fn add_fail(&self, ent: EntityId, mess: &str) {
        self.core.add_fail(ent, mess, "");
    }

    pub fn add_warning(&self, ent: EntityId, mess: &str) {
        self.core.add_warning(ent, mess, "");
    }

    pub fn check(&self, ent: EntityId) -> CheckIterator {
        let mut ch = CheckIterator::default();
        if let Some(b) = self.find(ent) {
            for f in b.fails() {
                ch.add_fail(&f);
            }
            ch.warnings.extend(b.warnings());
        }
        ch
    }

    pub fn check_list(&self, erronly: bool) -> CheckIterator {
        self.core.check_list(erronly)
    }

    pub fn remove_result(&self, ent: EntityId, level: i32) {
        self.core.remove_result(ent, level);
    }

    pub fn start_trace(&self, binder: Option<&dyn super::binder::Binder>, ent: EntityId) {
        self.core.start_trace(binder, ent, self.core.nesting_level(), 0);
    }

    pub fn is_data_loaded(&self, ent: EntityId) -> bool {
        let Some(model) = self.model() else {
            return true;
        };
        if ent <= 0 || ent > model.nb_entities() {
            return true;
        }
        if model.is_unknown_entity(ent) {
            return false;
        }
        !model.is_redefined_content(ent)
    }

    pub fn is_data_fail(&self, ent: EntityId) -> bool {
        let Some(model) = self.model() else {
            return false;
        };
        if ent <= 0 || ent > model.nb_entities() {
            return false;
        }
        model.load_fail_count(ent) > 0 || model.data_fail_count(ent) > 0
    }

    pub fn check_num(&self, ent: EntityId) -> i32 {
        // Model Number stand-in: entity id itself when in model.
        if let Some(model) = self.model() {
            if ent > 0 && ent <= model.nb_entities() {
                return ent;
            }
        }
        0
    }

    pub fn roots_for_transfer(&self) -> Vec<EntityId> {
        self.transfer_roots
            .read()
            .map(|r| r.clone())
            .unwrap_or_default()
    }

    pub fn set_roots_for_transfer(&self, roots: Vec<EntityId>) {
        if let Ok(mut r) = self.transfer_roots.write() {
            *r = roots;
        }
    }

    pub fn bind_transient(
        &self,
        ent: EntityId,
        res: Arc<dyn std::any::Any + Send + Sync>,
    ) {
        self.core.bind_transient(ent, res);
    }

    pub fn find_transient(
        &self,
        ent: EntityId,
    ) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        self.core.find_transient(ent)
    }

    pub fn core(&self) -> &TransientCore {
        &self.core
    }
}

/// `Transfer_FinderProcess`.
pub struct FinderProcess {
    core: FinderCore,
    model: RwLock<Option<Arc<dyn InterfaceModel>>>,
    actor: RwLock<Option<Arc<dyn ActorOfFinderProcess>>>,
}

impl FinderProcess {
    pub fn new() -> Arc<Self> {
        Self::with_size(10000)
    }

    pub fn with_size(nb: i32) -> Arc<Self> {
        Arc::new(Self {
            core: FinderCore::new(nb),
            model: RwLock::new(None),
            actor: RwLock::new(None),
        })
    }

    pub fn set_model(&self, model: Option<Arc<dyn InterfaceModel>>) {
        if let Ok(mut m) = self.model.write() {
            *m = model;
        }
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.model.read().ok().and_then(|m| m.clone())
    }

    pub fn set_actor(&self, actor: Option<Arc<dyn ActorOfFinderProcess>>) {
        if let Ok(mut a) = self.actor.write() {
            *a = actor.clone();
        }
        self.core.set_actor_callback(actor);
    }

    pub fn actor(&self) -> Option<Arc<dyn ActorOfFinderProcess>> {
        self.actor.read().ok().and_then(|a| a.clone())
    }

    pub fn clear(&self) {
        self.core.clear();
    }

    pub fn nb_mapped(&self) -> i32 {
        self.core.nb_mapped()
    }

    pub fn mapped(&self, num: i32) -> Option<FinderHandle> {
        self.core.mapped(num)
    }

    pub fn map_item(&self, num: i32) -> Option<BinderHandle> {
        self.core.map_item(num)
    }

    pub fn map_index(&self, finder: &dyn super::finder::Finder) -> i32 {
        self.core.map_index(finder)
    }

    pub fn find(&self, finder: &dyn super::finder::Finder) -> Option<BinderHandle> {
        self.core.find(finder)
    }

    pub fn bind(&self, finder: FinderHandle, binder: BinderHandle) {
        self.core.bind(finder, binder);
    }

    pub fn set_root(&self, finder: &dyn super::finder::Finder) {
        self.core.set_root(finder);
    }

    pub fn nb_roots(&self) -> i32 {
        self.core.nb_roots()
    }

    pub fn root(&self, num: i32) -> Option<FinderHandle> {
        self.core.root(num)
    }

    pub fn root_index(&self, finder: &dyn super::finder::Finder) -> i32 {
        self.core.root_index(finder)
    }

    pub fn transfer(&self, finder: FinderHandle) -> Option<BinderHandle> {
        self.core.transferring(finder, self)
    }

    /// `Transfer(start, theProgress)` (`Transfer_ProcessForFinder_0.cxx:1037-1042`).
    pub fn transfer_with_progress(
        &self,
        finder: FinderHandle,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        self.core
            .transferring_with_progress(finder, self, the_progress)
    }

    pub fn find_transient(&self, finder: &dyn super::finder::Finder) -> Option<EntityId> {
        let binder = self.find(finder)?;
        let simple = binder
            .as_any()
            .downcast_ref::<super::binder::SimpleBinderOfTransient>()?;
        simple
            .result()
            .and_then(|r| r.downcast_ref::<EntityId>().copied())
    }

    pub fn next_mapped_with_attribute(&self, name: &str, num0: i32) -> i32 {
        self.core.next_mapped_with_attribute(name, num0)
    }

    pub fn transient_mapper(&self, ent: EntityId) -> FinderHandle {
        self.core.transient_mapper(ent)
    }

    pub fn start_trace(
        &self,
        binder: Option<&dyn super::binder::Binder>,
        finder: Option<&dyn super::finder::Finder>,
    ) {
        self.core.start_trace(binder, finder, 0, 0);
    }

    pub fn set_error_handle(&self, v: bool) {
        self.core.set_error_handle(v);
    }

    pub fn set_trace_level(&self, level: i32) {
        self.core.set_trace_level(level);
    }

    pub fn core(&self) -> &FinderCore {
        &self.core
    }
}

impl Default for FinderProcess {
    fn default() -> Self {
        Self {
            core: FinderCore::new(10000),
            model: RwLock::new(None),
            actor: RwLock::new(None),
        }
    }
}
