//! Transfer actors (`Transfer_ActorOfProcessFor*` / Transient / Finder / Dispatch).

use std::collections::HashMap;
use std::sync::{Arc, RwLock};

use occt_core::message::ProgressRange;

use crate::if_select::graph::EntityId;
use crate::if_select::model::{InterfaceModel, Protocol};

use super::binder::{BinderHandle, SimpleBinderOfTransient};
use super::finder::FinderHandle;
use super::process::{FinderProcess, TransientProcess};
use super::transfer_dispatch::TransferDispatch;

/// `Transfer_ActorOfProcessForTransient` / `ActorOfTransientProcess`.
pub trait ActorOfTransientProcess: Send + Sync {
    fn recognize(&self, ent: EntityId) -> bool {
        let _ = ent;
        true
    }

    /// `Transfer_ActorOfProcessForTransient::Transferring(start, TP, theProgress)`
    /// (`Transfer_ActorOfProcessForTransient.cxx`). The range is threaded because
    /// `Transfer_ProcessForTransient::TransferProduct` hands each actor
    /// `aScope.Next()` (`Transfer_ProcessForTransient_0.cxx:984-989`).
    fn transfer(
        &self,
        ent: EntityId,
        tp: &TransientProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle>;

    fn transfer_transient(
        &self,
        ent: EntityId,
        tp: &TransientProcess,
    ) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        let _ = (ent, tp);
        None
    }

    fn mode_trans(&self) -> i32 {
        0
    }
    fn set_mode_trans(&self, _mode: i32) {}

    fn is_last(&self) -> bool {
        false
    }
    fn set_last(&self, _mode: bool) {}

    fn next(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        None
    }
    fn set_next(&self, _next: Option<Arc<dyn ActorOfTransientProcess>>) {}

    fn transient_result(
        &self,
        res: Option<Arc<dyn std::any::Any + Send + Sync>>,
    ) -> Option<Arc<SimpleBinderOfTransient>> {
        let res = res?;
        let b = SimpleBinderOfTransient::new();
        b.set_result(res);
        Some(b)
    }

    fn null_result(&self) -> Option<BinderHandle> {
        None
    }

    /// `GetShapeFixParameters` (`Transfer_ActorOfTransientProcess`).
    fn shape_fix_parameters(&self) -> HashMap<String, String> {
        HashMap::new()
    }

    /// `SetShapeFixParameters(ParameterMap)`.
    fn set_shape_fix_parameters(&self, _params: HashMap<String, String>) {}

    /// `SetShapeFixParameters(DE, additional)` via
    /// `XSAlgo_ShapeProcessor::SetShapeFixParameters`.
    fn set_shape_fix_parameters_de(
        &self,
        parameters: &crate::shape_fix_parameters::ShapeFixParameters,
        additional: &HashMap<String, String>,
    ) {
        let mut map = self.shape_fix_parameters();
        crate::xs_algo::ShapeProcessor::set_shape_fix_parameters(parameters, additional, &mut map);
        self.set_shape_fix_parameters(map);
    }
}

/// `Transfer_ActorOfProcessForFinder` / `ActorOfFinderProcess`.
pub trait ActorOfFinderProcess: Send + Sync {
    fn recognize(&self, finder: &dyn super::finder::Finder) -> bool {
        let _ = finder;
        true
    }

    /// `Transfer_ActorOfProcessForFinder::Transferring(start, FP, theProgress)`.
    fn transfer(
        &self,
        finder: FinderHandle,
        fp: &FinderProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle>;

    fn transfer_transient(
        &self,
        _start: Arc<dyn std::any::Any + Send + Sync>,
        _fp: &FinderProcess,
    ) -> Option<Arc<dyn std::any::Any + Send + Sync>> {
        None
    }

    fn mode_trans(&self) -> i32 {
        0
    }
    fn set_mode_trans(&self, _mode: i32) {}

    fn is_last(&self) -> bool {
        false
    }
    fn set_last(&self, _mode: bool) {}

    fn next(&self) -> Option<Arc<dyn ActorOfFinderProcess>> {
        None
    }
    fn set_next(&self, _next: Option<Arc<dyn ActorOfFinderProcess>>) {}

    /// `STEPControl_ActorWrite::SetGroupMode` — STEP-specific grouping hook
    /// called by `STEPControl_Controller::TransferWriteShape`
    /// (`STEPControl_Controller.cxx:466-470`). No-op for actors without an
    /// assembly group mode.
    fn set_group_mode(&self, _mode: i32) {}

    /// `GetShapeFixParameters`.
    fn shape_fix_parameters(&self) -> HashMap<String, String> {
        HashMap::new()
    }

    /// `SetShapeFixParameters(ParameterMap)`.
    fn set_shape_fix_parameters(&self, _params: HashMap<String, String>) {}

    /// `SetShapeFixParameters(DE, additional)`.
    fn set_shape_fix_parameters_de(
        &self,
        parameters: &crate::shape_fix_parameters::ShapeFixParameters,
        additional: &HashMap<String, String>,
    ) {
        let mut map = self.shape_fix_parameters();
        crate::xs_algo::ShapeProcessor::set_shape_fix_parameters(parameters, additional, &mut map);
        self.set_shape_fix_parameters(map);
    }
}

/// Null actor — recognizes nothing.
#[derive(Debug, Default, Clone)]
pub struct NullActorOfTransientProcess;

impl ActorOfTransientProcess for NullActorOfTransientProcess {
    fn recognize(&self, _ent: EntityId) -> bool {
        false
    }
    fn transfer(
        &self,
        _ent: EntityId,
        _tp: &TransientProcess,
        _the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        None
    }
}

#[derive(Debug, Default, Clone)]
pub struct NullActorOfFinderProcess;

impl ActorOfFinderProcess for NullActorOfFinderProcess {
    fn recognize(&self, _finder: &dyn super::finder::Finder) -> bool {
        false
    }
    fn transfer(
        &self,
        _finder: FinderHandle,
        _fp: &FinderProcess,
        _the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        None
    }
}

/// Default chainable actor state.
#[derive(Default)]
pub struct ActorChainState {
    pub next: RwLock<Option<Arc<dyn ActorOfTransientProcess>>>,
    pub last: RwLock<bool>,
    pub mode_trans: RwLock<i32>,
    pub shape_params: RwLock<HashMap<String, String>>,
}

impl ActorChainState {
    pub fn set_next(&self, next: Option<Arc<dyn ActorOfTransientProcess>>) {
        if let Ok(mut n) = self.next.write() {
            match (&*n, next) {
                (None, Some(new_n)) => *n = Some(new_n),
                (Some(cur), Some(new_n)) if cur.is_last() => {
                    new_n.set_next(Some(cur.clone()));
                    *n = Some(new_n);
                }
                (Some(cur), Some(new_n)) => {
                    cur.set_next(Some(new_n));
                }
                (_, None) => *n = None,
            }
        }
    }

    pub fn next(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        self.next.read().ok().and_then(|n| n.clone())
    }

    pub fn set_last(&self, mode: bool) {
        if let Ok(mut l) = self.last.write() {
            *l = mode;
        }
    }

    pub fn is_last(&self) -> bool {
        *self.last.read().unwrap_or_else(|e| e.into_inner())
    }
}

/// `Transfer_ActorDispatch` — CopyTool-backed default actor.
pub struct ActorDispatch {
    tool: RwLock<TransferDispatch>,
    chain: ActorChainState,
}

impl ActorDispatch {
    pub fn new(model: Arc<dyn InterfaceModel>, _protocol: Option<Arc<dyn Protocol>>) -> Arc<Self> {
        Arc::new(Self {
            tool: RwLock::new(TransferDispatch::new(model)),
            chain: ActorChainState::default(),
        })
    }

    pub fn add_actor(&self, actor: Arc<dyn ActorOfTransientProcess>) {
        // Routed through TransientProcess when wired; store as next.
        self.chain.set_next(Some(actor));
    }

    pub fn transfer_dispatch(&self) -> std::sync::RwLockWriteGuard<'_, TransferDispatch> {
        self.tool.write().unwrap_or_else(|e| e.into_inner())
    }
}

impl ActorOfTransientProcess for ActorDispatch {
    fn transfer(
        &self,
        ent: EntityId,
        tp: &TransientProcess,
        _the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        let mut tool = self.tool.write().unwrap_or_else(|e| e.into_inner());
        let copied = tool.copy_entity(ent);
        if let Some(to) = copied {
            let b = SimpleBinderOfTransient::new();
            b.set_result(Arc::new(to));
            tp.bind(ent, b.clone());
            Some(b)
        } else {
            None
        }
    }

    fn next(&self) -> Option<Arc<dyn ActorOfTransientProcess>> {
        self.chain.next()
    }

    fn set_next(&self, next: Option<Arc<dyn ActorOfTransientProcess>>) {
        self.chain.set_next(next);
    }

    fn is_last(&self) -> bool {
        self.chain.is_last()
    }

    fn set_last(&self, mode: bool) {
        self.chain.set_last(mode);
    }
}

pub type ActorReadHandle = Arc<dyn ActorOfTransientProcess>;
pub type ActorWriteHandle = Arc<dyn ActorOfFinderProcess>;
