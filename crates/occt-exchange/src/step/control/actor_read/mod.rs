//! `STEPControl_ActorRead` (`STEPControl_ActorRead.cxx` / `.hxx`).
//!
//! TransientProcess actor: Recognize / Transfer / TransferShape dispatch onto
//! ProductDefinition / NAUO / ShapeRepresentation / CDSR / SRR / geometric
//! items. Geometry translation reuses `step/read_*` where a Resolver+Records
//! path is available; remaining entity-graph TransferEntity arms follow cxx
//! control flow with graph.sharings and ShapeBinder results.

mod ideas_close;
mod nm_tool;
mod recognize;
mod transfer;
mod transfer_shape;
mod transform;
mod units;

pub use nm_tool::NmTool;

use std::sync::{Arc, Mutex, RwLock};

use crate::if_select::graph::EntityId;
use crate::if_select::model::InterfaceModel;
use crate::transfer::actor::{ActorChainState, ActorOfTransientProcess};
use crate::transfer::binder::BinderHandle;
use crate::transfer::process::TransientProcess;

use occt_core::message::ProgressRange;

use super::write_params::{StepDataFactors, StepWriteParams};

/// `STEPControl_ActorRead`.
pub struct ActorRead {
    precision: Mutex<f64>,
    max_tol: Mutex<f64>,
    model: RwLock<Option<Arc<dyn InterfaceModel>>>,
    nm_tool: RwLock<NmTool>,
    /// Representation context used by PrepareUnits / ComputeTransformation.
    sr_context: RwLock<Option<EntityId>>,
    read_params: RwLock<StepWriteParams>,
    chain: ActorChainState,
}

impl Default for ActorRead {
    fn default() -> Self {
        Self::new(None)
    }
}

impl ActorRead {
    /// `STEPControl_ActorRead(theModel)` (`cxx:216-221`).
    pub fn new(model: Option<Arc<dyn InterfaceModel>>) -> Self {
        Self {
            precision: Mutex::new(0.0),
            max_tol: Mutex::new(0.0),
            model: RwLock::new(model),
            nm_tool: RwLock::new(NmTool::default()),
            sr_context: RwLock::new(None),
            read_params: RwLock::new(StepWriteParams::from_statics()),
            chain: ActorChainState::default(),
        }
    }

    pub fn as_arc(self) -> Arc<dyn ActorOfTransientProcess> {
        Arc::new(self)
    }

    /// `SetModel` (`cxx:2670`).
    pub fn set_model(&self, model: Option<Arc<dyn InterfaceModel>>) {
        if let Ok(mut m) = self.model.write() {
            *m = model;
        }
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.model.read().ok().and_then(|m| m.clone())
    }

    pub fn precision(&self) -> f64 {
        *self.precision.lock().unwrap()
    }

    pub fn max_tol(&self) -> f64 {
        *self.max_tol.lock().unwrap()
    }

    pub(crate) fn set_precision(&self, p: f64) {
        *self.precision.lock().unwrap() = p;
    }

    pub(crate) fn set_max_tol(&self, t: f64) {
        *self.max_tol.lock().unwrap() = t;
    }

    pub(crate) fn nm_tool_mut(&self) -> std::sync::RwLockWriteGuard<'_, NmTool> {
        self.nm_tool.write().unwrap()
    }

    pub(crate) fn set_sr_context(&self, ent: Option<EntityId>) {
        if let Ok(mut c) = self.sr_context.write() {
            *c = ent;
        }
    }

    pub(crate) fn sr_context(&self) -> Option<EntityId> {
        self.sr_context.read().ok().and_then(|c| *c)
    }

    pub fn read_params(&self) -> StepWriteParams {
        self.read_params.read().unwrap().clone()
    }

    pub fn type_name(&self, tp: &TransientProcess, ent: EntityId) -> String {
        tp.model()
            .or_else(|| self.model())
            .map(|m| m.type_name(ent).to_string())
            .unwrap_or_default()
    }
}

impl ActorOfTransientProcess for ActorRead {
    fn recognize(&self, ent: EntityId) -> bool {
        recognize::recognize(self, ent)
    }

    fn transfer(
        &self,
        ent: EntityId,
        tp: &TransientProcess,
        the_progress: &ProgressRange,
    ) -> Option<BinderHandle> {
        transfer::transfer(self, ent, tp, the_progress)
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

impl ActorRead {
    pub fn transfer_shape(
        &self,
        ent: EntityId,
        tp: &TransientProcess,
        factors: &StepDataFactors,
        is_manifold: bool,
        use_trsf: bool,
        the_progress: &occt_core::message::ProgressRange,
    ) -> Option<BinderHandle> {
        transfer_shape::transfer_shape(
            self,
            ent,
            tp,
            factors,
            is_manifold,
            use_trsf,
            the_progress,
        )
    }

    pub fn prepare_units(
        &self,
        rep: Option<EntityId>,
        tp: &TransientProcess,
        factors: &mut StepDataFactors,
    ) {
        units::prepare_units(self, rep, tp, factors);
    }

    pub fn reset_units(&self, factors: &mut StepDataFactors) {
        units::reset_units(self, factors);
    }

    pub fn compute_transformation(
        &self,
        origin: EntityId,
        target: EntityId,
        orig_context: EntityId,
        targ_context: EntityId,
        tp: &TransientProcess,
        factors: &StepDataFactors,
    ) -> Option<occt_core::gp::GpTrsf> {
        transform::compute_transformation(
            self,
            origin,
            target,
            orig_context,
            targ_context,
            tp,
            factors,
        )
    }

    pub fn compute_srrwt(
        &self,
        srr: EntityId,
        tp: &TransientProcess,
        factors: &StepDataFactors,
    ) -> Option<occt_core::gp::GpTrsf> {
        transform::compute_srrwt(self, srr, tp, factors)
    }
}
