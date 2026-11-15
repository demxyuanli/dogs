//! `Transfer_TransferDispatch` / `Transfer_DispatchControl`.

use std::sync::Arc;

use crate::if_select::graph::EntityId;
use crate::if_select::io::CopyTool;
use crate::if_select::model::InterfaceModel;

use super::binder::SimpleBinderOfTransient;
use super::process::TransientProcess;

/// `Transfer_DispatchControl` — CopyControl backed by TransientProcess.
pub struct DispatchControl {
    tp: Arc<TransientProcess>,
    model: Arc<dyn InterfaceModel>,
}

impl DispatchControl {
    pub fn new(model: Arc<dyn InterfaceModel>, tp: Arc<TransientProcess>) -> Self {
        Self { tp, model }
    }

    pub fn transient_process(&self) -> Arc<TransientProcess> {
        self.tp.clone()
    }

    pub fn starting_model(&self) -> Arc<dyn InterfaceModel> {
        self.model.clone()
    }

    pub fn clear(&self) {
        self.tp.clear();
    }

    pub fn bind(&self, ent: EntityId, res: EntityId) {
        let b = SimpleBinderOfTransient::new();
        b.set_result(Arc::new(res));
        self.tp.bind(ent, b);
    }

    pub fn search(&self, ent: EntityId) -> Option<EntityId> {
        let binder = self.tp.find(ent)?;
        let simple = binder
            .as_any()
            .downcast_ref::<SimpleBinderOfTransient>()?;
        simple
            .result()
            .and_then(|r| r.downcast_ref::<EntityId>().copied())
    }
}

/// `Transfer_TransferDispatch` — CopyTool with TransientProcess control.
pub struct TransferDispatch {
    model: Arc<dyn InterfaceModel>,
    copy: CopyTool,
    control: Option<DispatchControl>,
}

impl TransferDispatch {
    pub fn new(model: Arc<dyn InterfaceModel>) -> Self {
        let tp = TransientProcess::new(model.nb_entities().max(100));
        tp.set_model(Some(model.clone()));
        let control = DispatchControl::new(model.clone(), tp);
        Self {
            model,
            copy: CopyTool::new(),
            control: Some(control),
        }
    }

    pub fn with_process(model: Arc<dyn InterfaceModel>, tp: Arc<TransientProcess>) -> Self {
        Self {
            model: model.clone(),
            copy: CopyTool::new(),
            control: Some(DispatchControl::new(model, tp)),
        }
    }

    pub fn transient_process(&self) -> Option<Arc<TransientProcess>> {
        self.control.as_ref().map(|c| c.transient_process())
    }

    /// `Copy` (`Transfer_TransferDispatch.cxx`) — try Transferring, else identity.
    pub fn copy_entity(&mut self, ent_from: EntityId) -> Option<EntityId> {
        if let Some(ref control) = self.control {
            if let Some(tp) = Some(control.transient_process()) {
                if let Some(found) = control.search(ent_from) {
                    return Some(found);
                }
                // Attempt actor transfer.
                if let Some(binder) = tp.transfer(ent_from) {
                    if let Some(simple) =
                        binder.as_any().downcast_ref::<SimpleBinderOfTransient>()
                    {
                        if let Some(r) = simple.result() {
                            if let Some(&to) = r.downcast_ref::<EntityId>() {
                                self.copy.bind(ent_from, to);
                                return Some(to);
                            }
                        }
                    }
                }
            }
        }
        // Fallback: identity bind (`Interface_CopyTool` path).
        self.copy.bind(ent_from, ent_from);
        Some(ent_from)
    }

    pub fn model(&self) -> Arc<dyn InterfaceModel> {
        self.model.clone()
    }

    pub fn copy_tool(&mut self) -> &mut CopyTool {
        &mut self.copy
    }
}
