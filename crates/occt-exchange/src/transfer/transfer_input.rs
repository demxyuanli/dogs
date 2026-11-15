//! `Transfer_TransferInput` (`Transfer_TransferInput.hxx` / `.cxx`).

use std::sync::Arc;

use crate::if_select::graph::EntityId;
use crate::if_select::model::{InterfaceModel, Protocol};

use super::binder::SimpleBinderOfTransient;
use super::process::{FinderProcess, TransferIterator, TransientProcess};

/// `Transfer_TransferInput`.
#[derive(Debug, Default, Clone)]
pub struct TransferInput;

impl TransferInput {
    pub fn new() -> Self {
        Self
    }

    /// `Entities` — collect transient EntityId results from iterator.
    pub fn entities(&self, list: &mut TransferIterator) -> Vec<EntityId> {
        let mut out = Vec::new();
        list.start();
        while list.more() {
            if let Some(b) = list.value() {
                if let Some(simple) = b.as_any().downcast_ref::<SimpleBinderOfTransient>() {
                    if let Some(r) = simple.result() {
                        if let Some(&id) = r.downcast_ref::<EntityId>() {
                            out.push(id);
                        }
                    }
                }
            }
            list.next();
        }
        out
    }

    /// `FillModel` complete result from TransientProcess.
    pub fn fill_model_complete(
        &self,
        proc: &TransientProcess,
        _amodel: &dyn InterfaceModel,
    ) -> Vec<EntityId> {
        let mut ids = Vec::new();
        for i in 1..=proc.nb_mapped() {
            if let Some(b) = proc.map_item(i) {
                if let Some(simple) = b.as_any().downcast_ref::<SimpleBinderOfTransient>() {
                    if let Some(r) = simple.result() {
                        if let Some(&id) = r.downcast_ref::<EntityId>() {
                            ids.push(id);
                        }
                    }
                }
            }
        }
        ids
    }

    /// `FillModel` roots or complete with protocol (AddWithRefs UNPORTED).
    pub fn fill_model(
        &self,
        proc: &TransientProcess,
        amodel: &dyn InterfaceModel,
        _proto: Option<&dyn Protocol>,
        roots: bool,
    ) -> Vec<EntityId> {
        if roots {
            let mut ids = Vec::new();
            for i in 1..=proc.nb_roots() {
                let ent = proc.root(i);
                if let Some(b) = proc.find(ent) {
                    if let Some(simple) = b.as_any().downcast_ref::<SimpleBinderOfTransient>() {
                        if let Some(r) = simple.result() {
                            if let Some(&id) = r.downcast_ref::<EntityId>() {
                                ids.push(id);
                            }
                        }
                    }
                }
            }
            let _ = amodel;
            ids
        } else {
            self.fill_model_complete(proc, amodel)
        }
    }

    pub fn fill_model_finder(
        &self,
        proc: &FinderProcess,
        _amodel: &dyn InterfaceModel,
        roots: bool,
    ) -> Vec<EntityId> {
        let mut ids = Vec::new();
        let n = if roots {
            proc.nb_roots()
        } else {
            proc.nb_mapped()
        };
        for i in 1..=n {
            let binder = if roots {
                proc.root(i).and_then(|f| proc.find(f.as_ref()))
            } else {
                proc.map_item(i)
            };
            if let Some(b) = binder {
                if let Some(simple) = b.as_any().downcast_ref::<SimpleBinderOfTransient>() {
                    if let Some(r) = simple.result() {
                        if let Some(&id) = r.downcast_ref::<EntityId>() {
                            ids.push(id);
                        }
                    }
                }
            }
        }
        ids
    }
}
