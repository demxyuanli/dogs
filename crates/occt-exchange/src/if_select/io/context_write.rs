//! `IFSelect_ContextWrite` (`IFSelect_ContextWrite.hxx`).

use std::sync::Arc;

use crate::if_select::graph::EntityId;
use crate::if_select::model::{InterfaceModel, Protocol};

use super::modifier::GeneralModifier;

/// Applied file-modifier slot (subset of `IFSelect_AppliedModifiers`).
#[derive(Clone)]
pub struct AppliedModifierSlot {
    pub modifier: Arc<dyn GeneralModifier>,
    pub entities: Vec<EntityId>,
}

/// `IFSelect_ContextWrite`.
pub struct ContextWrite {
    model: Option<Arc<dyn InterfaceModel>>,
    protocol: Option<Arc<dyn Protocol>>,
    filename: String,
    applied: Vec<AppliedModifierSlot>,
    active: Option<usize>,
    checks: Vec<String>,
}

impl ContextWrite {
    pub fn new(
        model: Arc<dyn InterfaceModel>,
        protocol: Arc<dyn Protocol>,
        filename: &str,
        applied: Vec<AppliedModifierSlot>,
    ) -> Self {
        Self {
            model: Some(model),
            protocol: Some(protocol),
            filename: filename.to_string(),
            applied,
            active: None,
            checks: Vec::new(),
        }
    }

    pub fn model(&self) -> Option<Arc<dyn InterfaceModel>> {
        self.model.clone()
    }

    pub fn protocol(&self) -> Option<Arc<dyn Protocol>> {
        self.protocol.clone()
    }

    pub fn file_name(&self) -> &str {
        &self.filename
    }

    pub fn nb_modifiers(&self) -> i32 {
        self.applied.len() as i32
    }

    /// `SetModifier` (`hxx:91`) — 1-based.
    pub fn set_modifier(&mut self, numod: i32) -> bool {
        if numod < 1 || numod as usize > self.applied.len() {
            self.active = None;
            return false;
        }
        self.active = Some((numod as usize) - 1);
        true
    }

    pub fn file_modifier(&self) -> Option<Arc<dyn GeneralModifier>> {
        self.active
            .and_then(|i| self.applied.get(i).map(|s| s.modifier.clone()))
    }

    pub fn is_for_none(&self) -> bool {
        self.active.is_none()
    }

    pub fn is_for_all(&self) -> bool {
        match self.active {
            Some(i) => self.applied[i].entities.is_empty(),
            None => true,
        }
    }

    pub fn selected_entities(&self) -> &[EntityId] {
        match self.active {
            Some(i) => &self.applied[i].entities,
            None => &[],
        }
    }

    pub fn add_fail(&mut self, msg: &str) {
        self.checks.push(format!("FAIL: {msg}"));
    }

    pub fn add_warning(&mut self, msg: &str) {
        self.checks.push(format!("WARN: {msg}"));
    }

    pub fn checks(&self) -> &[String] {
        &self.checks
    }
}
