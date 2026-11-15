//! `IFSelect_ShareOut` (`IFSelect_ShareOut.cxx` dispatch/modifier core).

use std::sync::Arc;

use super::dispatch::Dispatch;
use super::modifier::GeneralModifier;

/// `IFSelect_ShareOut`.
pub struct ShareOut {
    dispatches: Vec<Arc<dyn Dispatch>>,
    model_modifiers: Vec<Arc<dyn GeneralModifier>>,
    file_modifiers: Vec<Arc<dyn GeneralModifier>>,
    last_run: i32,
    nb_defs: i32,
    default_root: String,
}

impl ShareOut {
    pub fn new() -> Self {
        Self {
            dispatches: Vec::new(),
            model_modifiers: Vec::new(),
            file_modifiers: Vec::new(),
            last_run: 0,
            nb_defs: 0,
            default_root: "Default".to_string(),
        }
    }

    pub fn clear(&mut self, only_disp: bool) {
        self.dispatches.clear();
        self.clear_result(!only_disp);
        if only_disp {
            return;
        }
        self.model_modifiers.clear();
        self.file_modifiers.clear();
    }

    pub fn clear_result(&mut self, also_name: bool) {
        self.last_run = 0;
        if also_name {
            self.nb_defs = 0;
        }
    }

    pub fn last_run(&self) -> i32 {
        self.last_run
    }

    pub fn set_last_run(&mut self, last: i32) {
        self.last_run = last;
    }

    pub fn nb_dispatches(&self) -> i32 {
        self.dispatches.len() as i32
    }

    pub fn dispatch(&self, num: i32) -> Option<Arc<dyn Dispatch>> {
        if num <= 0 || num as usize > self.dispatches.len() {
            return None;
        }
        Some(self.dispatches[(num as usize) - 1].clone())
    }

    pub fn add_dispatch(&mut self, disp: Arc<dyn Dispatch>) {
        self.dispatches.push(disp);
    }

    pub fn remove_dispatch(&mut self, rank: i32) -> bool {
        if rank <= self.last_run || rank as usize > self.dispatches.len() {
            return false;
        }
        self.dispatches.remove((rank as usize) - 1);
        true
    }

    pub fn add_modif(&mut self, modifier: Arc<dyn GeneralModifier>, for_model: bool, atnum: i32) {
        let list = if for_model {
            &mut self.model_modifiers
        } else {
            &mut self.file_modifiers
        };
        if atnum > 0 && (atnum as usize) <= list.len() {
            list.insert((atnum as usize) - 1, modifier);
        } else {
            list.push(modifier);
        }
    }

    pub fn nb_modifiers(&self, for_model: bool) -> i32 {
        if for_model {
            self.model_modifiers.len() as i32
        } else {
            self.file_modifiers.len() as i32
        }
    }

    pub fn general_modifier(
        &self,
        for_model: bool,
        num: i32,
    ) -> Option<Arc<dyn GeneralModifier>> {
        let list = if for_model {
            &self.model_modifiers
        } else {
            &self.file_modifiers
        };
        if num <= 0 || num as usize > list.len() {
            return None;
        }
        Some(list[(num as usize) - 1].clone())
    }

    pub fn default_root_name(&self) -> &str {
        &self.default_root
    }

    pub fn set_default_root_name(&mut self, name: &str) {
        self.default_root = name.to_string();
    }
}

impl Default for ShareOut {
    fn default() -> Self {
        Self::new()
    }
}
