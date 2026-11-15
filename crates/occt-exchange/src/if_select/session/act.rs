//! `IFSelect_Act` (`IFSelect_Act.cxx`).

use std::sync::{Arc, Mutex, OnceLock};

use crate::if_select::enums::ReturnStatus;

use super::activator::{
    add_command, add_set_command, Activator, ActivatorBase, SessionPilotRef,
};

/// `IFSelect_ActFunc` — `ReturnStatus (*)(SessionPilot)`.
pub type ActFunc = fn(SessionPilotRef) -> ReturnStatus;

static DEF_GROUP: OnceLock<Mutex<(String, String)>> = OnceLock::new();

fn def_group() -> &'static Mutex<(String, String)> {
    DEF_GROUP.get_or_init(|| Mutex::new((String::new(), String::new())))
}

/// `IFSelect_Act`.
pub struct Act {
    base: ActivatorBase,
    name: String,
    help: String,
    func: Option<ActFunc>,
}

impl Act {
    pub fn new(name: &str, help: &str, func: ActFunc) -> Self {
        Self {
            base: ActivatorBase::default(),
            name: name.to_string(),
            help: help.to_string(),
            func: Some(func),
        }
    }

    /// `SetGroup` static (`cxx:46-58`).
    pub fn set_group(group: &str, file: &str) {
        let mut g = def_group().lock().unwrap_or_else(|e| e.into_inner());
        g.0.clear();
        if !group.is_empty() {
            g.0.push_str(group);
        }
        g.1.clear();
        if !file.is_empty() {
            g.1.push_str(file);
        }
    }

    /// `AddFunc` (`cxx:60-70`).
    pub fn add_func(name: &str, help: &str, func: ActFunc) {
        let mut act = Act::new(name, help, func);
        let g = def_group().lock().unwrap_or_else(|e| e.into_inner());
        if !g.0.is_empty() {
            act.base.set_for_group(&g.0, "");
        }
        drop(g);
        let arc: Arc<dyn Activator> = Arc::new(act);
        add_command(arc, 1, name);
    }

    /// `AddFSet` (`cxx:72-82`).
    pub fn add_fset(name: &str, help: &str, func: ActFunc) {
        let mut act = Act::new(name, help, func);
        let g = def_group().lock().unwrap_or_else(|e| e.into_inner());
        if !g.0.is_empty() {
            act.base.set_for_group(&g.0, &g.1);
        }
        drop(g);
        let arc: Arc<dyn Activator> = Arc::new(act);
        add_set_command(arc, 1, name);
    }
}

impl Activator for Act {
    fn do_command(&self, _number: i32, pilot: SessionPilotRef) -> ReturnStatus {
        match self.func {
            Some(f) => f(pilot),
            None => ReturnStatus::RetVoid,
        }
    }

    fn help(&self, _number: i32) -> &str {
        &self.help
    }

    fn group(&self) -> &str {
        &self.base.group
    }

    fn file(&self) -> &str {
        &self.base.file
    }
}
