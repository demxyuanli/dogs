//! `IFSelect_Activator` (`IFSelect_Activator.cxx`).
//!
//! SessionPilot is out of Part A scope; `Do` takes an opaque pilot id.

use std::sync::{Arc, Mutex, OnceLock};

use crate::if_select::enums::ReturnStatus;

/// Opaque stand-in for `IFSelect_SessionPilot` (NOT ported in Part A).
pub type SessionPilotRef = usize;

/// `IFSelect_Activator`.
pub trait Activator: Send + Sync {
    fn do_command(&self, number: i32, pilot: SessionPilotRef) -> ReturnStatus;
    fn help(&self, number: i32) -> &str;
    fn group(&self) -> &str;
    fn file(&self) -> &str;
}

/// Registry entry (`thedico` / `thenums` / `theacts` / `themodes`).
struct CommandEntry {
    number: i32,
    actor: Arc<dyn Activator>,
    mode: i32,
    command: String,
}

struct Registry {
    /// command -> 1-based index into entries
    dico: Vec<(String, usize)>,
    entries: Vec<CommandEntry>,
}

impl Registry {
    fn new() -> Self {
        Self {
            dico: Vec::new(),
            entries: Vec::new(),
        }
    }
}

fn registry() -> &'static Mutex<Registry> {
    static REG: OnceLock<Mutex<Registry>> = OnceLock::new();
    REG.get_or_init(|| Mutex::new(Registry::new()))
}

/// Shared Activator fields + static Adding/Select/Commands.
pub struct ActivatorBase {
    pub group: String,
    pub file: String,
}

impl Default for ActivatorBase {
    fn default() -> Self {
        Self {
            group: "XSTEP".to_string(),
            file: String::new(),
        }
    }
}

impl ActivatorBase {
    pub fn set_for_group(&mut self, group: &str, file: &str) {
        self.group = group.to_string();
        self.file = file.to_string();
    }
}

/// `Adding` (`cxx:30-49`).
pub fn adding(actor: Arc<dyn Activator>, number: i32, command: &str, mode: i32) {
    let mut reg = registry().lock().unwrap_or_else(|e| e.into_inner());
    if reg.dico.iter().any(|(c, _)| c == command) {
        // OCCT debug-only conflict warning; first definition remains.
        return;
    }
    reg.entries.push(CommandEntry {
        number,
        actor,
        mode,
        command: command.to_string(),
    });
    let idx = reg.entries.len(); // 1-based
    reg.dico.push((command.to_string(), idx));
}

/// Record command mode 0 (`Add`).
pub fn add_command(actor: Arc<dyn Activator>, number: i32, command: &str) {
    adding(actor, number, command, 0);
}

/// Record command mode 1 (`AddSet`).
pub fn add_set_command(actor: Arc<dyn Activator>, number: i32, command: &str) {
    adding(actor, number, command, 1);
}

/// `Remove` (`cxx:61-64`).
pub fn remove_command(command: &str) {
    let mut reg = registry().lock().unwrap_or_else(|e| e.into_inner());
    reg.dico.retain(|(c, _)| c != command);
}

/// `Select` (`cxx:66-78`).
pub fn select_command(command: &str) -> Option<(i32, Arc<dyn Activator>)> {
    let reg = registry().lock().unwrap_or_else(|e| e.into_inner());
    let num = reg.dico.iter().find(|(c, _)| c == command)?.1;
    let e = &reg.entries[num - 1];
    Some((e.number, e.actor.clone()))
}

/// `Mode` (`cxx:80-88`).
pub fn command_mode(command: &str) -> i32 {
    let reg = registry().lock().unwrap_or_else(|e| e.into_inner());
    match reg.dico.iter().find(|(c, _)| c == command) {
        Some((_, num)) => reg.entries[num - 1].mode,
        None => -1,
    }
}

/// `Commands` (`cxx:90-126`).
pub fn commands(mode: i32, command: &str) -> Vec<String> {
    let reg = registry().lock().unwrap_or_else(|e| e.into_inner());
    let mut list = Vec::new();
    for (key, idx) in &reg.dico {
        if !key.starts_with(command) {
            continue;
        }
        if mode < 0 {
            let acti = &reg.entries[idx - 1].actor;
            if command.is_empty() || command == acti.group() {
                list.push(key.clone());
            }
        } else if reg.entries[idx - 1].mode == mode {
            list.push(key.clone());
        }
    }
    list
}
