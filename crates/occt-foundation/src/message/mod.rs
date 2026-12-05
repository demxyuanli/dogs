//! `Message` — messaging and progress reporting. Source: `FoundationClasses/TKernel/Message`.
//!
//! - [`Gravity`] / [`send_message`]: `Message_Gravity` + `Message_Messenger`.
//! - [`ProgressIndicator`] / [`ProgressScope`] / [`ProgressRange`]: hierarchical progress
//!   indication (`Message_ProgressIndicator` / `Message_ProgressScope` / `Message_ProgressRange`).

mod progress;

pub use progress::{ProgressIndicator, ProgressObserver, ProgressRange, ProgressScope, ScopeData};

/// Severity level for messages (`Message_Gravity.hxx:25-40`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Gravity {
    Trace,
    Info,
    Warning,
    Alarm,
    Fail,
}

/// Sends a message at a given gravity level.
pub fn send_message(gravity: Gravity, msg: &str) {
    match gravity {
        Gravity::Trace | Gravity::Info => eprintln!("[info] {msg}"),
        Gravity::Warning => eprintln!("[warn] {msg}"),
        Gravity::Alarm | Gravity::Fail => eprintln!("[error] {msg}"),
    }
}
