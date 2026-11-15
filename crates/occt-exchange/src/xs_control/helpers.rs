//! `XSControl.cxx` package helpers (`Session` / `Vars`).

use std::sync::{Arc, Mutex};

use crate::if_select::session::SessionPilot;

use super::vars::Vars;
use super::work_session::XsWorkSession;

/// `XSControl::Session` (`XSControl.cxx:20-24`) — downcast pilot session.
pub fn session_from_pilot(pilot: &SessionPilot) -> Option<Arc<Mutex<XsWorkSession>>> {
    // Pilot holds if_select WorkSession; XS session is separate Arc when set.
    // Until SessionPilot carries XsWorkSession, callers pass it explicitly.
    let _ = pilot;
    None
}

/// `XSControl::Vars` (`XSControl.cxx:26-35`).
pub fn vars_from_pilot(pilot: &SessionPilot) -> Option<Arc<Vars>> {
    session_from_pilot(pilot).and_then(|ws| {
        ws.lock()
            .ok()
            .map(|s| s.vars())
    })
}
