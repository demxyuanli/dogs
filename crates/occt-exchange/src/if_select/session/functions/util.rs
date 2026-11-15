//! Shared ActFunc helpers for pilot / session access.

use std::sync::{Arc, Mutex};

use crate::if_select::enums::ReturnStatus;
use crate::if_select::selection::Selection;

use super::super::activator::SessionPilotRef;
use super::super::pilot_registry::with_pilot;
use super::super::session_pilot::SessionPilot;
use super::super::work_session::WorkSession;
use super::super::work_session_pilot_ext::SelHolder;

pub fn unported(msg: &str, cxx: &str) -> ReturnStatus {
    println!("UNPORTED: {msg} ({cxx})");
    ReturnStatus::RetFail
}

pub fn with_pilot_status(
    pilot: SessionPilotRef,
    f: impl FnOnce(&mut SessionPilot) -> ReturnStatus,
) -> ReturnStatus {
    with_pilot(pilot, f).unwrap_or(ReturnStatus::RetFail)
}

pub fn with_session(
    pilot: SessionPilotRef,
    f: impl FnOnce(&mut SessionPilot, &Arc<Mutex<WorkSession>>) -> ReturnStatus,
) -> ReturnStatus {
    with_pilot_status(pilot, |p| {
        let Some(sess) = p.session().cloned() else {
            return ReturnStatus::RetFail;
        };
        f(p, &sess)
    })
}

pub fn record_selection(pilot: SessionPilotRef, sel: Arc<dyn Selection>) -> ReturnStatus {
    with_pilot_status(pilot, |p| p.record_item(Some(Arc::new(SelHolder(sel)))))
}

pub fn record_any(
    pilot: SessionPilotRef,
    item: Arc<dyn std::any::Any + Send + Sync>,
) -> ReturnStatus {
    with_pilot_status(pilot, |p| p.record_item(Some(item)))
}
