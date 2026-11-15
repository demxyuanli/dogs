//! Bridge between Part A `SessionPilotRef` (usize) and Part B `SessionPilot`.

use std::cell::RefCell;
use std::collections::HashMap;

use super::activator::SessionPilotRef;
use super::session_pilot::SessionPilot;

thread_local! {
    static PILOTS: RefCell<HashMap<SessionPilotRef, *mut SessionPilot>> =
        RefCell::new(HashMap::new());
    static NEXT_ID: RefCell<SessionPilotRef> = RefCell::new(1);
}

pub fn bind_pilot(pilot: &mut SessionPilot) -> SessionPilotRef {
    PILOTS.with(|map| {
        let id = NEXT_ID.with(|n| {
            let mut v = n.borrow_mut();
            let id = *v;
            *v += 1;
            id
        });
        map.borrow_mut().insert(id, pilot as *mut SessionPilot);
        id
    })
}

pub fn unbind_pilot(id: SessionPilotRef) {
    PILOTS.with(|map| {
        map.borrow_mut().remove(&id);
    });
}

pub fn with_pilot<R>(id: SessionPilotRef, f: impl FnOnce(&mut SessionPilot) -> R) -> Option<R> {
    PILOTS.with(|map| {
        let ptr = map.borrow().get(&id).copied()?;
        // Safety: bind_pilot keeps the pointer live for the dispatch scope.
        let pilot = unsafe { &mut *ptr };
        Some(f(pilot))
    })
}
