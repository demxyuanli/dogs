//! `IGESSelect::Run` / `WhatIges` (`IGESSelect.cxx`).

use std::sync::{Arc, Mutex};

use crate::if_select::session::{functions, SessionPilot, WorkSession};

use super::work_library::IgesSelectWorkLibrary;

/// `IGESSelect::Run` (`cxx:27-37`).
pub fn run() {
    functions::init();
    let mut pilot = SessionPilot::new("XSTEP-IGES>");
    // IGESSelect_Activator registration: command dictionary filled by Activator ctor.
    // UNPORTED: IGESSelect_Activator full command table (IGESSelect_Activator.cxx)
    let ws = Arc::new(Mutex::new(WorkSession::new()));
    pilot.set_session(Arc::clone(&ws));
    pilot.set_library(Arc::new(IgesSelectWorkLibrary::new(false)));
    // Interactive ReadScript(stdin) returns RetStop immediately in this port.
    let _ = pilot.read_script("");
}

/// `IGESSelect::WhatIges` (`cxx:39-59`).
pub fn what_iges(
    ent_id: i32,
    model_nb: i32,
) -> i32 {
    if ent_id <= 0 || model_nb <= 0 {
        return 0;
    }
    // Plane / View / SingleParent analysis UNPORTED — returns 0 (`cxx:56-58`).
    0
}
