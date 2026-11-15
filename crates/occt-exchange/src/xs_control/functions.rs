//! `XSControl_Functions` (`XSControl_Functions.cxx`).
//!
//! CLI command registration table for transfer-reader / write session ops.
//! Full Draw `IFSelect_Act` dispatch is deferred; descriptors mirror `Init`.

use std::sync::atomic::{AtomicBool, Ordering};

static INIT_ACTOR: AtomicBool = AtomicBool::new(false);

/// Registered XSControl command (`IFSelect_Act::AddFunc` entry).
#[derive(Debug, Clone, Copy)]
pub struct XsCommand {
    pub name: &'static str,
    pub help: &'static str,
}

const COMMANDS: &[XsCommand] = &[
    XsCommand {
        name: "xinit",
        help: "[norm:string to change norme] reinitialises according to the norm",
    },
    XsCommand {
        name: "xnorm",
        help: "displays current norm   +norm : changes it",
    },
    XsCommand {
        name: "newmodel",
        help: "produces a new empty model, for the session",
    },
    XsCommand {
        name: "tpclear",
        help: "Clears  TransferProcess (READ)",
    },
    XsCommand {
        name: "twclear",
        help: "Clears  TransferProcess (WRITE)",
    },
    XsCommand {
        name: "tpstat",
        help: "Statistics on TransferProcess (READ)",
    },
    XsCommand {
        name: "tpent",
        help: "[num:integer] Statistics on an entity of the model (READ)",
    },
    XsCommand {
        name: "tpitem",
        help: "[num:integer] Statistics on ITEM of transfer (READ)",
    },
    XsCommand {
        name: "tproot",
        help: "[num:integer] Statistics on a ROOT of transfert (READ)",
    },
    XsCommand {
        name: "twitem",
        help: "[num:integer] Statistics on an ITEM of transfer (WRITE)",
    },
    XsCommand {
        name: "twroot",
        help: "[num:integer] Statistics on a ROOT of transfer (WRITE)",
    },
    XsCommand {
        name: "trecord",
        help: "record : all root results; or num : for entity n0.num",
    },
    XsCommand {
        name: "trstat",
        help: "general statistics;  or num : stats on entity n0 num",
    },
    XsCommand {
        name: "trbegin",
        help: "begin-transfer-reader [init]",
    },
    XsCommand {
        name: "tread",
        help: "transfers all roots, or num|sel|sel num : entity list, by transfer-reader",
    },
    XsCommand {
        name: "trtp",
        help: "feeds commands tp... with results from tr...",
    },
    XsCommand {
        name: "tptr",
        help: "feeds tr... from tp... (may be incomplete)",
    },
    XsCommand {
        name: "twmode",
        help: "displays mode transfer write, + num  changes it",
    },
    XsCommand {
        name: "twstat",
        help: "Statistics on TransferProcess (WRITE)",
    },
    XsCommand {
        name: "selecttransfer",
        help: "selection (recognize from transfer actor)",
    },
];

/// `XSControl_Functions::Init` (`cxx:692-755`).
pub fn init() {
    if INIT_ACTOR.swap(true, Ordering::SeqCst) {
        return;
    }
    // IFSelect_Act::SetGroup("DE: General") + AddFunc table retained in COMMANDS.
}

pub fn registered_commands() -> &'static [XsCommand] {
    COMMANDS
}

pub fn find_command(name: &str) -> Option<&'static XsCommand> {
    COMMANDS.iter().find(|c| c.name == name)
}
