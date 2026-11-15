//! `XSControl_FuncShape::Init` (`cxx:1110-1166`).

use std::sync::atomic::{AtomicBool, Ordering};

static INIT_ACTOR: AtomicBool = AtomicBool::new(false);

/// Registered command descriptor (stand-in for `IFSelect_Act::AddFunc`).
#[derive(Debug, Clone, Copy)]
pub struct FuncShapeCommand {
    pub name: &'static str,
    pub help: &'static str,
}

const COMMANDS: &[FuncShapeCommand] = &[
    FuncShapeCommand {
        name: "tpdraw",
        help: "[mode:item or root]  num|*  [nomvar] Passes an ITEM to Shape Draw (Start or Result)",
    },
    FuncShapeCommand {
        name: "tpcompound",
        help: "name:cstring [givelist] : -> compound with Shapes Root or from givelist",
    },
    FuncShapeCommand {
        name: "trdraw",
        help: "results ->DRAW : all;  or num [name] : from ent.num -> DRAW [name/tread_num]",
    },
    FuncShapeCommand {
        name: "trsave",
        help: "results ->files : all;  or num [name] : from ent.num -> DRAW [name/tread_num]",
    },
    FuncShapeCommand {
        name: "trcomp",
        help: "results -> 1 compound -> DRAW + name optional",
    },
    FuncShapeCommand {
        name: "trscomp",
        help: "results -> 1 compound -> file + name optional",
    },
    FuncShapeCommand {
        name: "fromshape",
        help: "shape [level=1]: imported/exported entity (when known)",
    },
    FuncShapeCommand {
        name: "trconnexent",
        help: "name of draw shape : entities -> connected shapes (when known)",
    },
    FuncShapeCommand {
        name: "trimport",
        help: "filename or .  varname  givelist  -> 1 shape per entity",
    },
    FuncShapeCommand {
        name: "trimpcomp",
        help: "filename or .  varname  givelist -> one xcompound",
    },
    FuncShapeCommand {
        name: "twrite",
        help: "shape : transfer write for this shape, AFTER newmodel !",
    },
];

/// `XSControl_FuncShape::Init` (`cxx:1110-1166`).
pub fn init() {
    if INIT_ACTOR.swap(true, Ordering::SeqCst) {
        return;
    }
    // UNPORTED: `IFSelect_Act::SetGroup` / `AddFunc` Draw registration
    // (`cxx:1119-1161`) — command table is retained via [`registered_commands`].
}

pub fn registered_commands() -> &'static [FuncShapeCommand] {
    COMMANDS
}
