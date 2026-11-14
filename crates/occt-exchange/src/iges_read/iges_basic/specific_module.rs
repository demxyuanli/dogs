//! `IGESBasic_SpecificModule` (`IGESBasic_SpecificModule.cxx`).
#![allow(dead_code)]

use super::entities::BasicEntity;
use super::tools;

/// Whether OwnDump is wired for any CN (registration touch).
pub fn own_dump_supported() -> bool {
    true
}

/// `OwnDump`.
pub fn own_dump(cn: i32, ent: &BasicEntity) -> String {
    if ent.case_number() != cn {
        return String::new();
    }
    tools::own_dump(ent)
}
