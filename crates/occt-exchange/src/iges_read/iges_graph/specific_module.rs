//! `IGESGraph_SpecificModule` (`IGESGraph_SpecificModule.cxx`).
#![allow(dead_code)]

use super::entities::GraphEntity;
use super::tools;

/// Whether OwnDump is wired for any CN (registration touch).
pub fn own_dump_supported() -> bool {
    true
}

/// `OwnDump` (`cxx:53+`).
pub fn own_dump(cn: i32, ent: &GraphEntity) -> String {
    if ent.case_number() != cn {
        return String::new();
    }
    tools::own_dump(ent)
}
