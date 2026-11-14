//! `IGESBasic_GeneralModule` (`IGESBasic_GeneralModule.cxx`).
#![allow(dead_code)]

use super::entities::BasicEntity;
use super::tools;

/// `OwnSharedCase` — shared references for the entity.
pub fn own_shared_case(ent: &BasicEntity) -> Vec<usize> {
    tools::own_shared(ent)
}

/// `OwnCheckCase` — tool OwnCheck messages.
pub fn own_check_case(ent: &BasicEntity) -> Vec<&'static str> {
    tools::own_check(ent)
}

/// Category is Auxiliary for IGESBasic entities (`GeneralModule` CategoryNumber).
pub fn category_number(_cn: i32) -> &'static str {
    "Auxiliary"
}
