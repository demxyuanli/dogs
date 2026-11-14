//! `IGESDefs_GeneralModule` (`IGESDefs_GeneralModule.cxx`).
#![allow(dead_code)]

use super::entities::DefsEntity;
use super::tools;

/// `OwnSharedCase` (`cxx:46-125`) — shared references for the entity.
pub fn own_shared_case(ent: &DefsEntity) -> Vec<usize> {
    tools::own_shared(ent)
}

/// `OwnCheckCase` — tool OwnCheck messages.
pub fn own_check_case(ent: &DefsEntity) -> Vec<&'static str> {
    tools::own_check(ent)
}

/// Category is Auxiliary for IGESDefs entities (`GeneralModule` CategoryNumber).
pub fn category_number(_cn: i32) -> &'static str {
    "Auxiliary"
}
