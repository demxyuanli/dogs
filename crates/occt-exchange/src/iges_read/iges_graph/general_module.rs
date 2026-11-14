//! `IGESGraph_GeneralModule` (`IGESGraph_GeneralModule.cxx`).
#![allow(dead_code)]

use super::entities::GraphEntity;
use super::tools;

/// `OwnSharedCase` (`cxx:60+`) — shared references for the entity.
pub fn own_shared_case(ent: &GraphEntity) -> Vec<usize> {
    tools::own_shared(ent)
}

/// `OwnCheckCase` — tool OwnCheck messages.
pub fn own_check_case(ent: &GraphEntity) -> Vec<&'static str> {
    tools::own_check(ent)
}

/// Category is Drawing for IGESGraph entities (`GeneralModule` CategoryNumber).
pub fn category_number(_cn: i32) -> &'static str {
    "Drawing"
}
