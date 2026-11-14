//! `IGESDraw_GeneralModule` (`IGESDraw_GeneralModule.cxx`).
#![allow(dead_code)]

use super::entities::DrawEntity;
use super::tools;

/// `OwnSharedCase` (`cxx:59+`) — shared references for the entity.
pub fn own_shared_case(ent: &DrawEntity) -> Vec<usize> {
    tools::own_shared(ent)
}

/// `OwnCheckCase` — tool OwnCheck messages.
pub fn own_check_case(ent: &DrawEntity) -> Vec<&'static str> {
    tools::own_check(ent)
}

/// Category is Drawing for all IGESDraw entities (`GeneralModule` CategoryNumber).
pub fn category_number(_cn: i32) -> &'static str {
    "Drawing"
}
