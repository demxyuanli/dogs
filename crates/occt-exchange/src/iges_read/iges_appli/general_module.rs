//! `IGESAppli_GeneralModule` (`IGESAppli_GeneralModule.cxx`).
#![allow(dead_code)]

use super::entities::AppliEntity;
use super::tools;

/// `OwnSharedCase` (`cxx:71+`) — shared references for the entity.
pub fn own_shared_case(ent: &AppliEntity) -> Vec<usize> {
    tools::own_shared(ent)
}

/// `CategoryNumber` (`cxx:869-882`).
pub fn category_number(cn: i32) -> &'static str {
    if cn == 4 || cn == 5 || cn == 17 {
        "Piping"
    } else if cn == 2 || cn == 3 || (9..=12).contains(&cn) {
        "FEA"
    } else {
        "Professional"
    }
}
