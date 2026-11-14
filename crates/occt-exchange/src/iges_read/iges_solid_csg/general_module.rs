//! `IGESSolid_GeneralModule` (`IGESSolid_GeneralModule.cxx`) — CSG OwnSharedCase.
//!
//! OwnCopy / OwnCheck / DirChecker / OwnCorrect are not exercised by the
//! current read/transfer path (same omission as IGESDimen / IGESDefs tools).

use super::entities::{solid_csg_pointer_targets, SolidCsgEntity};

/// `IGESSolid_GeneralModule::OwnSharedCase` for the CSG CN subset.
pub(in crate::iges_read) fn own_shared_case(data: &SolidCsgEntity) -> Vec<usize> {
    solid_csg_pointer_targets(data)
}

/// `IGESSolid_GeneralModule::CategoryNumber` (`cxx:1071-1076`) — Shape.
#[allow(dead_code)]
pub(super) fn category_number(_cn: i32) -> i32 {
    1
}
