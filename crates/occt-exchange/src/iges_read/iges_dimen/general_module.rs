//! `IGESDimen_GeneralModule` (`IGESDimen_GeneralModule.cxx`).
//!
//! OwnSharedCase is covered by [`super::entities::dimen_pointer_targets`].
//! OwnCopy / OwnCheck / DirChecker / OwnCorrect are not exercised by the
//! current read/transfer path (same omission as IGESBasic / IGESSolid tools).

use super::entities::{dimen_pointer_targets, DimenEntity};

/// `IGESDimen_GeneralModule::OwnSharedCase` (`cxx:78-...`): CN selects the
/// Tool's `OwnShared`, which is the pointer list on [`DimenEntity`].
pub(in crate::iges_read) fn own_shared_case(data: &DimenEntity) -> Vec<usize> {
    dimen_pointer_targets(data)
}

/// `IGESDimen_GeneralModule` category numbers used by the protocol table.
/// Dimension entities are draughting (`Interface_Category` "Drawing").
#[allow(dead_code)]
pub(super) fn category_number(_cn: i32) -> i32 {
    // `IGESDimen_GeneralModule::CategoryNumber` returns Drawing for all CNs.
    1
}
