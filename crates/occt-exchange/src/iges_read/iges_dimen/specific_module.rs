//! `IGESDimen_SpecificModule` (`IGESDimen_SpecificModule.cxx`).
//!
//! `OwnDump` needs `IGESData_IGESDumper`, which the port does not host. The CN
//! dispatch table is retained so a later dump path can call each Tool.

/// `IGESDimen_SpecificModule::OwnDump` CN range (1..=23).
#[allow(dead_code)]
pub(super) fn own_dump_supported(cn: i32) -> bool {
    (1..=23).contains(&cn)
}
