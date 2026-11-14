//! `IGESSolid_SpecificModule` (`IGESSolid_SpecificModule.cxx`) — CSG OwnDump CNs.
//!
//! `OwnDump` needs `IGESData_IGESDumper`, which the port does not host.

/// CSG case numbers that have a Tool OwnDump arm.
#[allow(dead_code)]
pub(super) fn own_dump_supported(cn: i32) -> bool {
    matches!(cn, 1 | 2 | 3 | 5 | 8 | 13 | 14 | 16 | 17 | 18 | 19 | 20 | 23)
}
