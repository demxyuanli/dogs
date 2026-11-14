//! `IGESDimen_Protocol` (`IGESDimen_Protocol.cxx`).
//!
//! Resources are IGESGraph then IGESGeom (`cxx:50-67`). Those packages are not
//! yet separate Rust protocols; registration here records the CN table only.

/// `IGESDimen_Protocol::TypeNumber` CN for each entity class name.
#[allow(dead_code)]
pub(super) fn type_number_for_cn(cn: i32) -> bool {
    (1..=23).contains(&cn)
}

/// `IGESDimen_Protocol::NbResources` (`cxx:50-53`).
#[allow(dead_code)]
pub(super) const NB_RESOURCES: i32 = 2;
