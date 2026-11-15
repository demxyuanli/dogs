//! `STEPCAFControl` helpers used by XCAF GDT transfer.
//!
//! Full STEPCAFControl_Reader/Writer remain elsewhere under `step/`; this
//! module owns `STEPCAFControl_GDTProperty` name/enum tables.

pub mod gdt_property;

pub use gdt_property::*;
