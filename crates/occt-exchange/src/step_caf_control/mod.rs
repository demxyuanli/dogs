//! `STEPCAFControl` package (`TKXDESTEP/STEPCAFControl`).
//!
//! - [`gdt_property`] — `STEPCAFControl_GDTProperty` name/enum tables
//! - [`reader`] — `STEPCAFControl_Reader` Read / Transfer / Perform into XCAF
//! - [`writer`] — `STEPCAFControl_Writer` Transfer / Write via STEP write paths
//! - [`controller`] / [`actor_write`] / [`extern_file`] — supporting types

pub mod actor_write;
pub mod controller;
pub mod extern_file;
pub mod gdt_property;
pub mod reader;
pub mod writer;

pub use actor_write::ActorWrite;
pub use controller::Controller;
pub use extern_file::ExternFile;
pub use gdt_property::*;
pub use reader::CafReader;
pub use writer::{CafWriter, StepModelType};
