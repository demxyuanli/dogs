//! `IGESCAFControl` Reader / Writer (`TKDEIGES/IGESCAFControl`).
//!
//! Attribute Transfer onto XCAF after `IGESControl` geometry read. DirectPart
//! color/level/name walks use [`IgesInfoAdapter`] directory fields; live
//! TransientProcess binder SearchUsingMap remains best-effort on the root.

mod color;
mod reader;
mod writer;

pub use color::{decode_color, encode_color};
pub use reader::IgesCafReader;
pub use writer::IgesCafWriter;
