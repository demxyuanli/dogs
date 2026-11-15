//! `IGESCAFControl` Reader / Writer (`TKDEIGES/IGESCAFControl`).
//!
//! Attribute Transfer onto XCAF after `IGESControl` geometry read. Mirrors
//! STEPCAFControl mode flags; full color/layer/name entity walks that need a
//! live TransientProcess stay UNPORTED where cited.

mod reader;
mod writer;

pub use reader::IgesCafReader;
pub use writer::IgesCafWriter;
