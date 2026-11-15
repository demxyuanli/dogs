//! `XCAFDoc_DimTolTool` (`XCAFDoc_DimTolTool.cxx`).

mod create;
mod link;

pub use create::*;
pub use link::*;

use super::document_tool::DocumentTool;
use super::label::XcafDocument;

pub const DIM_TOL_TOOL_ID: &str = "72afb19b-44de-11d8-8776-001083004c77";

/// Dimension / tolerance / datum table tool.
#[derive(Debug, Clone)]
pub struct DimTolTool {
    pub base: usize,
}

impl DimTolTool {
    pub fn get_id() -> &'static str {
        DIM_TOL_TOOL_ID
    }

    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        let base = DocumentTool::dgts_label(doc, access);
        Self { base }
    }

    pub fn base_label(&self) -> usize {
        self.base
    }
}
