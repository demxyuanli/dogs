//! `XCAFDoc_ShapeTool` (`XCAFDoc_ShapeTool.cxx`).
//!
//! Split across themed modules; public surface re-exported here.

mod add;
mod assembly;
mod expand;
mod query;
mod search;
mod shuo;

pub use add::*;
pub use assembly::*;
pub use expand::*;
pub use query::*;
pub use search::*;
pub use shuo::*;

use std::collections::HashMap;

use occt_topo::shape::TopoShape;

use super::document_tool::DocumentTool;
use super::guids::SHAPE_TOOL_ID;
use super::label::{LabelId, XcafDocument};

static mut AUTO_NAMING: bool = true;

/// Shape section tool (`XCAFDoc_ShapeTool`).
#[derive(Debug, Clone)]
pub struct ShapeTool {
    pub base: usize,
    /// `myShapeLabels` — located shape id -> label.
    pub shape_labels: HashMap<u64, usize>,
    /// `mySimpleShapes` — computed simple-shape map.
    pub simple_shapes: HashMap<u64, usize>,
    /// `mySubShapes` — sub-shape id -> main shape label.
    pub sub_shapes: HashMap<u64, usize>,
    pub has_simple_shapes: bool,
}

impl ShapeTool {
    pub fn get_id() -> &'static str {
        SHAPE_TOOL_ID
    }

    /// `XCAFDoc_ShapeTool::Set` (`cxx:67-77`).
    pub fn set(doc: &mut XcafDocument, access: usize) -> Self {
        let base = DocumentTool::shapes_label(doc, access);
        let mut tool = Self {
            base,
            shape_labels: HashMap::new(),
            simple_shapes: HashMap::new(),
            sub_shapes: HashMap::new(),
            has_simple_shapes: false,
        };
        tool.init();
        tool
    }

    /// `Init` (`cxx:684-687`).
    pub fn init(&mut self) {
        self.has_simple_shapes = false;
    }

    pub fn base_label(&self) -> usize {
        self.base
    }

    /// `SetAutoNaming` / `AutoNaming` (`cxx:691-701`).
    pub fn set_auto_naming(v: bool) {
        unsafe {
            AUTO_NAMING = v;
        }
    }

    pub fn auto_naming() -> bool {
        unsafe { AUTO_NAMING }
    }

    pub(crate) fn bind_shape(&mut self, shape: &TopoShape, lab: usize) {
        self.shape_labels.insert(shape.shape_id(), lab);
    }

    pub(crate) fn lookup_shape(&self, shape: &TopoShape) -> LabelId {
        self.shape_labels.get(&shape.shape_id()).copied()
    }
}
