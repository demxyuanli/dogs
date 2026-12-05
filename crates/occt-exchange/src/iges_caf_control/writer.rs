//! `IGESCAFControl_Writer` (`IGESCAFControl_Writer.cxx`).

use occt_core::message::{ProgressRange, ProgressScope};

use crate::iges::write_iges;
use crate::model::BRepModel;
use crate::xcaf_doc::{DocSection, ShapeTool, XcafDocument};

/// `IGESCAFControl_Writer` — modes + Transfer from XCAF.
#[derive(Debug, Clone)]
pub struct IgesCafWriter {
    pub color_mode: bool,
    pub name_mode: bool,
    pub layer_mode: bool,
    iges_text: Option<String>,
}

impl Default for IgesCafWriter {
    fn default() -> Self {
        Self::new()
    }
}

impl IgesCafWriter {
    pub fn new() -> Self {
        Self {
            color_mode: true,
            name_mode: true,
            layer_mode: true,
            iges_text: None,
        }
    }

    pub fn set_color_mode(&mut self, mode: bool) {
        self.color_mode = mode;
    }
    pub fn set_name_mode(&mut self, mode: bool) {
        self.name_mode = mode;
    }
    pub fn set_layer_mode(&mut self, mode: bool) {
        self.layer_mode = mode;
    }

    /// Transfer document shapes to IGES text.
    ///
    /// Geometry via ShapeTool free shapes + `write_iges`. Color/level
    /// DirectPart emission is UNPORTED without IGES entity style APIs
    /// (IGESCAFControl_Writer.cxx).
    pub fn transfer(&mut self, doc: &XcafDocument) -> bool {
        self.transfer_with_progress(doc, &ProgressRange::default())
    }

    /// `IGESCAFControl_Writer::Transfer(labels, theProgress)` (`cxx:181-226`):
    /// `Message_ProgressScope aPS(theProgress, "Labels", labels.Length())`
    /// (`cxx:191`), loop condition `aPS.More()` and `AddShape(shape, aPS.Next())`
    /// (`cxx:192-198`). The emitter has no `AddShape(shape, theProgress)` entry
    /// in this port (see `crate::iges`), so the range stops at the label loop.
    pub fn transfer_with_progress(
        &mut self,
        doc: &XcafDocument,
        the_progress: &ProgressRange,
    ) -> bool {
        let Some(base) = doc.find_child_ro(doc.doc_label, DocSection::Shapes as i32) else {
            return false;
        };
        let s_tool = ShapeTool {
            base,
            shape_labels: Default::default(),
            simple_shapes: Default::default(),
            sub_shapes: Default::default(),
            has_simple_shapes: false,
        };
        let labels = s_tool.get_free_shapes(doc);
        if labels.is_empty() {
            return false;
        }
        let mut model = BRepModel::new();
        // `cxx:191`: `Message_ProgressScope aPS(theProgress, "Labels", labels.Length())`.
        let a_ps = ProgressScope::new(the_progress, Some("Labels"), labels.len() as f64, false);
        let mut i = 0usize;
        for lab in labels {
            // `cxx:192`: `i <= labels.Length() && aPS.More()`.
            if !a_ps.more() {
                break;
            }
            // `cxx:196`: `AddShape(shape, aPS.Next())`.
            let _a_shape_range = a_ps.next_step();
            let Some(shape) = doc.get(lab).and_then(|l| l.shape.clone()) else {
                continue;
            };
            let name = doc
                .name(lab)
                .map(|s| s.to_string())
                .unwrap_or_else(|| format!("Part{i}"));
            model.add(&name, shape);
            i += 1;
        }
        if model.shapes.is_empty() {
            return false;
        }
        let _ = (self.color_mode, self.name_mode, self.layer_mode);
        self.iges_text = Some(write_iges(&model));
        true
    }

    pub fn iges_text(&self) -> Option<&str> {
        self.iges_text.as_deref()
    }

    pub fn write_file(&self, path: &str) -> std::io::Result<()> {
        let Some(text) = &self.iges_text else {
            return Err(std::io::Error::new(
                std::io::ErrorKind::Other,
                "IGESCAFControl_Writer: no transfer result",
            ));
        };
        std::fs::write(path, text)
    }
}
