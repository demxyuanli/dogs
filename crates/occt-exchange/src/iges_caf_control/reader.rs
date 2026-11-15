//! `IGESCAFControl_Reader` (`IGESCAFControl_Reader.cxx`).

use std::path::Path;

use crate::if_select::enums::ReturnStatus;
use crate::iges_read::read_iges_shape;
use crate::xcaf_doc::{
    init_xcaf_document, ColorTool, DocumentTool, LayerTool, ShapeTool, XcafDocument,
};

/// `IGESCAFControl_Reader` mode flags + Transfer into XCAF.
#[derive(Debug, Clone)]
pub struct IgesCafReader {
    pub color_mode: bool,
    pub name_mode: bool,
    pub layer_mode: bool,
    file_path: Option<String>,
}

impl Default for IgesCafReader {
    fn default() -> Self {
        Self::new()
    }
}

impl IgesCafReader {
    /// `IGESCAFControl_Reader()` — modes default on (`Reader.cxx` ctor).
    pub fn new() -> Self {
        Self {
            color_mode: true,
            name_mode: true,
            layer_mode: true,
            file_path: None,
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

    /// `ReadFile` — remember path; geometry loads in Transfer.
    pub fn read_file(&mut self, path: &str) -> ReturnStatus {
        if Path::new(path).is_file() {
            self.file_path = Some(path.to_string());
            ReturnStatus::RetDone
        } else {
            ReturnStatus::RetError
        }
    }

    /// `Transfer` (`cxx:164-...`): geometry via IGESControl_Reader, then attrs.
    pub fn transfer(&mut self, doc: &mut XcafDocument) -> bool {
        let Some(path) = self.file_path.clone() else {
            return false;
        };

        // Units (`cxx:174-...`).
        if DocumentTool::get_length_unit(doc).is_none() {
            DocumentTool::set_length_unit(doc, 0.001, "mm");
        }

        let shape = match read_iges_shape(&path) {
            Ok(s) => s,
            Err(_) => return false,
        };

        DocumentTool::set(doc, doc.root, true);
        let mut s_tool = ShapeTool::set(doc, doc.root);
        let _color_tool = ColorTool::set(doc, doc.root);
        let _layer_tool = LayerTool::set(doc, doc.root);

        // `AddShape` / AddCompositeShape (`cxx:99-160`).
        let Some(lab) = s_tool.add_shape(doc, shape, true, true) else {
            return false;
        };
        if self.name_mode && doc.name(lab).is_none() {
            doc.set_name(lab, "IGES");
        }
        // UNPORTED: IGES entity color/level DirectPart walk
        // (IGESCAFControl_Reader.cxx Transfer attribute arms) — needs
        // TransientProcess binders from the IGES WorkSession.
        let _ = (self.color_mode, self.layer_mode);
        true
    }

    /// `Perform` — ReadFile + Transfer.
    pub fn perform(&mut self, filename: &str, doc: &mut XcafDocument) -> bool {
        if self.read_file(filename) != ReturnStatus::RetDone {
            return false;
        }
        self.transfer(doc)
    }

    pub fn transfer_new_document(&mut self) -> Option<XcafDocument> {
        let (mut doc, _, _, _, _) = init_xcaf_document();
        if self.transfer(&mut doc) {
            Some(doc)
        } else {
            None
        }
    }
}
