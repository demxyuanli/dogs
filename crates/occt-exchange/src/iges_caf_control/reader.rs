//! `IGESCAFControl_Reader` (`IGESCAFControl_Reader.cxx`).

use std::path::Path;

use occt_core::quantity::{Color, ColorRGBA};

use crate::if_select::enums::ReturnStatus;
use crate::iges_read::read_iges_shape;
use crate::iges_select::iges_entity_info::IgesInfoAdapter;
use crate::xcaf_doc::{
    init_xcaf_document, ColorTool, ColorType, DocumentTool, LayerTool, ShapeTool, XcafDocument,
};

use super::color::decode_color;

/// `IGESCAFControl_Reader` mode flags + Transfer into XCAF.
#[derive(Debug, Clone)]
pub struct IgesCafReader {
    pub color_mode: bool,
    pub name_mode: bool,
    pub layer_mode: bool,
    file_path: Option<String>,
    /// Optional IGES directory fields for DirectPart attribute walk.
    pub(crate) iges_info: Option<IgesInfoAdapter>,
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
            iges_info: None,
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

    /// Attach directory-field adapter for DirectPart color/level walk.
    pub fn set_iges_info(&mut self, info: IgesInfoAdapter) {
        self.iges_info = Some(info);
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

        if DocumentTool::get_length_unit(doc).is_none() {
            DocumentTool::set_length_unit(doc, 0.001, "mm");
        }

        let shape = match read_iges_shape(&path) {
            Ok(s) => s,
            Err(_) => return false,
        };

        DocumentTool::set(doc, doc.root, true);
        let mut s_tool = ShapeTool::set(doc, doc.root);
        let color_tool = ColorTool::set(doc, doc.root);
        let layer_tool = LayerTool::set(doc, doc.root);

        let Some(lab) = s_tool.add_shape(doc, shape, true, true) else {
            return false;
        };
        if self.name_mode && doc.name(lab).is_none() {
            doc.set_name(lab, "IGES");
        }

        // DirectPart color/level walk (`cxx:215-360`).
        self.apply_direct_part_attrs(doc, &color_tool, &layer_tool, lab);
        true
    }

    /// Entity loop of `Transfer` attribute arms (`cxx:231-360`).
    ///
    /// Without TransientProcess binders, directory fields from
    /// [`IgesInfoAdapter`] drive color / level / name onto the transferred
    /// root label (DirectPart SearchUsingMap collapses to the root when the
    /// binder shape is the AddShape result). Live TP binder lookup is attempted
    /// via optional `shape_of_entity` when provided.
    fn apply_direct_part_attrs(
        &self,
        doc: &mut XcafDocument,
        color_tool: &ColorTool,
        layer_tool: &LayerTool,
        root_lab: usize,
    ) {
        self.apply_direct_part_attrs_with_map(doc, color_tool, layer_tool, root_lab, None);
    }

    /// DirectPart walk with optional entity->label map (`cxx:215-360`).
    pub fn apply_direct_part_attrs_with_map(
        &self,
        doc: &mut XcafDocument,
        color_tool: &ColorTool,
        layer_tool: &LayerTool,
        root_lab: usize,
        shape_of_entity: Option<&dyn Fn(i32) -> Option<usize>>,
    ) {
        use crate::iges_select::iges_entity_info::IgesEntityInfo;
        use crate::if_select::model::InterfaceModel;

        let Some(info) = self.iges_info.as_ref() else {
            return;
        };
        let nb = info.nb_entities();
        for i in 1..=nb {
            let id = i;
            // SearchUsingMap residual (`cxx:231-248`): prefer binder label.
            let lab = shape_of_entity
                .and_then(|f| f(id))
                .unwrap_or(root_lab);
            // Color (`cxx:250-284`): DefColor value/reference via use_flag.
            if self.color_mode {
                let def_color = info.use_flag(id).unwrap_or(0);
                if def_color == 1 || def_color == 2 {
                    let col = if def_color == 1 {
                        let rank = info.hierarchy_status(id).unwrap_or(8);
                        decode_color(rank)
                    } else {
                        Color::WHITE
                    };
                    color_tool.set_color_value(
                        doc,
                        lab,
                        ColorRGBA {
                            r: col.r,
                            g: col.g,
                            b: col.b,
                            a: 1.0,
                        },
                        ColorType::Gen,
                    );
                }
            }
            // Level (`cxx:308-332`).
            if self.layer_mode {
                let def_level = info.subordinate_status(id).unwrap_or(0);
                if def_level == 1 || def_level == 2 {
                    if let Some(level) = info.level_number(id) {
                        let layer_l = layer_tool.add_layer(doc, &level.to_string());
                        layer_tool.set_layer(doc, lab, layer_l);
                    }
                }
            }
            // Name (`cxx:344-354`).
            if self.name_mode && info.has_name(id) {
                if let Some(n) = info.name_value(id) {
                    let trimmed = n.trim();
                    if !trimmed.is_empty() {
                        doc.set_name(lab, trimmed);
                    }
                }
            }
        }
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
