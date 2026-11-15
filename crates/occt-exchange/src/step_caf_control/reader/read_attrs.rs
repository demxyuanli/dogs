//! Attribute read passes called from `Transfer`
//! (`STEPCAFControl_Reader.cxx` ReadColors / ReadNames / ReadLayers / ...).
//!
//! Geometry + presentation for the BRep path already live in
//! `crate::step::read_colors` / `read_step`. Here the CAF Transfer applies
//! those results onto `XCAFDoc` tools, and marks entity-walk arms that need a
//! live STEP `XSControl_WorkSession` + `TransientProcess` as UNPORTED.
//!
//! GDT lives in [`super::gdt`].

use occt_core::quantity::ColorRGBA;

use crate::model::BRepModel;
use crate::xcaf_doc::{
    ColorTool, ColorType, DocumentTool, LayerTool, MaterialTool, ShapeTool, ViewTool, XcafDocument,
};

use super::CafReader;

impl CafReader {
    /// Bridge: apply `BRepModel` name/color/layer onto XCAF labels after AddShape.
    ///
    /// Full `ReadColors` (`cxx:1485-1547`) entity iteration is already ported for
    /// `BRepModel` in `crate::step::read_colors`. The WS+TP label search path
    /// (`SetStyle` `cxx:1223-1447`) is reused there; this arm only copies the
    /// finished model styles onto `ColorTool` / names / layers.
    pub(super) fn apply_model_attrs(
        &self,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        model: &BRepModel,
    ) {
        let color_tool = ColorTool::set(doc, doc.root);
        let layer_tool = LayerTool::set(doc, doc.root);

        for ms in &model.shapes {
            let Some(lab) = s_tool.search(doc, &ms.shape, true, true, true) else {
                continue;
            };
            if self.name_mode && !ms.name.is_empty() {
                doc.set_name(lab, ms.name.clone());
            }
            if self.color_mode {
                if let Some(c) = ms.color {
                    color_tool.set_color_value(
                        doc,
                        lab,
                        ColorRGBA {
                            r: c.r,
                            g: c.g,
                            b: c.b,
                            a: 1.0,
                        },
                        ColorType::Surf,
                    );
                }
                for (sub, style) in &ms.style_settings {
                    if let Some(sub_lab) = s_tool.search(doc, sub, true, true, true) {
                        if style.is_set_color_surf() {
                            color_tool.set_color_value(
                                doc,
                                sub_lab,
                                style.color_surf_rgba(),
                                ColorType::Surf,
                            );
                        }
                        if !style.is_visible() {
                            color_tool.set_visibility(doc, s_tool, sub_lab, false);
                        }
                    }
                }
            }
            if self.layer_mode && !ms.layer.is_empty() {
                let layer_l = layer_tool.add_layer(doc, &ms.layer);
                layer_tool.set_layer(doc, lab, layer_l);
            }
        }
    }

    /// `ReadColors` (`cxx:1485-1547`).
    ///
    /// Entity walk over StyledItem / PresentationStyleAssignment needs
    /// XSControl_WorkSession + TransientProcess binders
    /// (STEPCAFControl_Reader.cxx:1485-1547). BRepModel styles applied in
    /// [`Self::apply_model_attrs`]; optional content scan only detects style
    /// entity presence.
    pub fn read_colors(&self, doc: &mut XcafDocument) -> bool {
        let _ = ColorTool::set(doc, doc.root);
        if let Some(content) = &self.content {
            let _has_styles = content_has_type(content, "STYLED_ITEM")
                || content_has_type(content, "PRESENTATION_STYLE_ASSIGNMENT")
                || content_has_type(content, "COLOUR_RGB");
            let _ = _has_styles;
            // UNPORTED: SetStyle WS entity walk
            // (STEPCAFControl_Reader.cxx:1223-1447, :1485-1547).
        }
        true
    }

    /// `ReadNames` (`cxx:1643-1805`).
    pub fn read_names(&self, _doc: &mut XcafDocument) -> bool {
        if let Some(content) = &self.content {
            let _has = content_has_type(content, "PRODUCT")
                || content_has_type(content, "NEXT_ASSEMBLY_USAGE_OCCURRENCE")
                || content_has_type(content, "SHAPE_REPRESENTATION");
            let _ = _has;
            // UNPORTED: PD/NAUO/ShapeRepresentation name walk
            // (STEPCAFControl_Reader.cxx:1643-1805).
        }
        true
    }

    /// `ReadValProps` (`cxx:1810-2006`).
    pub fn read_val_props(&self, _doc: &mut XcafDocument) -> bool {
        if let Some(content) = &self.content {
            let _has = content_has_type(content, "PROPERTY_DEFINITION")
                || content_has_type(content, "MEASURE_REPRESENTATION_ITEM");
            let _ = _has;
            // UNPORTED: Area/Volume/Centroid PropertyDefinition chain
            // (STEPCAFControl_Reader.cxx:1810-2006).
        }
        true
    }

    /// `ReadLayers` (`cxx:2011-2101`).
    pub fn read_layers(&self, doc: &mut XcafDocument) -> bool {
        let _ = LayerTool::set(doc, doc.root);
        if let Some(content) = &self.content {
            let _has = content_has_type(content, "PRESENTATION_LAYER_ASSIGNMENT");
            let _ = _has;
            // UNPORTED: PresentationLayerAssignment walk
            // (STEPCAFControl_Reader.cxx:2011-2101).
        }
        true
    }

    /// `ReadSHUOs` (`cxx:2222-`).
    pub fn read_shuos(&self, _doc: &mut XcafDocument) -> bool {
        // UNPORTED: SpecifiedHigherUsageOccurrence + ShapeTool SHUO graph
        // (STEPCAFControl_Reader.cxx:2222+).
        true
    }

    /// `ReadMaterials` (`cxx:5596-5895`).
    pub fn read_materials(&self, doc: &mut XcafDocument) -> bool {
        let _ = MaterialTool::set(doc, doc.root);
        if let Some(content) = &self.content {
            let _has = content_has_type(content, "MATERIAL_DESIGNATION")
                || content_has_type(content, "PROPERTY_DEFINITION_REPRESENTATION");
            let _ = _has;
            // UNPORTED: ProductDefinitionShape material property chain
            // (STEPCAFControl_Reader.cxx:5596-5895).
        }
        true
    }

    /// `ReadViews` (`cxx:5900-6070`).
    pub fn read_views(&self, doc: &mut XcafDocument) -> bool {
        let _ = ViewTool::set(doc, doc.root);
        if let Some(content) = &self.content {
            let _has = content_has_type(content, "CAMERA_MODEL_D3")
                || content_has_type(content, "DRAUGHTING_MODEL");
            let _ = _has;
            // UNPORTED: camera / draughting model view walk
            // (STEPCAFControl_Reader.cxx:5900-6070).
        }
        true
    }

    /// `ReadMetadata` (`cxx:6861-`).
    pub fn read_metadata(&self, _doc: &mut XcafDocument) -> bool {
        // UNPORTED: TDataStd_NamedData fill from PropertyDefinition
        // (STEPCAFControl_Reader.cxx:6861-6900).
        true
    }

    /// `ReadProductMetadata` (`cxx:6905-`).
    pub fn read_product_metadata(&self, _doc: &mut XcafDocument) -> bool {
        // UNPORTED: ReadProductMetadata (STEPCAFControl_Reader.cxx:6905-6960).
        true
    }

    /// `prepareUnits` (`cxx:506-522`).
    pub fn prepare_units(&self, doc: &mut XcafDocument, cascade_unit_mm: f64) {
        if DocumentTool::get_length_unit(doc).is_none() {
            // SetLengthUnit stores meters; cascade unit is millimetres.
            DocumentTool::set_length_unit(doc, cascade_unit_mm / 1000.0, "mm");
        }
    }
}

fn content_has_type(content: &str, type_name: &str) -> bool {
    let needle = format!("={type_name}(");
    let upper = content.to_ascii_uppercase();
    upper.contains(&needle.to_ascii_uppercase())
}
