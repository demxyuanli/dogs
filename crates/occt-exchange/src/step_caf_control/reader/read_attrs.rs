//! Attribute read passes called from `Transfer`
//! (`STEPCAFControl_Reader.cxx` ReadColors / ReadNames / ReadLayers / ...).
//!
//! Geometry + presentation for the BRep path already live in
//! `crate::step::read_colors` / `read_step`. Here the CAF Transfer applies
//! those results onto `XCAFDoc` tools. Entity walks without a live
//! TransientProcess binder use [`crate::step::AttrScan`] tables; item->label
//! resolution that needs TransferBRep remains UNPORTED where cited.
//!
//! GDT lives in [`super::gdt`].

use occt_core::quantity::ColorRGBA;

use crate::model::BRepModel;
use crate::step::AttrScan;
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
            let lab = s_tool.search(doc, &ms.shape, true, true, true).or_else(|| {
                doc.labels.iter().enumerate().find_map(|(i, label)| {
                    (label.shape.is_some()
                        && !s_tool.is_reference(doc, i)
                        && doc.name(i) == Some(ms.name.as_str()))
                    .then_some(i)
                })
            });
            let Some(lab) = lab else {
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
                        let style_lab = if s_tool.is_component(doc, sub_lab) {
                            s_tool.get_all_component_shuo(doc, sub_lab).into_iter().next().unwrap_or(sub_lab)
                        } else {
                            sub_lab
                        };
                        if style.is_set_color_surf() {
                            color_tool.set_color_value(
                                doc,
                                style_lab,
                                style.color_surf_rgba(),
                                ColorType::Surf,
                            );
                        }
                        if style.is_set_color_curv() {
                            let color = style.color_curv();
                            color_tool.set_color_value(
                                doc,
                                style_lab,
                                ColorRGBA { r: color.r, g: color.g, b: color.b, a: 1.0 },
                                ColorType::Curv,
                            );
                        }
                        if !style.is_visible() {
                            color_tool.set_visibility(doc, s_tool, style_lab, false);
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

    fn attr_scan(&self) -> &AttrScan {
        self.attr_scan_cache.get_or_init(|| match &self.content {
            Some(c) => AttrScan::from_content(c).unwrap_or_default(),
            None => AttrScan::default(),
        })
    }

    /// `ReadColors` (`cxx:1485-1547`).
    ///
    /// Entity walk over StyledItem / PresentationStyleAssignment needs
    /// XSControl_WorkSession + TransientProcess binders
    /// (STEPCAFControl_Reader.cxx:1485-1547). BRepModel styles applied in
    /// [`Self::apply_model_attrs`]. Scan detects style entity presence.
    pub fn read_colors(&self, doc: &mut XcafDocument) -> bool {
        let _ = ColorTool::set(doc, doc.root);
        let scan = self.attr_scan();
        // Control flow: OCCT loads Styles then walks root/leaf StyledItems
        // (`cxx:1489-1541`). Without TP binders, presence-only gate.
        let _has = scan.has_styled_item || scan.has_colour_rgb;
        let _ = _has;
        // UNPORTED: SetStyle WS entity walk
        // (STEPCAFControl_Reader.cxx:1223-1447, :1485-1547).
        true
    }

    /// `ReadNames` (`cxx:1643-1805`).
    ///
    /// Scans PRODUCT / NAUO name fields (`cxx:1670-1800`). Applying onto
    /// assembly instance labels needs FindInstance + TP (`cxx:1715-1722`) —
    /// UNPORTED. Product names already reach labels via apply_model_attrs.
    pub fn read_names(&self, doc: &mut XcafDocument) -> bool {
        let scan = self.attr_scan();
        // Seed document root with first PRODUCT name when unnamed (`cxx:1741+`).
        if let Some(first) = scan.names.iter().find(|n| n.type_name.eq_ignore_ascii_case("PRODUCT"))
        {
            if doc.name(doc.root).is_none() {
                doc.set_name(doc.root, first.name.clone());
            }
        }
        let _ = scan.names.len();
        // UNPORTED: PD/NAUO FindInstance label bind
        // (STEPCAFControl_Reader.cxx:1715-1800).
        true
    }

    /// `ReadValProps` (`cxx:1810-2006`).
    pub fn read_val_props(&self, _doc: &mut XcafDocument) -> bool {
        let scan = self.attr_scan();
        // Control flow: iterate PropertyDefinition Area/Volume/Centroid
        // (`cxx:1810-2006`). Values need MeasureWithUnit + shape binder.
        let _ = scan.val_prop_ids.len();
        // UNPORTED: Area/Volume/Centroid PropertyDefinition -> XCAF attrs
        // (STEPCAFControl_Reader.cxx:1810-2006).
        true
    }

    /// `ReadLayers` (`cxx:2011-2101`).
    ///
    /// Creates layer labels and binds resolvable `AssignedItems` to shape
    /// labels (`cxx:2046-2092`). Items with no geometry binder remain
    /// represented by the layer label but cannot be attached to a shape.
    pub fn read_layers(&self, doc: &mut XcafDocument) -> bool {
        let layer_tool = LayerTool::set(doc, doc.root);
        let scan = self.attr_scan();
        for layer in &scan.layers {
            if layer.name.is_empty() {
                continue;
            }
            let layer_l = layer_tool.add_layer(doc, &layer.name);
            for item_id in &layer.assigned_items {
                if let Some(&shape_l) = self.entity_labels.get(item_id) {
                    layer_tool.set_layer(doc, shape_l, layer_l);
                }
            }
        }
        true
    }

    /// `ReadSHUOs` (`cxx:2222-`).
    pub fn read_shuos(&self, doc: &mut XcafDocument) -> bool {
        let scan = self.attr_scan();
        let mut s_tool = ShapeTool::set(doc, doc.root);
        for shuo in &scan.shuos {
            let (Some(upper_id), Some(next_id)) = (shuo.upper_usage, shuo.next_usage) else {
                continue;
            };
            let (Some(&upper), Some(&next)) = (
                self.entity_labels.get(&upper_id),
                self.entity_labels.get(&next_id),
            ) else {
                continue;
            };
            if upper != next {
                // `ReadSHUOs` resolves the upper/next NAUO binders and
                // `XCAFDoc_ShapeTool::SetSHUO` creates the component chain.
                let _ = s_tool.set_shuo(doc, &[upper, next]);
            }
        }
        true
    }

    /// `ReadMaterials` (`cxx:5596-5895`).
    pub fn read_materials(&self, doc: &mut XcafDocument) -> bool {
        let mat_tool = MaterialTool::set(doc, doc.root);
        let scan = self.attr_scan();
        for m in &scan.materials {
            if m.name.is_empty() {
                continue;
            }
            let mat_l = mat_tool.add_material(
                doc,
                &m.name,
                m.description.as_deref().unwrap_or(""),
                m.density,
                m.dens_name.as_deref().unwrap_or(""),
                m.dens_val_type.as_deref().unwrap_or(""),
            );
            if let Some(shape_l) = m.target_definition
                .and_then(|pd| self.entity_labels.get(&pd).copied())
            {
                mat_tool.set_material(doc, shape_l, mat_l);
            }
        }
        true
    }

    /// `ReadViews` (`cxx:5900-6070`).
    pub fn read_views(&self, doc: &mut XcafDocument) -> bool {
        let _ = ViewTool::set(doc, doc.root);
        let scan = self.attr_scan();
        // Control flow: camera / draughting model (`cxx:5900-6070`).
        let _ = scan.views.len();
        // UNPORTED: camera / draughting model view walk
        // (STEPCAFControl_Reader.cxx:5900-6070).
        true
    }

    /// `ReadMetadata` (`cxx:6861-`).
    pub fn read_metadata(&self, _doc: &mut XcafDocument) -> bool {
        let scan = self.attr_scan();
        // Control flow: PropertyDefinition -> TDataStd_NamedData
        // (`cxx:6861-6900`). NamedData attr storage needs tdata_std bridge.
        let _ = scan.metadata.len();
        // UNPORTED: TDataStd_NamedData fill from PropertyDefinition
        // (STEPCAFControl_Reader.cxx:6861-6900).
        true
    }

    /// `ReadProductMetadata` (`cxx:6905-`).
    pub fn read_product_metadata(&self, _doc: &mut XcafDocument) -> bool {
        let scan = self.attr_scan();
        let _ = scan.metadata.len();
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
