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
use crate::step::dim_tol::parse_util::{opt_ref, ref_or_list, req_str, type_upper};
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
    ///
    /// `STEPConstruct_ValidationProps::LoadProps` keeps only
    /// `PROPERTY_DEFINITION_REPRESENTATION` whose `PropertyDefinition` name is
    /// "geometric validation property" (`STEPConstruct_ValidationProps.cxx:536-551`
    /// compares after `_` -> space normalisation). The target entity then
    /// resolves through the `ProductDefinitionShape` / NAUO arm (`cxx:1852-1895`)
    /// or the `ShapeAspect` -> `ShapeDefinitionRepresentation` arm
    /// (`cxx:1899-1975`), and every representation item is decoded by
    /// `GetPropReal` / `GetPropPnt` (`cxx:1980-2005`).
    pub fn read_val_props(&self, doc: &mut XcafDocument) -> bool {
        use crate::step::{data_section, parse_records, reverse_refs, ValidationProps};

        let Some(content) = &self.content else {
            return false;
        };
        let data = data_section(content).unwrap_or(content.as_str());
        let Ok(records) = parse_records(data) else {
            return false;
        };
        let sharings = reverse_refs(&records);
        // `StepData_Factors::CascadeUnit()` is millimetres in this port.
        let local_length = 1.0;
        let mut loaded = 0usize;

        for rec in records.values() {
            if !type_upper(&rec.type_name).contains("PROPERTY_DEFINITION_REPRESENTATION") {
                continue;
            }
            let (Some(pd), Some(rep)) = (
                opt_ref(rec.args.first().map(String::as_str)),
                opt_ref(rec.args.get(1).map(String::as_str)),
            ) else {
                continue;
            };
            // LoadProps name filter (`STEPConstruct_ValidationProps.cxx:536-551`).
            let Some(pd_args) = prop_definition_args(&records, pd) else {
                continue;
            };
            let name = req_str(pd_args.first().map(String::as_str));
            if !name.is_empty()
                && name.replace('_', " ").to_ascii_lowercase() != "geometric validation property"
            {
                continue;
            }
            let Some(target) = opt_ref(pd_args.get(2).map(String::as_str)) else {
                continue;
            };
            let Some(lab) = self.resolve_val_prop_label(&records, &sharings, target) else {
                continue;
            };
            loaded += 1;

            let Some(rep_rec) = records.get(&rep) else {
                continue;
            };
            let context = opt_ref(rep_rec.args.get(2).map(String::as_str));
            for item in ref_or_list(rep_rec.args.get(1).map(String::as_str)) {
                if let Some((val, is_area)) =
                    ValidationProps::get_prop_real_item(&records, item, local_length)
                {
                    if is_area {
                        crate::xcaf_doc::attrs::area::set(doc, lab, val);
                    } else {
                        crate::xcaf_doc::attrs::volume::set(doc, lab, val);
                    }
                    continue;
                }
                // `GetPropPnt` (`STEPConstruct_ValidationProps.cxx:765-819`).
                let Some((x, y, z)) = cartesian_point_coords(&records, item) else {
                    continue;
                };
                if let Some(p) = ValidationProps::get_prop_pnt_item(
                    &records,
                    x,
                    y,
                    z,
                    context,
                    local_length,
                ) {
                    crate::xcaf_doc::attrs::centroid::set(
                        doc,
                        lab,
                        occt_core::gp::GpPnt::new(p.0, p.1, p.2),
                    );
                }
            }
        }
        // `cxx:1829-1834` returns false when the model carries no validation props.
        loaded > 0
    }

    /// Label for a validation-property target (`cxx:1852-1975`).
    fn resolve_val_prop_label(
        &self,
        records: &std::collections::HashMap<usize, crate::step::Record>,
        sharings: &std::collections::HashMap<usize, Vec<usize>>,
        target: usize,
    ) -> Option<usize> {
        let empty: &[usize] = &[];
        let target_ty = records
            .get(&target)
            .map(|r| type_upper(&r.type_name))
            .unwrap_or_default();
        let refs = sharings.get(&target).map(Vec::as_slice).unwrap_or(empty);

        if target_ty.contains("PRODUCT_DEFINITION_SHAPE") {
            // Instance arm: the PDS is shared by a NAUO (`cxx:1857-1878`).
            for &s in refs {
                let u = records
                    .get(&s)
                    .map(|r| type_upper(&r.type_name))
                    .unwrap_or_default();
                if u.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE")
                    || u.contains("SPECIFIED_HIGHER_USAGE_OCCURRENCE")
                {
                    if let Some(&lab) = self.entity_labels.get(&s) {
                        return Some(lab);
                    }
                }
            }
            // Product arm: `GetLabelFromPD` (`cxx:1879-1894`).
            for &s in refs {
                let u = records
                    .get(&s)
                    .map(|r| type_upper(&r.type_name))
                    .unwrap_or_default();
                if u.contains("PRODUCT_DEFINITION")
                    && !u.contains("PRODUCT_DEFINITION_SHAPE")
                    && !u.contains("PRODUCT_DEFINITION_FORMATION")
                    && !u.contains("PRODUCT_DEFINITION_CONTEXT")
                {
                    if let Some(&lab) = self.entity_labels.get(&s) {
                        return Some(lab);
                    }
                }
            }
            return self.entity_labels.get(&target).copied();
        }

        if target_ty.contains("SHAPE_ASPECT") {
            // ShapeAspect -> PropertyDefinition -> SDR -> representation items
            // (`cxx:1899-1975`).
            for &prop_d in refs {
                let pu = records
                    .get(&prop_d)
                    .map(|r| type_upper(&r.type_name))
                    .unwrap_or_default();
                if !pu.contains("PROPERTY_DEFINITION") {
                    continue;
                }
                for &sdr in sharings.get(&prop_d).map(Vec::as_slice).unwrap_or(empty) {
                    if !records
                        .get(&sdr)
                        .map(|r| type_upper(&r.type_name).contains("SHAPE_DEFINITION_REPRESENTATION"))
                        .unwrap_or(false)
                    {
                        continue;
                    }
                    let Some(sr) = records
                        .get(&sdr)
                        .and_then(|r| opt_ref(r.args.get(1).map(String::as_str)))
                    else {
                        continue;
                    };
                    let Some(sr_rec) = records.get(&sr) else {
                        continue;
                    };
                    for item in ref_or_list(sr_rec.args.get(1).map(String::as_str)) {
                        if let Some(&lab) = self.entity_labels.get(&item) {
                            return Some(lab);
                        }
                    }
                    if let Some(&lab) = self.entity_labels.get(&sr) {
                        return Some(lab);
                    }
                }
            }
        }
        None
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

    /// `ReadMetadata` (`cxx:6861-6900`).
    ///
    /// Three-stage graph walk:
    /// - `collectPropertyDefinitions` (`cxx:6635-6661`): from a `GENERAL_PROPERTY`
    ///   through `Sharings` to its `GENERAL_PROPERTY_ASSOCIATION::PropertyDefinition`.
    /// - `collectRelatedPropertyDefinitions` (`cxx:6701-6725`): the property plus
    ///   every `PROPERTY_DEFINITION_RELATIONSHIP::RelatedPropertyDefinition`.
    /// - `collectShapeLabels` (`cxx:6665-6696`) via `collectBinders`
    ///   (`cxx:6744-6857`), then `fillAttributes` (`cxx:7000-7190`).
    ///
    /// `TransferBRep::ShapeResult` binder lookups are replaced by the entity ->
    /// label table built in `bind_labels.rs`.
    pub fn read_metadata(&self, doc: &mut XcafDocument) -> bool {
        use crate::step::{data_section, parse_records, reverse_refs};

        let Some(content) = &self.content else {
            return false;
        };
        let data = data_section(content).unwrap_or(content.as_str());
        let Ok(records) = parse_records(data) else {
            return false;
        };
        let sharings = reverse_refs(&records);
        let local_length = 1.0;

        for (&id, rec) in &records {
            let ty = type_upper(&rec.type_name);
            if !ty.contains("GENERAL_PROPERTY") || ty.contains("ASSOCIATION") {
                continue;
            }
            // `collectPropertyDefinitions` (`cxx:6645-6660`).
            let mut prop_defs: Vec<usize> = Vec::new();
            for &r in sharings.get(&id).map(Vec::as_slice).unwrap_or(&[]) {
                let Some(assoc) = records.get(&r) else { continue };
                if !type_upper(&assoc.type_name).contains("GENERAL_PROPERTY_ASSOCIATION") {
                    continue;
                }
                // `GeneralPropertyAssociation::PropertyDefinition()` is arg 3
                // (`RWStepBasic_RWGeneralPropertyAssociation.cxx:79`).
                if let Some(pd) = opt_ref(assoc.args.get(3).map(String::as_str)) {
                    prop_defs.push(pd);
                }
            }
            for pd in prop_defs {
                // `collectRelatedPropertyDefinitions` (`cxx:6701-6725`).
                let mut grouped = vec![pd];
                for &r in sharings.get(&pd).map(Vec::as_slice).unwrap_or(&[]) {
                    let Some(rel) = records.get(&r) else { continue };
                    if !type_upper(&rel.type_name).contains("PROPERTY_DEFINITION_RELATIONSHIP") {
                        continue;
                    }
                    if let Some(target) = opt_ref(rel.args.get(2).map(String::as_str)) {
                        grouped.push(target);
                    }
                }
                // `collectShapeLabels` (`cxx:6665-6696`).
                let binders = collect_binders(&records, &sharings, pd);
                let mut labels: Vec<usize> = Vec::new();
                for ent in binders {
                    if let Some(&lab) = self.entity_labels.get(&ent) {
                        if !labels.contains(&lab) {
                            labels.push(lab);
                        }
                    }
                }
                for lab in labels {
                    let Some(l) = doc.get_mut(lab) else { continue };
                    for &prop in &grouped {
                        fill_named_data_attributes(
                            &records,
                            &sharings,
                            prop,
                            local_length,
                            &mut l.named_data,
                        );
                    }
                    l.alive = true;
                }
            }
        }
        true
    }

    /// `ReadProductMetadata` (`cxx:6905-6962`).
    ///
    /// Walks `PRODUCT_DEFINITION` -> `PRODUCT_DEFINITION_FORMATION::OfProduct`
    /// -> `PRODUCT` (`getProductFromProductDefinition` `cxx:6620-6630`) and
    /// stores the id / name / description strings on the shape label's
    /// `TDataStd_NamedData`.
    pub fn read_product_metadata(&self, doc: &mut XcafDocument) -> bool {
        use crate::step::{data_section, parse_records};

        let Some(content) = &self.content else {
            return false;
        };
        let data = data_section(content).unwrap_or(content.as_str());
        let Ok(records) = parse_records(data) else {
            return false;
        };
        for (&id, rec) in &records {
            if !rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION") {
                continue;
            }
            let Some(&lab) = self.entity_labels.get(&id) else {
                continue;
            };
            let Some(pdf) = opt_ref(rec.args.get(2).map(String::as_str)) else {
                continue;
            };
            let Some(product) = records
                .get(&pdf)
                .and_then(|r| opt_ref(r.args.get(2).map(String::as_str)))
            else {
                continue;
            };
            let Some(prec) = records.get(&product) else {
                continue;
            };
            let product_id = req_str(prec.args.first().map(String::as_str));
            let product_name = req_str(prec.args.get(1).map(String::as_str));
            let product_desc = req_str(prec.args.get(2).map(String::as_str));
            let pd_desc = req_str(rec.args.get(1).map(String::as_str));
            let Some(l) = doc.get_mut(lab) else {
                continue;
            };
            if !product_id.is_empty() {
                l.named_data.set_string("ProductID", &product_id);
            }
            if !product_name.is_empty() {
                l.named_data.set_string("ProductName", &product_name);
            }
            if !product_desc.is_empty() {
                l.named_data.set_string("Description", &product_desc);
            }
            if !pd_desc.is_empty() {
                l.named_data.set_string("ProductDefinition", &pd_desc);
            }
            l.alive = true;
        }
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

/// `collectBinders` (`STEPCAFControl_Reader.cxx:6744-6857`).
///
/// Returns the entity ids whose binders OCCT would collect, in the same order.
/// OCCT resolves each through `TransientProcess::Find`; the port returns the
/// entity ids and the caller maps them with `entity_labels`.
fn collect_binders(
    records: &std::collections::HashMap<usize, crate::step::Record>,
    sharings: &std::collections::HashMap<usize, Vec<usize>>,
    source: usize,
) -> Vec<usize> {
    let empty: &[usize] = &[];
    let mut out = Vec::new();
    // `Graph().Shareds(theSource)` — entities the property definition points at.
    let shareds = records
        .get(&source)
        .map(|r| crate::step::dim_tol::parse_util::collect_refs_in_args(&r.args))
        .unwrap_or_default();
    for item in shareds {
        let Some(rec) = records.get(&item) else { continue };
        let ty = type_upper(&rec.type_name);

        // `StepBasic_ProductDefinition` arm (`cxx:6752-6764`).
        if ty.contains("PRODUCT_DEFINITION")
            && !ty.contains("PRODUCT_DEFINITION_SHAPE")
            && !ty.contains("PRODUCT_DEFINITION_FORMATION")
            && !ty.contains("PRODUCT_DEFINITION_CONTEXT")
            && !ty.contains("PRODUCT_DEFINITION_REPRESENTATION")
        {
            out.push(item);
            continue;
        }
        // `StepRepr_ProductDefinitionShape` arm (`cxx:6767-6778`): the binder is
        // on `Definition().ProductDefinition()`.
        if ty.contains("PRODUCT_DEFINITION_SHAPE") {
            if let Some(pd) = opt_ref(rec.args.get(2).map(String::as_str)) {
                out.push(pd);
            }
            continue;
        }
        // `StepRepr_NextAssemblyUsageOccurrence` arm (`cxx:6781-6791`).
        if ty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE")
            || ty.contains("HIGHER_USAGE_OCCURRENCE")
        {
            out.push(item);
            continue;
        }
        // `StepRepr_ShapeAspect` arm (`cxx:6794-6854`).
        if ty.contains("SHAPE_ASPECT") {
            for &r in sharings.get(&item).map(Vec::as_slice).unwrap_or(empty) {
                let Some(s) = records.get(&r) else { continue };
                let su = type_upper(&s.type_name);
                // `DraughtingModelItemAssociation` breaks out of the loop.
                if su.contains("DRAUGHTING_MODEL_ITEM_ASSOCIATION") {
                    break;
                }
                // `ItemIdentifiedRepresentationUsage::IdentifiedItem` (`cxx:6808-6826`).
                if su.contains("ITEM_IDENTIFIED_REPRESENTATION_USAGE") {
                    out.extend(crate::step::dim_tol::parse_util::ref_or_list(
                        s.args.first().map(String::as_str),
                    ));
                    continue;
                }
                // `PropertyDefinition` -> its SDR representation items
                // (`cxx:6829-6844`).
                if su.contains("PROPERTY_DEFINITION") && !su.contains("REPRESENTATION") {
                    for &r2 in sharings.get(&r).map(Vec::as_slice).unwrap_or(empty) {
                        let Some(sdr) = records.get(&r2) else { continue };
                        if !type_upper(&sdr.type_name).contains("SHAPE_DEFINITION_REPRESENTATION") {
                            continue;
                        }
                        out.extend(find_repr_items(records, sdr));
                    }
                    continue;
                }
                // `ShapeDefinitionRepresentation` arm (`cxx:6847-6852`).
                if su.contains("SHAPE_DEFINITION_REPRESENTATION") {
                    out.extend(find_repr_items(records, s));
                }
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// `findReprItems` (`STEPCAFControl_Reader.cxx:6965-6996`): the used
/// representation's items.
fn find_repr_items(
    records: &std::collections::HashMap<usize, crate::step::Record>,
    sdr: &crate::step::Record,
) -> Vec<usize> {
    let Some(rep) = sdr
        .args
        .get(1)
        .and_then(|a| opt_ref(Some(a.as_str())))
    else {
        return Vec::new();
    };
    let Some(rrec) = records.get(&rep) else {
        return Vec::new();
    };
    crate::step::dim_tol::parse_util::ref_or_list(rrec.args.get(1).map(String::as_str))
}

/// `fillAttributes` (`STEPCAFControl_Reader.cxx:7000-7190`).
///
/// Walks `Sharings(PropertyDefinition)` -> `PROPERTY_DEFINITION_REPRESENTATION`
/// -> `REPRESENTATION` items and decodes the three item kinds OCCT handles.
fn fill_named_data_attributes(
    records: &std::collections::HashMap<usize, crate::step::Record>,
    sharings: &std::collections::HashMap<usize, Vec<usize>>,
    prop_def: usize,
    local_length: f64,
    attr: &mut crate::xcaf_doc::attrs::named_data::NamedData,
) {
    let Some(pd_rec) = records.get(&prop_def) else {
        return;
    };
    // `thePropDef->Name().IsNull()` gate (`cxx:7006-7010`).
    let name = req_str(pd_rec.args.first().map(String::as_str));
    if name.is_empty() {
        return;
    }
    let empty: &[usize] = &[];
    for &r in sharings.get(&prop_def).map(Vec::as_slice).unwrap_or(empty) {
        let Some(pdr) = records.get(&r) else { continue };
        if !type_upper(&pdr.type_name).contains("PROPERTY_DEFINITION_REPRESENTATION") {
            continue;
        }
        let Some(used) = pdr.args.get(1).and_then(|a| opt_ref(Some(a.as_str()))) else {
            continue;
        };
        let Some(rep) = records.get(&used) else { continue };
        for item in crate::step::dim_tol::parse_util::ref_or_list(rep.args.get(1).map(String::as_str)) {
            let Some(irec) = records.get(&item) else { continue };
            let ity = type_upper(&irec.type_name);
            // `DescriptiveRepresentationItem` -> SetString (`cxx:7045-7057`).
            if ity.contains("DESCRIPTIVE_REPRESENTATION_ITEM") {
                let desc = req_str(irec.args.get(1).map(String::as_str));
                attr.set_string(&name, &desc);
                continue;
            }
            // `MeasureRepresentationItem` -> SetReal with unit scaling
            // (`cxx:7058-7170`).
            if ity.contains("MEASURE_REPRESENTATION_ITEM") {
                if let Some((raw, val_type, unit)) = measure_value_and_unit(irec) {
                    let scale = metadata_measure_scale(records, unit, &val_type, local_length);
                    attr.set_real(&name, raw * scale);
                }
                continue;
            }
            // `ValueRepresentationItem` -> SetInteger / SetReal
            // (`cxx:7173-7186`).
            if ity.contains("VALUE_REPRESENTATION_ITEM") {
                if let Some(arg) = irec.args.get(1).map(|a| a.trim().to_string()) {
                    if let Ok(i) = arg.parse::<i64>() {
                        attr.set_integer(&name, i);
                    } else if let Ok(f) = arg.parse::<f64>() {
                        attr.set_real(&name, f);
                    }
                }
            }
        }
    }
}

/// `MeasureWithUnit` value / value-component name / unit ref for `fillAttributes`.
fn measure_value_and_unit(
    item: &crate::step::Record,
) -> Option<(f64, String, Option<usize>)> {
    for a in &item.args {
        if let Some(open) = a.find('(') {
            if let Some(close) = a.rfind(')') {
                if let Ok(v) = a[open + 1..close].trim().parse::<f64>() {
                    let val_type = a[..open].trim().trim_matches('\'').to_string();
                    let unit = item
                        .args
                        .iter()
                        .skip(1)
                        .find_map(|x| opt_ref(Some(x.as_str())));
                    return Some((v, val_type, unit));
                }
            }
        }
    }
    None
}

/// `fillAttributes` measure unit scaling (`cxx:7067-7167`).
fn metadata_measure_scale(
    records: &std::collections::HashMap<usize, crate::step::Record>,
    unit: Option<usize>,
    val_type: &str,
    local_length: f64,
) -> f64 {
    use crate::step::UnitContext;

    let Some(unit_id) = unit else { return 1.0 };
    let Some(urec) = records.get(&unit_id) else { return 1.0 };
    let uty = type_upper(&urec.type_name);
    let is_derived = uty.contains("DERIVED_UNIT")
        || urec
            .members
            .iter()
            .any(|(t, _)| type_upper(t).contains("DERIVED_UNIT"));

    if is_derived {
        // `aParam` per element (`cxx:7076-7131`).
        let mut param = 1.0f64;
        for (nu, exp) in crate::step::derived_unit_elements(records, urec) {
            let Some(nrec) = records.get(&nu) else { continue };
            let nty = type_upper(&nrec.type_name);
            let members = &nrec.members;
            let is_length = nty.contains("LENGTH_UNIT")
                || members.iter().any(|(t, _)| type_upper(t) == "LENGTH_UNIT");
            let is_mass = nty.contains("MASS_UNIT")
                || members.iter().any(|(t, _)| type_upper(t) == "MASS_UNIT");
            if is_length {
                if val_type == "VOLUME_MEASURE" {
                    param = local_length.powf(exp);
                } else {
                    param /= local_length.powf(exp);
                }
            } else if is_mass {
                if let Some(fact) = mass_conversion_factor(records, nrec) {
                    param *= fact;
                }
            } else {
                let mut ctx = UnitContext::default();
                let _ = ctx.compute_factors_named_unit(records, nu, local_length);
                if ctx.has_area() {
                    param = ctx.area_factor();
                }
                if ctx.has_length() {
                    param *= ctx.length_factor().powf(exp);
                }
            }
        }
        param
    } else {
        let nty = type_upper(&urec.type_name);
        let is_mass = nty.contains("MASS_UNIT")
            || urec
                .members
                .iter()
                .any(|(t, _)| type_upper(t) == "MASS_UNIT");
        if is_mass {
            return mass_conversion_factor(records, urec).unwrap_or(1.0);
        }
        let mut ctx = UnitContext::default();
        let _ = ctx.compute_factors_named_unit(records, unit_id, local_length);
        let mut param = 1.0;
        if ctx.has_area() {
            param = ctx.area_factor();
        }
        if ctx.has_volume() {
            param = ctx.volume_factor();
        }
        if ctx.has_length() {
            param = ctx.length_factor();
        }
        param
    }
}

/// `GetMassConversionFactor` (`STEPCAFControl_Reader.cxx:2369-2396`).
fn mass_conversion_factor(
    records: &std::collections::HashMap<usize, crate::step::Record>,
    unit: &crate::step::Record,
) -> Option<f64> {
    // `ConversionBasedUnitAndMassUnit::ConversionFactor()` (second CONVERSION_BASED_UNIT arg).
    let conv = unit
        .members
        .iter()
        .find(|(t, _)| type_upper(t) == "CONVERSION_BASED_UNIT")
        .and_then(|(_, args)| args.get(1))
        .and_then(|a| opt_ref(Some(a.as_str())))?;
    let conv_rec = records.get(&conv)?;
    let value: f64 = conv_rec
        .args
        .first()
        .and_then(|a| {
            let open = a.find('(')?;
            let close = a.rfind(')')?;
            a[open + 1..close].trim().parse().ok()
        })
        .unwrap_or(1.0);
    let mut fact = value;
    // `SU->Name() == StepBasic_sunGram` -> prefix scale
    // (`cxx:2386-2393`).
    if let Some(target) = conv_rec.args.get(1).and_then(|a| opt_ref(Some(a.as_str()))) {
        if let Some(urec) = records.get(&target) {
            if type_upper(&urec.type_name).contains("SI_UNIT")
                || urec.members.iter().any(|(t, _)| type_upper(t) == "SI_UNIT")
            {
                let si_args = urec
                    .members
                    .iter()
                    .find(|(t, _)| type_upper(t) == "SI_UNIT")
                    .map(|(_, a)| a.clone())
                    .unwrap_or_else(|| urec.args.clone());
                let is_gram = si_args
                    .iter()
                    .any(|a| a.trim().trim_matches('.').eq_ignore_ascii_case("GRAM"));
                if is_gram {
                    let prefix = si_args.first().map(String::as_str).unwrap_or("$");
                    if prefix.trim() != "$" {
                        fact *= crate::step::UnitContext::convert_si_prefix(prefix);
                    }
                }
            }
        }
    }
    Some(fact)
}

/// `StepRepr_PropertyDefinition` argument list. Complex instances keep the
/// `PROPERTY_DEFINITION` member separately from the top-level args
/// (`Interface_EntityIterator` in `STEPConstruct_ValidationProps.cxx:523-551`
/// reaches both through the entity).
fn prop_definition_args(
    records: &std::collections::HashMap<usize, crate::step::Record>,
    pd: usize,
) -> Option<&Vec<String>> {
    let rec = records.get(&pd)?;
    if !rec.args.is_empty() {
        return Some(&rec.args);
    }
    rec.members
        .iter()
        .find(|(t, _)| type_upper(t) == "PROPERTY_DEFINITION")
        .map(|(_, args)| args)
}

/// `StepGeom_CartesianPoint` 3D coordinates (`GetPropPnt` `cxx:775-788`).
fn cartesian_point_coords(
    records: &std::collections::HashMap<usize, crate::step::Record>,
    item: usize,
) -> Option<(f64, f64, f64)> {
    let rec = records.get(&item)?;
    if !type_upper(&rec.type_name).contains("CARTESIAN_POINT") {
        return None;
    }
    let list = rec.args.get(1)?;
    let inner = list.trim().trim_start_matches('(').trim_end_matches(')');
    let vals: Vec<f64> = inner
        .split(',')
        .filter_map(|s| s.trim().parse().ok())
        .collect();
    // `NbCoordinates() != 3` is rejected as a centroid (`cxx:779-786`).
    (vals.len() == 3).then(|| (vals[0], vals[1], vals[2]))
}
