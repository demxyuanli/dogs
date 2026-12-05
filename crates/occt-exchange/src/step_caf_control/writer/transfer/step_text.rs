//! Serialization of the transferred labels: the flat model writer with
//! sub-shape colours, the assembly writer, followed by the attribute passes
//! (SHUO, shape attributes, sub-shape styles, visual materials, PMI, material
//! properties, validation properties, metadata) in OCCT's order.

use std::collections::{HashMap, HashSet};

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

use super::literals::insert_step_data;
use super::metadata::append_metadata_items;
use super::props::{append_material_properties, append_validation_properties};
use super::styles::{
    append_assembly_shape_attrs, append_assembly_subshape_styles, append_shuo_entities,
    append_visual_material_occurrences, append_visual_material_styles,
};
use super::CafWriter;
use crate::model::BRepModel;
use crate::step::{
    write_step_assembly_with_occurrence_ids_and_items,
    write_step_model_with_colors_and_items, write_step_model_with_subshape_colors_and_items,
};
use crate::xcaf_doc::{ColorTool, ColorType, LayerTool, ShapeTool, XcafDocument};
use super::super::write_dgts::append_dgt_ap242;

impl CafWriter {
    /// Build STEP text from transferred labels using `crate::step::write_step`.
    ///
    /// The two serialization arms (assembly / flat model) differ only in the
    /// shape payload and the occurrence-scoped visual-material pass; every
    /// attribute entity is appended through
    /// [`Self::append_attribute_entities`] so both arms keep one order.
    pub(super) fn build_step_text(
        &self,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        labels: &[usize],
        is_multi: bool,
    ) -> String {
        let color_tool = ColorTool::set(doc, doc.root);
        let layer_tool = LayerTool::set(doc, doc.root);
        let mut model = BRepModel::new();
        let mut seen = HashSet::new();
        for &lab in labels {
            if !seen.insert(lab) {
                continue;
            }
            // Prefer free / top-level shapes already registered as pending;
            // skip pure component references that duplicate referred products.
            if s_tool.is_reference(doc, lab) && !s_tool.is_free(doc, lab) {
                continue;
            }
            let Some(shape) = s_tool.get_shape(doc, lab) else {
                continue;
            };
            let name = doc
                .name(lab)
                .map(|s| s.to_string())
                .unwrap_or_else(|| format!("Shape{lab}"));
            let idx = model.add(&name, shape);
            if let Some(ms) = model.shapes.get_mut(idx) {
                if let Some(c) = color_tool.get_color(doc, lab, ColorType::Surf) {
                    ms.color = Some(c);
                }
                for layer_l in layer_tool.get_layers(doc, lab) {
                    if let Some(name) = layer_tool.get_layer(doc, layer_l) {
                        if !ms.layers.contains(&name) {
                            ms.layers.push(name);
                        }
                    }
                }
                ms.layer = ms.layers.first().cloned().unwrap_or_default();
            }
        }
        if model.shapes.is_empty() {
            for s in &self.pending_shapes {
                model.add("Shape", s.clone());
            }
        }
        if let Some((assembly, occurrence_labels)) = build_step_assembly(doc, s_tool, labels) {
            if let Ok((text, occurrence_ids, item_ids)) = write_step_assembly_with_occurrence_ids_and_items(&assembly) {
                let occurrence_map: HashMap<usize, usize> = occurrence_labels.into_iter()
                    .zip(occurrence_ids).map(|(label, entity)| (label, entity)).collect();
                let with_shuos = append_shuo_entities(doc, &occurrence_map, &text);
                let with_attrs = append_assembly_shape_attrs(doc, labels, &item_ids, &with_shuos);
                let with_subshapes = append_assembly_subshape_styles(doc, labels, &item_ids, &with_attrs);
                let with_visual = self.append_visual_materials(doc, labels, &item_ids, Some(&occurrence_map), &with_subshapes);
                return self.append_attribute_entities(doc, labels, is_multi, &with_visual);
            }
        }
        let mut subshape_styles = Vec::new();
        let mut styled_shapes = HashSet::new();
        for &owner in labels {
            let Some(owner_data) = doc.get(owner) else { continue };
            for &child in &owner_data.children {
                let Some(shape) = doc.get(child).and_then(|l| l.shape.clone()) else { continue };
                if !styled_shapes.insert(shape_map_key(&shape)) { continue; }
                let color = if matches!(shape.shape_type(), ShapeType::Face | ShapeType::Shell | ShapeType::Solid) {
                    color_tool.get_color(doc, child, ColorType::Surf)
                } else {
                    color_tool.get_color(doc, child, ColorType::Curv)
                };
                let rgb = color.map(|c| (c.r as f64, c.g as f64, c.b as f64));
                let invisible = doc.get(child).is_some_and(|l| l.invisible);
                if rgb.is_some() || invisible { subshape_styles.push((shape, rgb, invisible)); }
            }
        }
        let (text, item_ids) = if subshape_styles.is_empty() {
            write_step_model_with_colors_and_items(&model)
        } else {
            write_step_model_with_subshape_colors_and_items(&model, &subshape_styles)
        }.unwrap_or_default();
        // The flat model has no occurrences, so only the product-level
        // `STYLED_ITEM` pass applies.
        let with_visual = self.append_visual_materials(doc, labels, &item_ids, None, &text);
        self.append_attribute_entities(doc, labels, is_multi, &with_visual)
    }

    /// `writeVisMaterials` entity emission: the product-level
    /// `STYLED_ITEM` pass, then — for assemblies — the occurrence-level
    /// `CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM` pass
    /// (`STEPCAFControl_Writer.cxx:2240+`).
    fn append_visual_materials(
        &self,
        doc: &XcafDocument,
        labels: &[usize],
        item_ids: &HashMap<ShapeMapKey, usize>,
        occurrences: Option<&HashMap<usize, usize>>,
        step: &str,
    ) -> String {
        if !self.vis_mat_mode {
            return step.to_string();
        }
        let product_styles = append_visual_material_styles(doc, labels, item_ids, step);
        match occurrences {
            Some(map) => append_visual_material_occurrences(doc, map, item_ids, &product_styles),
            None => product_styles,
        }
    }

    /// Attribute entities appended to the serialized text, in one place:
    /// `writeDGTsAP242` (`cxx:4912-5325`), `writeMaterials` (`cxx:5365-`),
    /// `writeValProps` (`cxx:2052-2072`), `writeMetadata` (`cxx:1777-1793`).
    ///
    /// The last three have no mode gate here because the port defers their
    /// entity emission to this point; OCCT decides inside each `write*` call
    /// whether it has anything to emit, and each appender returns the text
    /// unchanged when it has not.
    fn append_attribute_entities(
        &self,
        doc: &XcafDocument,
        labels: &[usize],
        is_multi: bool,
        step: &str,
    ) -> String {
        let with_dgts = if self.gdt_mode {
            insert_step_data(step, &append_dgt_ap242(doc, step))
        } else {
            step.to_string()
        };
        let with_materials = append_material_properties(doc, labels, &with_dgts);
        let with_props = append_validation_properties(doc, labels, is_multi, &with_materials);
        append_metadata_items(doc, labels, &with_props)
    }
}

fn build_step_assembly(doc: &XcafDocument, tool: &ShapeTool, labels: &[usize]) -> Option<(crate::step::StepAssembly, Vec<usize>)> {
    let root = labels.iter().copied()
        .find(|&label| tool.is_assembly(doc, label) && tool.is_free(doc, label))
        .or_else(|| labels.iter().copied().find(|&label| tool.is_assembly(doc, label)))?;
    let root_name = doc.name(root)?.to_string();
    let mut assembly = crate::step::StepAssembly { name: root_name, products: Vec::new(), children: Vec::new() };
    let mut occurrence_labels = Vec::new();
    let mut product_names = HashSet::new();
    let mut expanded_assemblies = HashSet::from([root]);
    fn visit(doc: &XcafDocument, tool: &ShapeTool, parent: usize, assembly: &mut crate::step::StepAssembly, product_names: &mut HashSet<String>, expanded_assemblies: &mut HashSet<usize>, occurrence_labels: &mut Vec<usize>) {
        let Some(parent_name) = doc.name(parent).map(str::to_string) else { return };
        let mut occurrences = Vec::new();
        let mut nested = Vec::new();
        for component in tool.get_components(doc, parent, false) {
            let Some(referred) = tool.get_referred_shape(doc, component) else { continue };
            let Some(product_name) = doc.name(referred).map(str::to_string) else { continue };
            let mut occurrence = crate::step::AssemblyOccurrence::new(product_name.clone());
            occurrence.instance_name = doc.name(component).map(str::to_string);
            let location = tool.get_location(doc, component);
            if !location.is_identity() { occurrence.trsf = Some(location.transformation()); }
            occurrences.push(occurrence);
            occurrence_labels.push(component);
            if product_names.insert(product_name.clone()) {
                let product_shape = if tool.is_assembly(doc, referred) { TopoShape::new(ShapeType::Compound) }
                    else if let Some(shape) = tool.get_shape(doc, referred) { shape } else { continue };
                assembly.products.push((product_name, product_shape));
            }
            if tool.is_assembly(doc, referred) { nested.push(referred); }
        }
        assembly.children.push((parent_name, occurrences));
        for child in nested {
            if expanded_assemblies.insert(child) {
                visit(doc, tool, child, assembly, product_names, expanded_assemblies, occurrence_labels);
            }
        }
    }
    visit(doc, tool, root, &mut assembly, &mut product_names, &mut expanded_assemblies, &mut occurrence_labels);
    Some((assembly, occurrence_labels))
}
