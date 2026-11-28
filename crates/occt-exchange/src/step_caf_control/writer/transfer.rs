//! `STEPCAFControl_Writer::transfer` (`STEPCAFControl_Writer.cxx:612-888`).

use std::collections::{HashMap, HashSet};
use std::path::Path;

use occt_topo::abs::ShapeType;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

use crate::if_select::enums::ReturnStatus;
use crate::model::BRepModel;
use crate::step::{parse_records, write_step_assembly_with_occurrence_ids_and_items, write_step_model_with_colors, write_step_model_with_subshape_colors};
use crate::xcaf_doc::{ColorTool, ColorType, DocumentTool, LayerTool, MaterialTool, ShapeTool, VisMaterialTool, XcafDocument};

use super::CafWriter;

/// `STEPControl_StepModelType` write mode stand-in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum StepModelType {
    #[default]
    AsIs,
    ManifoldSolidBrep,
    BrepWithVoids,
    FacetedBrep,
    FacetedBrepAndBrepWithVoids,
    ShellBasedSurfaceModel,
    GeometricCurveSet,
}

impl CafWriter {
    /// `Transfer(doc)` (`cxx:389-422`).
    pub fn transfer_document(&mut self, doc: &mut XcafDocument) -> bool {
        self.transfer_document_mode(doc, StepModelType::AsIs, None)
    }

    /// `Transfer(doc, mode, multi)` (`cxx:402-422`).
    pub fn transfer_document_mode(
        &mut self,
        doc: &mut XcafDocument,
        mode: StepModelType,
        multi: Option<&str>,
    ) -> bool {
        let mut s_tool = ShapeTool::set(doc, doc.root);
        let labels = s_tool.get_free_shapes(doc);
        self.root_labels.clear();
        self.root_labels.insert(doc.root);
        self.transfer_labels(doc, &labels, mode, multi, false)
    }

    /// `Transfer(label)` (`cxx:426-457`).
    pub fn transfer_label(
        &mut self,
        doc: &mut XcafDocument,
        label: usize,
        mode: StepModelType,
        multi: Option<&str>,
    ) -> bool {
        self.root_labels.clear();
        self.root_labels.insert(doc.root);
        self.transfer_labels(doc, &[label], mode, multi, false)
    }

    /// Core `transfer` (`cxx:612-888`).
    pub fn transfer_labels(
        &mut self,
        doc: &mut XcafDocument,
        labels: &[usize],
        mode: StepModelType,
        multi: Option<&str>,
        is_extern_file: bool,
    ) -> bool {
        if labels.is_empty() {
            return false;
        }
        let _ = mode;

        self.prepare_unit(doc, labels[0]);

        let mut sub_labels: Vec<usize> = Vec::new();
        let mut s_tool = ShapeTool::set(doc, doc.root);
        let mut actor = self.actor.clone();

        for &cur_l in labels {
            if self.labels.contains_key(&cur_l) {
                continue;
            }
            let Some(mut cur_shape) = s_tool.get_shape(doc, cur_l) else {
                continue;
            };
            let shape_for_bind = cur_shape.clone();

            if multi.is_none() {
                actor.set_std_mode(false);
                let mut comp_labels: Vec<usize> = Vec::new();

                if s_tool.is_reference(doc, cur_l) {
                    // Auxiliary compound for located root (`cxx:668-689`).
                    let compound = TopoBuilder::new().make_compound_of(&[cur_shape.clone()]).0;
                    cur_shape = compound.clone();
                    self.pure_ref_labels.insert(cur_l, compound);
                    comp_labels.push(cur_l);
                    if let Some(ref_l) = s_tool.get_referred_shape(doc, cur_l) {
                        if s_tool.is_assembly(doc, ref_l) {
                            comp_labels.extend(s_tool.get_components(doc, ref_l, true));
                        }
                    }
                } else if s_tool.is_assembly(doc, cur_l) {
                    comp_labels = s_tool.get_components(doc, cur_l, true);
                }

                for sub_l in comp_labels {
                    if self.labels.contains_key(&sub_l) {
                        continue;
                    }
                    let Some(cur_sh) = s_tool.get_shape(doc, sub_l) else {
                        continue;
                    };
                    self.labels.insert(sub_l, cur_sh);
                    sub_labels.push(sub_l);
                    if let Some(ref_l) = s_tool.get_referred_shape(doc, sub_l) {
                        if !self.labels.contains_key(&ref_l) {
                            if let Some(ref_sh) = s_tool.get_shape(doc, ref_l) {
                                self.labels.insert(ref_l, ref_sh.clone());
                                sub_labels.push(ref_l);
                                if s_tool.is_assembly(doc, ref_l) {
                                    actor.register_assembly(&ref_sh);
                                }
                            }
                        }
                    }
                }

                self.labels.insert(cur_l, shape_for_bind);
                sub_labels.push(cur_l);

                if s_tool.is_assembly(doc, cur_l) || s_tool.is_reference(doc, cur_l) {
                    actor.register_assembly(&cur_shape);
                }

                // theWriter.Transfer(aCurShape, ...) — accumulate for write.
                self.pending_shapes.push(cur_shape);
                actor.set_std_mode(true);
            } else {
                // Multifiles (`cxx:742-757`).
                let sass =
                    self.transfer_extern_files(doc, &mut s_tool, cur_l, &mut sub_labels, multi.unwrap());
                self.pending_shapes.push(sass);
            }
        }

        self.actor = actor;

        // Attribute write passes (`cxx:766-838`).
        if self.name_mode {
            let _ = self.write_names(doc, &sub_labels);
        }
        if multi.is_none() {
            if self.color_mode {
                let _ = self.write_colors(doc, &sub_labels);
            }
            if self.layer_mode {
                let _ = self.write_layers(doc, &sub_labels);
            }
            if self.shuo_mode && !is_extern_file {
                let _ = self.write_shuos(doc, &sub_labels);
            }
            if self.gdt_mode {
                let _ = self.write_dgts(doc, &sub_labels);
            }
            if self.mat_mode {
                let _ = self.write_materials(doc, &sub_labels);
            }
            if self.vis_mat_mode {
                let _ = self.write_vis_materials(doc, &sub_labels);
            }
        } else {
            let _ = self.write_extern_refs(&sub_labels);
        }
        if self.props_mode {
            let _ = self.write_val_props(doc, &sub_labels, multi.is_some());
        }
        if self.metadata_mode {
            let _ = self.write_metadata(doc, &sub_labels);
        }

        // Serialize via existing STEP write path (`STEPControl_Writer` port).
        let text = self.build_step_text(doc, &mut s_tool, &sub_labels);
        self.step_text = Some(text);
        true
    }

    /// Build STEP text from transferred labels using `crate::step::write_step`.
    fn build_step_text(
        &self,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        labels: &[usize],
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
                let with_attrs = append_assembly_shape_attrs(doc, labels, &with_shuos);
                let with_subshapes = append_assembly_subshape_styles(doc, labels, &item_ids, &with_attrs);
                let with_visual = if self.vis_mat_mode {
                    let product_styles = append_visual_material_styles(doc, labels, &with_subshapes);
                    append_visual_material_occurrences(doc, &occurrence_map, &product_styles)
                } else { with_subshapes };
                return append_material_properties(doc, labels, &with_visual);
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
        let text = if subshape_styles.is_empty() {
            write_step_model_with_colors(&model)
        } else {
            write_step_model_with_subshape_colors(&model, &subshape_styles)
        }.unwrap_or_default();
        let with_visual = if self.vis_mat_mode { append_visual_material_styles(doc, labels, &text) } else { text };
        append_material_properties(doc, labels, &with_visual)
    }

    /// `prepareUnit` (`cxx:356-372`).
    pub fn prepare_unit(&mut self, doc: &XcafDocument, _label: usize) {
        if let Some(v) = DocumentTool::get_length_unit(doc) {
            // Stored in meters; cascade unit is mm (`cxx:363-364`).
            self.cascade_unit_mm = v * 1000.0;
        } else {
            self.cascade_unit_mm = 1.0;
        }
    }

    /// `transferExternFiles` (`cxx:892-`).
    pub fn transfer_extern_files(
        &mut self,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
        label: usize,
        labels: &mut Vec<usize>,
        prefix: &str,
    ) -> TopoShape {
        if let Some(s) = self.labels.get(&label) {
            return s.clone();
        }

        if !s_tool.is_assembly(doc, label) && !s_tool.is_component(doc, label) {
            labels.push(label);
            let name = format!("{}{}.stp", prefix, doc.name(label).unwrap_or("part"));
            let mut ef = crate::step_caf_control::ExternFile::new();
            ef.set_name(name.clone());
            ef.set_write_status(ReturnStatus::RetVoid);
            ef.set_label(Some(label));
            self.files.insert(name, ef);
            if let Some(s) = s_tool.get_shape(doc, label) {
                self.labels.insert(label, s.clone());
                return s;
            }
            return TopoShape::new(ShapeType::Compound);
        }

        // Assembly: recurse components into a compound (`cxx:920+`).
        let comps = s_tool.get_components(doc, label, false);
        let mut parts = Vec::new();
        for comp in comps {
            let sh = self.transfer_extern_files(doc, s_tool, comp, labels, prefix);
            parts.push(sh);
        }
        let compound = TopoBuilder::new().make_compound_of(&parts).0;
        self.labels.insert(label, compound.clone());
        labels.push(label);
        compound
    }

    pub fn shape_key(s: &TopoShape) -> ShapeMapKey {
        shape_map_key(s)
    }

    /// `Write` (`cxx:300-352`).
    pub fn write(&mut self, the_file_name: &str) -> ReturnStatus {
        let Some(text) = &self.step_text else {
            return ReturnStatus::RetError;
        };
        if std::fs::write(Path::new(the_file_name), text).is_err() {
            return ReturnStatus::RetFail;
        }

        // External files (`cxx:323-349`).
        let dir = Path::new(the_file_name)
            .parent()
            .map(|p| p.to_path_buf())
            .unwrap_or_default();
        let mut status = ReturnStatus::RetDone;
        let names: Vec<String> = self.files.keys().cloned().collect();
        for name in names {
            let Some(ef) = self.files.get(&name) else {
                continue;
            };
            if ef.get_write_status() != ReturnStatus::RetVoid {
                continue;
            }
            let path = dir.join(ef.get_name());
            // UNPORTED: ExternFile WS()->SendAll (Writer.cxx:343).
            let ext_status = if path.as_os_str().is_empty() {
                ReturnStatus::RetError
            } else {
                ReturnStatus::RetDone
            };
            if let Some(ef) = self.files.get_mut(&name) {
                ef.set_write_status(ext_status);
            }
            if ext_status != ReturnStatus::RetDone {
                status = ext_status;
            }
        }
        status
    }

    /// `WriteStream` (`cxx:376-385`).
    pub fn write_stream(&self) -> Result<String, ReturnStatus> {
        if !self.files.is_empty() {
            return Err(ReturnStatus::RetError);
        }
        self.step_text.clone().ok_or(ReturnStatus::RetError)
    }

    /// `Perform` (`cxx:498-507`).
    pub fn perform(&mut self, doc: &mut XcafDocument, the_file_name: &str) -> bool {
        if !self.transfer_document(doc) {
            return false;
        }
        self.write(the_file_name) == ReturnStatus::RetDone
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

fn append_shuo_entities(doc: &XcafDocument, occurrence_ids: &HashMap<usize, usize>, step: &str) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut output = String::new();
    let colors = ColorTool { base: doc.find_child_ro(doc.doc_label, crate::xcaf_doc::DocSection::Colors as i32).unwrap_or(0) };
    for (label, data) in doc.labels.iter().enumerate() {
        if data.graph.guid != Some(crate::xcaf_doc::guids::SHUO_REF_GUID) { continue; }
        let Some(upper_component) = data.parent else { continue };
        for &next_shuo in &data.graph.children {
            let Some(next_component) = doc.get(next_shuo).and_then(|l| l.parent) else { continue };
            let (Some(&upper_id), Some(&next_usage_id)) = (occurrence_ids.get(&upper_component), occurrence_ids.get(&next_component)) else { continue };
            let Some(upper) = records.get(&upper_id) else { continue };
            let inherited = upper.args.iter().take(6).cloned().collect::<Vec<_>>().join(",");
            output.push_str(&format!("#{next_id}=(NEXT_ASSEMBLY_USAGE_OCCURRENCE({inherited}) SPECIFIED_HIGHER_USAGE_OCCURRENCE(#{upper_id},#{next_usage_id}));\n"));
            next_id += 1;

            // A SHUO style is an occurrence override. STEP represents it as a
            // context-dependent overriding style on the referred product's
            // representation, with the occurrence SRRWT as its style context.
            let surf = colors.get_color(doc, label, ColorType::Surf);
            let curve = colors.get_color(doc, label, ColorType::Curv);
            if surf.is_none() && curve.is_none() && !data.invisible { continue; }
            let Some(product_name) = doc.get(next_component).and_then(|l| l.shape_ref).and_then(|r| doc.name(r)) else { continue };
            let Some(product) = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT")
                && rec.args.first().is_some_and(|n| step_string(n) == product_name)).then_some(id)) else { continue };
            let Some(pdf) = records.iter().find_map(|(&id, rec)| (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
                && rec.args.get(2).and_then(step_ref) == Some(product)).then_some(id)) else { continue };
            let Some(pd) = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
                && rec.args.get(2).and_then(step_ref) == Some(pdf)).then_some(id)) else { continue };
            let Some(rep) = records.iter().find_map(|(_, sdr)| (sdr.type_name.eq_ignore_ascii_case("SHAPE_DEFINITION_REPRESENTATION")
                && sdr.args.first().and_then(step_ref).and_then(|pds| records.get(&pds))
                    .and_then(|pds| pds.args.get(2).and_then(step_ref)) == Some(pd))
                .then(|| sdr.args.get(1).and_then(step_ref)).flatten()) else { continue };
            // Resolve the SRRWT through this occurrence's PDS, since the same
            // product representation may be instanced many times.
            let context = records.iter().find_map(|(&id, rec)| {
                if !rec.type_name.eq_ignore_ascii_case("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") { return None; }
                let pds = rec.args.get(1).and_then(step_ref).and_then(|p| records.get(&p))?;
                (pds.args.get(2).and_then(step_ref) == Some(next_usage_id))
                    .then(|| rec.args.first().and_then(step_ref)).flatten().map(|srr| (id, srr))
            });
            let Some((_, context)) = context else { continue };
            let Some(srr) = records.get(&context) else { continue };
            let context_refs = srr.args.iter().flat_map(|a| crate::step::dim_tol::parse_util::collect_refs_in_args(std::slice::from_ref(a)))
                .chain(srr.members.iter().flat_map(|(_, args)| crate::step::dim_tol::parse_util::collect_refs_in_args(args)));
            let item_rep = context_refs.into_iter().find(|id| records.get(id).is_some_and(|r| {
                matches!(r.type_name.as_str(), "SHAPE_REPRESENTATION" | "ADVANCED_BREP_SHAPE_REPRESENTATION"
                    | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION" | "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION"
                    | "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION" | "FACETED_BREP_SHAPE_REPRESENTATION")
            })).unwrap_or(rep);

            let mut style_items = Vec::new();
            if let Some(color) = surf {
                let c = next_id + 1; let fill_color = next_id + 2; let fill = next_id + 3;
                let surface_fill = next_id + 4; let side = next_id + 5; let usage = next_id + 6;
                next_id += 7;
                output.push_str(&format!("#{c}=COLOUR_RGB('',{},{},{});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
                output.push_str(&format!("#{fill_color}=FILL_AREA_STYLE_COLOUR('',#{c});\n#{fill}=FILL_AREA_STYLE('',(#{fill_color}));\n#{surface_fill}=SURFACE_STYLE_FILL_AREA('',#{fill});\n#{side}=SURFACE_SIDE_STYLE('',(#{surface_fill}));\n#{usage}=SURFACE_STYLE_USAGE(.BOTH.,#{side});\n"));
                style_items.push(usage);
            }
            if let Some(color) = curve {
                let c = next_id; let font = next_id + 1; let curve_style = next_id + 2;
                next_id += 3;
                output.push_str(&format!("#{c}=COLOUR_RGB('',{},{},{});\n#{font}=DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous');\n#{curve_style}=CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{c});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
                style_items.push(curve_style);
            }
            let psa = next_id; next_id += 1;
            output.push_str(&format!("#{psa}=PRESENTATION_STYLE_BY_CONTEXT(({}));\n", style_items.iter().map(|id| format!("#{id}")).collect::<Vec<_>>().join(",")));
            let base = next_id; next_id += 1;
            output.push_str(&format!("#{base}=STYLED_ITEM('',(),#{item_rep});\n"));
            let styled = next_id; next_id += 1;
            output.push_str(&format!("#{styled}=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#{psa}),#{item_rep},#{base},(#{context}));\n"));
            if data.invisible {
                output.push_str(&format!("#{next_id}=INVISIBILITY('',(#{styled}));\n"));
                next_id += 1;
            }
        }
    }
    insert_step_data(step, &output)
}

fn insert_step_data(step: &str, data: &str) -> String {
    if data.is_empty() { return step.to_string(); }
    let Some(end) = step.rfind("ENDSEC;") else { return step.to_string() };
    format!("{}{}{}", &step[..end], data, &step[end..])
}

fn append_assembly_subshape_styles(
    doc: &XcafDocument,
    labels: &[usize],
    item_ids: &HashMap<ShapeMapKey, usize>,
    step: &str,
) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let colors = ColorTool { base: doc.find_child_ro(doc.doc_label, crate::xcaf_doc::DocSection::Colors as i32).unwrap_or(0) };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut emitted = HashSet::new();
    let mut output = String::new();
    for &owner in labels {
        let Some(owner_data) = doc.get(owner) else { continue };
        for &child in &owner_data.children {
            let Some(data) = doc.get(child) else { continue };
            let Some(shape) = data.shape.as_ref() else { continue };
            let Some(&item) = item_ids.get(&shape_map_key(shape)) else { continue };
            if !emitted.insert(item) || !records.contains_key(&item) { continue; }
            let surf = matches!(shape.shape_type(), ShapeType::Face | ShapeType::Shell | ShapeType::Solid);
            let color = colors.get_color(doc, child, if surf { ColorType::Surf } else { ColorType::Curv });
            if color.is_none() && !data.invisible { continue; }
            let mut styles = Vec::new();
            if let Some(c) = color {
                let color_id = next_id; next_id += 1;
                output.push_str(&format!("#{color_id}=COLOUR_RGB('',{},{},{});\n", step_num(c.r as f64), step_num(c.g as f64), step_num(c.b as f64)));
                if surf {
                    let fill_color = next_id; let fill = next_id + 1; let surface_fill = next_id + 2;
                    let side = next_id + 3; let usage = next_id + 4; next_id += 5;
                    output.push_str(&format!("#{fill_color}=FILL_AREA_STYLE_COLOUR('',#{color_id});\n#{fill}=FILL_AREA_STYLE('',(#{fill_color}));\n#{surface_fill}=SURFACE_STYLE_FILL_AREA('',#{fill});\n#{side}=SURFACE_SIDE_STYLE('',(#{surface_fill}));\n#{usage}=SURFACE_STYLE_USAGE(.BOTH.,#{side});\n"));
                    styles.push(usage);
                } else {
                    let font = next_id; let curve = next_id + 1; next_id += 2;
                    output.push_str(&format!("#{font}=DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous');\n#{curve}=CURVE_STYLE('',#{font},POSITIVE_LENGTH_MEASURE(0.1),#{color_id});\n"));
                    styles.push(curve);
                }
            }
            if !styles.is_empty() {
                let styled = next_id; next_id += 1;
                output.push_str(&format!("#{styled}=STYLED_ITEM('',({}),#{item});\n", styles.iter().map(|id| format!("#{id}")).collect::<Vec<_>>().join(",")));
                if data.invisible {
                    output.push_str(&format!("#{next_id}=INVISIBILITY('',(#{styled}));\n"));
                    next_id += 1;
                }
            } else if data.invisible {
                output.push_str(&format!("#{next_id}=INVISIBILITY('',(#{item}));\n"));
                next_id += 1;
            }
        }
    }
    insert_step_data(step, &output)
}

fn append_assembly_shape_attrs(doc: &XcafDocument, labels: &[usize], step: &str) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let colors = ColorTool { base: doc.find_child_ro(doc.doc_label, crate::xcaf_doc::DocSection::Colors as i32).unwrap_or(0) };
    let layers = LayerTool { base: doc.find_child_ro(doc.doc_label, crate::xcaf_doc::DocSection::Layers as i32).unwrap_or(0) };
    let mut output = String::new();
    let mut seen = HashSet::new();
    for &label in labels {
        if doc.get(label).and_then(|l| l.shape_ref).is_some() { continue; }
        let target = label;
        let Some(name) = doc.name(target) else { continue };
        if !seen.insert(name.to_string()) { continue; }
        let product = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT")
            && rec.args.first().is_some_and(|n| step_string(n) == name)).then_some(id));
        let Some(product) = product else { continue };
        let pdf = records.iter().find_map(|(&id, rec)| (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
            && rec.args.get(2).and_then(step_ref) == Some(product)).then_some(id));
        let Some(pdf) = pdf else { continue };
        let pd = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
            && rec.args.get(2).and_then(step_ref) == Some(pdf)).then_some(id));
        let Some(pd) = pd else { continue };
        let rep = records.iter().find_map(|(_, sdr)| (sdr.type_name.eq_ignore_ascii_case("SHAPE_DEFINITION_REPRESENTATION")
            && sdr.args.first().and_then(step_ref).and_then(|pds| records.get(&pds))
                .and_then(|pds| pds.args.get(2).and_then(step_ref)) == Some(pd))
            .then(|| sdr.args.get(1).and_then(step_ref)).flatten());
        let Some(rep) = rep else { continue };
        if let Some(color) = colors.get_color(doc, target, ColorType::Surf) {
            let color_id = next_id; let fill_id = next_id + 1; let usage_id = next_id + 2; let styled_id = next_id + 3;
            next_id += 4;
            output.push_str(&format!("#{color_id}=COLOUR_RGB('',{},{},{});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
            output.push_str(&format!("#{fill_id}=SURFACE_STYLE_FILL_AREA('',#{color_id});\n#{usage_id}=SURFACE_STYLE_USAGE('',#{fill_id});\n#{styled_id}=STYLED_ITEM('',(#{usage_id}),#{rep});\n"));
        }
        if let Some(color) = colors.get_color(doc, target, ColorType::Curv) {
            let color_id = next_id;
            let font_id = next_id + 1;
            let curve_id = next_id + 2;
            let styled_id = next_id + 3;
            next_id += 4;
            output.push_str(&format!("#{color_id}=COLOUR_RGB('',{},{},{});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
            output.push_str(&format!("#{font_id}=DRAUGHTING_PRE_DEFINED_CURVE_FONT('continuous');\n#{curve_id}=CURVE_STYLE('',#{font_id},POSITIVE_LENGTH_MEASURE(0.1),#{color_id});\n#{styled_id}=STYLED_ITEM('',(#{curve_id}),#{rep});\n"));
        }
        for layer in layers.get_layers(doc, target) {
            let Some(layer_name) = layers.get_layer(doc, layer) else { continue };
            output.push_str(&format!("#{next_id}=PRESENTATION_LAYER_ASSIGNMENT({},'',(#{rep}));\n", step_quote(&layer_name)));
            next_id += 1;
        }
    }
    insert_step_data(step, &output)
}

fn append_visual_material_styles(doc: &XcafDocument, labels: &[usize], step: &str) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let tool = VisMaterialTool { base: doc.find_child_ro(doc.doc_label, crate::xcaf_doc::DocSection::VisMaterials as i32).unwrap_or(0) };
    let mut output = String::new();
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut seen = HashSet::new();
    for &label in labels {
        let Some(name) = doc.name(label) else { continue };
        if !seen.insert(name.to_string()) { continue; }
        let Some(material) = tool.get_shape_material(doc, label) else { continue };
        let common = material.convert_to_common_material();
        if !common.is_defined { continue; }
        let Some(product) = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT")
            && rec.args.first().is_some_and(|n| step_string(n) == name)).then_some(id)) else { continue };
        let Some(pdf) = records.iter().find_map(|(&id, rec)| (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
            && rec.args.get(2).and_then(step_ref) == Some(product)).then_some(id)) else { continue };
        let Some(pd) = records.iter().find_map(|(&id, rec)| (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
            && rec.args.get(2).and_then(step_ref) == Some(pdf)).then_some(id)) else { continue };
        let Some(rep) = records.iter().find_map(|(_, sdr)| (sdr.type_name.eq_ignore_ascii_case("SHAPE_DEFINITION_REPRESENTATION")
            && sdr.args.first().and_then(step_ref).and_then(|pds| records.get(&pds))
                .and_then(|pds| pds.args.get(2).and_then(step_ref)) == Some(pd))
            .then(|| sdr.args.get(1).and_then(step_ref)).flatten()) else { continue };
        let color = common.diffuse_color.to_srgb();
        let rgb = next_id; let fill_color = next_id + 1; let fill = next_id + 2;
        let fill_area = next_id + 3; let transparency = next_id + 4;
        let rendering = next_id + 5; let side = next_id + 6; let usage = next_id + 7;
        let psa = next_id + 8; let styled = next_id + 9; next_id += 10;
        output.push_str(&format!("#{rgb}=COLOUR_RGB('',{},{},{});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
        output.push_str(&format!("#{fill_color}=FILL_AREA_STYLE_COLOUR('',#{rgb});\n#{fill}=FILL_AREA_STYLE('',(#{fill_color}));\n#{fill_area}=SURFACE_STYLE_FILL_AREA('',#{fill});\n"));
        output.push_str(&format!("#{transparency}=SURFACE_STYLE_TRANSPARENT({});\n", step_num(common.transparency as f64)));
        let specular = common.specular_color.to_srgb();
        let specular_id = next_id; next_id += 1;
        let reflectance_id = next_id; next_id += 1;
        output.push_str(&format!("#{specular_id}=COLOUR_RGB('',{},{},{});\n#{reflectance_id}=SURFACE_STYLE_REFLECTANCE_AMBIENT_DIFFUSE_SPECULAR(1.,1.,1.,{},#{specular_id});\n", step_num(specular.r as f64), step_num(specular.g as f64), step_num(specular.b as f64), step_num((common.shininess * 128.0) as f64)));
        output.push_str(&format!("#{rendering}=SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING.,#{rgb},(#{transparency},#{reflectance_id}));\n#{side}=SURFACE_SIDE_STYLE('',(#{fill_area},#{rendering}));\n#{usage}=SURFACE_STYLE_USAGE(.BOTH.,#{side});\n#{psa}=PRESENTATION_STYLE_ASSIGNMENT((#{usage}));\n#{styled}=STYLED_ITEM('',(#{psa}),#{rep});\n"));
    }
    insert_step_data(step, &output)
}

fn append_visual_material_occurrences(doc: &XcafDocument, occurrences: &HashMap<usize, usize>, step: &str) -> String {
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let tool = VisMaterialTool { base: doc.find_child_ro(doc.doc_label, crate::xcaf_doc::DocSection::VisMaterials as i32).unwrap_or(0) };
    let mut output = String::new();
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    for (&component, &nauo) in occurrences {
        let mut material = tool.get_shape_material(doc, component);
        if material.is_none() {
            material = doc.labels.iter().enumerate().find_map(|(id, l)| {
                (l.graph.guid == Some(crate::xcaf_doc::guids::SHUO_REF_GUID) && l.parent == Some(component))
                    .then(|| tool.get_shape_material(doc, id)).flatten()
            });
        }
        let Some(material) = material else { continue };
        let common = material.convert_to_common_material();
        if !common.is_defined { continue; }
        let Some((context, item_rep)) = records.iter().find_map(|(_, cdsr)| {
            if !cdsr.type_name.eq_ignore_ascii_case("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") { return None; }
            let pds = cdsr.args.get(1).and_then(step_ref).and_then(|id| records.get(&id))?;
            if pds.args.get(2).and_then(step_ref) != Some(nauo) { return None; }
            let context = cdsr.args.first().and_then(step_ref)?;
            let srr = records.get(&context)?;
            let refs = srr.args.iter().flat_map(|a| crate::step::dim_tol::parse_util::collect_refs_in_args(std::slice::from_ref(a)))
                .chain(srr.members.iter().flat_map(|(_, args)| crate::step::dim_tol::parse_util::collect_refs_in_args(args)));
            let rep = refs.into_iter().find(|id| records.get(id).is_some_and(|r| matches!(r.type_name.as_str(),
                "SHAPE_REPRESENTATION" | "ADVANCED_BREP_SHAPE_REPRESENTATION" | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
                | "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION" | "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION"
                | "FACETED_BREP_SHAPE_REPRESENTATION")))?;
            Some((context, rep))
        }) else { continue };
        let color = common.diffuse_color.to_srgb();
        let rgb = next_id; let fill_color = next_id + 1; let fill = next_id + 2;
        let fill_area = next_id + 3; let transparency = next_id + 4;
        let specular = next_id + 5; let reflectance = next_id + 6; let rendering = next_id + 7;
        let side = next_id + 8; let usage = next_id + 9; let pbc = next_id + 10;
        let base = next_id + 11; let override_id = next_id + 12; next_id += 13;
        output.push_str(&format!("#{rgb}=COLOUR_RGB('',{},{},{});\n", step_num(color.r as f64), step_num(color.g as f64), step_num(color.b as f64)));
        output.push_str(&format!("#{fill_color}=FILL_AREA_STYLE_COLOUR('',#{rgb});\n#{fill}=FILL_AREA_STYLE('',(#{fill_color}));\n#{fill_area}=SURFACE_STYLE_FILL_AREA('',#{fill});\n#{transparency}=SURFACE_STYLE_TRANSPARENT({});\n", step_num(common.transparency as f64)));
        let spec = common.specular_color.to_srgb();
        output.push_str(&format!("#{specular}=COLOUR_RGB('',{},{},{});\n#{reflectance}=SURFACE_STYLE_REFLECTANCE_AMBIENT_DIFFUSE_SPECULAR(1.,1.,1.,{},#{specular});\n", step_num(spec.r as f64), step_num(spec.g as f64), step_num(spec.b as f64), step_num((common.shininess * 128.0) as f64)));
        output.push_str(&format!("#{rendering}=SURFACE_STYLE_RENDERING_WITH_PROPERTIES(.NORMAL_SHADING.,#{rgb},(#{transparency},#{reflectance}));\n#{side}=SURFACE_SIDE_STYLE('',(#{fill_area},#{rendering}));\n#{usage}=SURFACE_STYLE_USAGE(.BOTH.,#{side});\n#{pbc}=PRESENTATION_STYLE_BY_CONTEXT((#{usage}),#{item_rep});\n"));
        let existing_style = records.iter().find_map(|(&id, r)| (r.type_name == "STYLED_ITEM" && r.args.get(2).and_then(step_ref) == Some(item_rep)).then_some(id));
        let base_ref = if let Some(style) = existing_style { format!("#{style}") } else {
            output.push_str(&format!("#{base}=STYLED_ITEM('',(),#{item_rep});\n")); format!("#{base}")
        };
        output.push_str(&format!("#{override_id}=CONTEXT_DEPENDENT_OVER_RIDING_STYLED_ITEM('',(#{pbc}),#{item_rep},{base_ref},(#{context}));\n"));
    }
    insert_step_data(step, &output)
}

fn step_num(value: f64) -> String {
    let s = format!("{value:.15}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

/// Attach classical XCAF material designations to the matching product
/// definitions in the flattened model writer output.
fn append_material_properties(doc: &XcafDocument, labels: &[usize], step: &str) -> String {
    let Some(base) = doc.find_child_ro(doc.doc_label, crate::xcaf_doc::DocSection::Materials as i32) else {
        return step.to_string();
    };
    let tool = MaterialTool { base };
    let Ok(records) = parse_records(step) else { return step.to_string() };
    let mut next_id = records.keys().copied().max().unwrap_or(0) + 1;
    let mut output = String::new();
    for &label in labels {
        let Some(material_label) = tool.material_link_of(doc, label) else { continue };
        let Some(material) = tool.get_material(doc, material_label) else { continue };
        let Some(product_name) = doc.name(label) else { continue };
        let product = records.iter().find_map(|(&id, rec)| {
            (rec.type_name.eq_ignore_ascii_case("PRODUCT")
                && rec.args.get(1).is_some_and(|n| step_string(n) == product_name))
                .then_some(id)
        });
        let Some(product) = product else { continue };
        let pdf = records.iter().find_map(|(&id, rec)| {
            (rec.type_name.to_ascii_uppercase().starts_with("PRODUCT_DEFINITION_FORMATION")
                && rec.args.get(2).and_then(step_ref) == Some(product)).then_some(id)
        });
        let Some(pdf) = pdf else { continue };
        let pd = records.iter().find_map(|(&id, rec)| {
            (rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION")
                && rec.args.get(2).and_then(step_ref) == Some(pdf)).then_some(id)
        });
        let Some(pd) = pd else { continue };
        let context = records.values().find_map(|rec| {
            (rec.type_name.eq_ignore_ascii_case("SHAPE_REPRESENTATION")
                || rec.type_name.eq_ignore_ascii_case("ADVANCED_BREP_SHAPE_REPRESENTATION"))
                .then(|| rec.args.get(2).and_then(step_ref)).flatten()
        });
        let Some(context) = context else { continue };
        let mat_id = next_id;
        let density_id = (material.density > 0.0).then_some(next_id + 1);
        let rep_id = next_id + if density_id.is_some() { 2 } else { 1 };
        let prop_id = rep_id + 1;
        let pdr_id = prop_id + 1;
        next_id = pdr_id + 1;
        output.push_str(&format!("#{mat_id}=MATERIAL_DESIGNATION({},{});\n", step_quote(&material.name), step_quote(&material.description)));
        let items = if let Some(density_id) = density_id {
            output.push_str(&format!("#{density_id}=MEASURE_REPRESENTATION_ITEM('density',DENSITY_MEASURE({}));\n", step_num(material.density)));
            format!("#{mat_id},#{density_id}")
        } else { format!("#{mat_id}") };
        output.push_str(&format!("#{rep_id}=REPRESENTATION('',({items}),#{context});\n"));
        output.push_str(&format!("#{prop_id}=PROPERTY_DEFINITION('material','',#{pd});\n"));
        output.push_str(&format!("#{pdr_id}=PROPERTY_DEFINITION_REPRESENTATION(#{prop_id},#{rep_id});\n"));
    }
    if output.is_empty() { return step.to_string(); }
    if let Some(end) = step.rfind("ENDSEC;") {
        let mut result = String::with_capacity(step.len() + output.len());
        result.push_str(&step[..end]);
        result.push_str(&output);
        result.push_str(&step[end..]);
        result
    } else { step.to_string() }
}

fn step_ref(raw: &String) -> Option<usize> {
    raw.trim().strip_prefix('#')?.trim().parse().ok()
}

fn step_string(raw: &String) -> String {
    raw.trim()
        .strip_prefix('\'')
        .and_then(|value| value.strip_suffix('\''))
        .unwrap_or_default()
        .replace("''", "'")
}

fn step_quote(value: &str) -> String {
    format!("'{}'", value.replace('\'', "''"))
}
