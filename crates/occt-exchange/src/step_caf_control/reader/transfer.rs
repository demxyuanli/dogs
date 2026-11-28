//! `STEPCAFControl_Reader::Transfer` orchestration
//! (`STEPCAFControl_Reader.cxx:526-827`).

use std::collections::{HashMap, HashSet};
use std::path::Path;

use occt_core::toploc::TopLocLocation;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

use crate::step::read_step;
use crate::xcaf_doc::{init_xcaf_document, DocumentTool, ShapeTool, XcafDocument};

use super::add_shape::{fill_shapes_map, ProductDefId};
use super::CafReader;

impl CafReader {
    /// `Transfer(doc)` (`cxx:385-390`) — transfer all roots into `doc`.
    pub fn transfer(&mut self, doc: &mut XcafDocument) -> bool {
        let mut labels = Vec::new();
        self.transfer_into(doc, 0, &mut labels, false)
    }

    /// `TransferOneRoot` (`cxx:375-381`).
    pub fn transfer_one_root(&mut self, num: i32, doc: &mut XcafDocument) -> bool {
        let mut labels = Vec::new();
        self.transfer_into(doc, num, &mut labels, false)
    }

    /// Core `Transfer(reader, nroot, doc, Lseq, asOne)` (`cxx:526-827`).
    ///
    /// Geometry transfer reuses `crate::step::read_step` (the ported
    /// `STEPControl_Reader` + CAF AddShape path already embedded there).
    /// External-ref loading (`cxx:650-740`) is UNPORTED without
    /// `STEPConstruct_ExternRefs`.
    pub fn transfer_into(
        &mut self,
        doc: &mut XcafDocument,
        nroot: i32,
        labels: &mut Vec<usize>,
        as_one: bool,
    ) -> bool {
        let content = match &self.content {
            Some(c) if !c.is_empty() => c.clone(),
            _ => return false,
        };

        // prepareUnits (`cxx:533-536`).
        self.prepare_units(doc, 1.0);

        let model = match read_step(&content) {
            Ok(m) => m,
            Err(_) => return false,
        };
        if model.shapes.is_empty() {
            return false;
        }
        let step_assembly = if nroot <= 0 && !as_one {
            crate::step::read_step_assembly(&content)
                .ok()
                .filter(|a| !a.children.is_empty())
        } else {
            None
        };

        // Select roots (`cxx:540-563`).
        let (shapes, shape_names): (Vec<TopoShape>, Vec<String>) = if nroot > 0 {
            let idx = (nroot as usize).saturating_sub(1);
            if idx >= model.shapes.len() {
                return false;
            }
            (vec![model.shapes[idx].shape.clone()], vec![model.shapes[idx].name.clone()])
        } else {
            (
                model.shapes.iter().map(|s| s.shape.clone()).collect(),
                model.shapes.iter().map(|s| s.name.clone()).collect(),
            )
        };
        if shapes.is_empty() {
            return false;
        }

        // FillShapesMap (`cxx:577-581`).
        let mut shapes_map: HashSet<ShapeMapKey> = HashSet::new();
        for s in &shapes {
            fill_shapes_map(s, &mut shapes_map);
        }

        // NewShapesMap from transferred roots (PD/SR binder walk UNPORTED;
        // approximate with identity-stripped transferred shapes) (`cxx:609-638`).
        let mut new_shapes_map: HashSet<ShapeMapKey> = HashSet::new();
        for s in &shapes {
            let mut s0 = s.clone();
            s0.set_location(&TopLocLocation::identity());
            if shapes_map.contains(&shape_map_key(&s0)) {
                new_shapes_map.insert(shape_map_key(&s0));
            }
        }

        // ShapePDMap / PDFileMap (`cxx:586-624`, `:650-740`).
        // UNPORTED: ProductDefinition TransientProcess MapIndex walk and
        // STEPConstruct_ExternRefs LoadExternRefs
        // (STEPCAFControl_Reader.cxx:593-740).
        let shape_pd_map: HashMap<ShapeMapKey, ProductDefId> = HashMap::new();
        let pd_file_map: HashMap<ProductDefId, String> = HashMap::new();

        DocumentTool::set(doc, doc.root, true);
        let mut s_tool = ShapeTool::set(doc, doc.root);
        let mut bind_labels = labels.clone();

        // AddShape into document (`cxx:748-758`).
        if let Some(assembly) = &step_assembly {
            let Some((root, product_labels)) = self.add_step_assembly(assembly, doc, &mut s_tool)
            else {
                return false;
            };
            labels.push(root);
            bind_labels = product_labels;
        } else if as_one {
            let compound = if shapes.len() == 1 {
                shapes[0].clone()
            } else {
                occt_topo::builder::TopoBuilder::new()
                    .make_compound_of(&shapes)
                    .0
            };
            if let Some(lab) = self.add_shape(
                &compound,
                doc,
                &mut s_tool,
                &new_shapes_map,
                &shape_pd_map,
                &pd_file_map,
            ) {
                labels.push(lab);
            }
        } else {
            for (s, name) in shapes.iter().zip(shape_names.iter()) {
                if let Some(lab) = self.add_shape(
                    s,
                    doc,
                    &mut s_tool,
                    &new_shapes_map,
                    &shape_pd_map,
                    &pd_file_map,
                ) {
                    doc.set_name(lab, name.clone());
                    labels.push(lab);
                }
            }
        }

        // Bind representation items before the attribute passes so layers,
        // SHUO and GDT can resolve STEP entity ids to document labels.
        self.bind_entity_labels_from_transfer(doc, &mut s_tool, &bind_labels);

        // Build occurrence paths before applying model styles so instance
        // colors can be stored on their SHUO nodes rather than product labels.
        if self.shuo_mode {
            let _ = self.read_shuos(doc);
        }

        // Attribute passes (`cxx:760-818`) — mode-gated like OCCT.
        self.apply_model_attrs(doc, &mut s_tool, &model);

        if self.color_mode {
            let _ = self.read_colors(doc);
        }
        if self.name_mode {
            let _ = self.read_names(doc);
        }
        if self.props_mode {
            let _ = self.read_val_props(doc);
        }
        if self.layer_mode {
            let _ = self.read_layers(doc);
        }
        if self.gdt_mode {
            let _ = self.read_gdts(doc);
        }
        if self.mat_mode {
            let _ = self.read_materials(doc);
        }
        if self.view_mode {
            let _ = self.read_views(doc);
        }
        if self.meta_mode {
            let _ = self.read_metadata(doc);
        }
        if self.product_meta_mode {
            let _ = self.read_product_metadata(doc);
        }

        self.expand_sub_shapes(&mut s_tool, doc, &shape_pd_map);
        s_tool.update_assemblies(doc);
        true
    }

    /// Build the XCAF occurrence tree from the STEP product structure. The
    /// geometry reader's BRepModel remains the source of per-product styles;
    /// this tree preserves the NAUO instances needed by SHUO and layer binds.
    fn add_step_assembly(
        &mut self,
        assembly: &crate::step::StepAssembly,
        doc: &mut XcafDocument,
        s_tool: &mut ShapeTool,
    ) -> Option<(usize, Vec<usize>)> {
        let assembly_names: HashSet<String> = assembly
            .children
            .iter()
            .map(|(parent, _)| parent.clone())
            .chain(std::iter::once(assembly.name.clone()))
            .collect();
        let mut by_name: HashMap<String, usize> = HashMap::new();
        let mut product_labels = Vec::new();

        for (name, shape) in &assembly.products {
            if assembly_names.contains(name) {
                continue;
            }
            let label = s_tool.add_shape(doc, shape.clone(), false, true)?;
            doc.set_name(label, name.clone());
            by_name.insert(name.clone(), label);
            product_labels.push(label);
        }
        for name in &assembly_names {
            let label = s_tool.new_shape(doc);
            doc.set_name(label, name.clone());
            by_name.insert(name.clone(), label);
        }

        for (parent_name, occurrences) in &assembly.children {
            let parent = *by_name.get(parent_name)?;
            for occurrence in occurrences {
                let Some(&child) = by_name.get(&occurrence.name) else { continue };
                let location = occurrence
                    .trsf
                    .as_ref()
                    .map(|t| TopLocLocation::composed(t, TopLocLocation::identity()))
                    .unwrap_or_else(TopLocLocation::identity);
                let component = s_tool.add_component_label(doc, parent, child, location)?;
                if let Some(id) = occurrence.source_id {
                    self.entity_labels.insert(id, component);
                }
            }
        }

        let root = *by_name.get(&assembly.name)?;
        Some((root, product_labels))
    }

    /// `ReadExternFile` (`cxx:960-1004`).
    pub fn read_extern_file(
        &mut self,
        file: &str,
        fullname: &str,
        doc: &mut XcafDocument,
    ) -> crate::step_caf_control::ExternFile {
        if let Some(existing) = self.files.get(file) {
            return existing.clone();
        }

        let mut ef = crate::step_caf_control::ExternFile::new();
        ef.set_name(file);

        match std::fs::read_to_string(Path::new(fullname)) {
            Ok(content) => {
                ef.set_load_status(crate::if_select::enums::ReturnStatus::RetDone);
                let saved = self.content.clone();
                let saved_path = self.file_path.clone();
                self.content = Some(content);
                self.file_path = Some(fullname.to_string());
                let mut labels = Vec::new();
                let ok = self.transfer_into(doc, 0, &mut labels, false);
                ef.set_transfer_status(ok);
                if let Some(&lab) = labels.first() {
                    ef.set_label(Some(lab));
                }
                self.content = saved;
                self.file_path = saved_path;
            }
            Err(_) => {
                ef.set_load_status(crate::if_select::enums::ReturnStatus::RetError);
            }
        }

        self.files.insert(file.to_string(), ef.clone());
        ef
    }

    /// Convenience: transfer into a fresh XCAF document.
    pub fn transfer_new_document(&mut self) -> Option<XcafDocument> {
        let (mut doc, _, _, _, _) = init_xcaf_document();
        if self.transfer(&mut doc) {
            Some(doc)
        } else {
            None
        }
    }
}
