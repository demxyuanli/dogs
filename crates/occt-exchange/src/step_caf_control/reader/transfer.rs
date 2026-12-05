//! `STEPCAFControl_Reader::Transfer` orchestration
//! (`STEPCAFControl_Reader.cxx:526-827`).

use std::collections::{HashMap, HashSet};
use std::path::Path;

use occt_core::message::{ProgressRange, ProgressScope};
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
        self.transfer_with_progress(doc, &ProgressRange::default())
    }

    /// `Transfer(doc, theProgress)` (`cxx:385-390`).
    pub fn transfer_with_progress(&mut self, doc: &mut XcafDocument, the_progress: &ProgressRange) -> bool {
        let mut labels = Vec::new();
        self.transfer_into_with_progress(doc, 0, &mut labels, false, the_progress)
    }

    /// `TransferOneRoot` (`cxx:375-381`).
    pub fn transfer_one_root(&mut self, num: i32, doc: &mut XcafDocument) -> bool {
        self.transfer_one_root_with_progress(num, doc, &ProgressRange::default())
    }

    /// `TransferOneRoot(num, doc, theProgress)` (`cxx:375-381`).
    pub fn transfer_one_root_with_progress(
        &mut self,
        num: i32,
        doc: &mut XcafDocument,
        the_progress: &ProgressRange,
    ) -> bool {
        let mut labels = Vec::new();
        self.transfer_into_with_progress(doc, num, &mut labels, false, the_progress)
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
        self.transfer_into_with_progress(doc, nroot, labels, as_one, &ProgressRange::default())
    }

    /// Core `Transfer(...)` with the caller's progress range (`cxx:526-827`).
    ///
    /// `Message_ProgressScope aPSRoot(theProgress, nullptr, 2)` (`cxx:546`) covers the two
    /// phases of the call: the root transfer (`cxx:548-563`) and the extern-file load
    /// (`cxx:650-740`). The `UserBreak()` gate after the root phase is `cxx:564-567`.
    pub fn transfer_into_with_progress(
        &mut self,
        doc: &mut XcafDocument,
        nroot: i32,
        labels: &mut Vec<usize>,
        as_one: bool,
        the_progress: &ProgressRange,
    ) -> bool {
        // `Message_ProgressScope aPSRoot(theProgress, nullptr, 2)` (`cxx:546`).
        let a_ps_root = ProgressScope::new(the_progress, None, 2.0, false);
        let content = match &self.content {
            Some(c) if !c.is_empty() => c.clone(),
            _ => return false,
        };

        // prepareUnits (`cxx:533-536`).
        self.prepare_units(doc, 1.0);

        // Root transfer phase (`cxx:548-563`). This port transfers the whole model in one
        // `read_step` call instead of `reader.TransferOneRoot(i, aPS.Next())` per root
        // (`cxx:561`), so the range is closed once around the phase — the same total
        // advancement OCCT gets when the per-root ranges are destroyed.
        let a_root = a_ps_root.next_step();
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

        // End of the root-transfer phase: `reader.TransferOneRoot(i, aPS.Next())` returns, so
        // its range closes here (`cxx:554` / `cxx:561`).
        drop(a_root);

        // `if (aPSRoot.UserBreak()) return false;` (`cxx:564-567`).
        if a_ps_root.user_break() {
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

        // ShapePDMap / PDFileMap (`cxx:586-639`) and the extern-ref load phase
        // (`cxx:646-740`).
        let (shape_pd_map, mut pd_file_map) = self.collect_shape_pd_maps(&content, &model, &shapes_map);
        self.load_extern_refs(&content, doc, &a_ps_root, &mut pd_file_map);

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

    /// `STEPCAFControl_Reader.cxx:586-639`: `ShapePDMap` + `PDFileMap` build-up.
    ///
    /// OCCT walks every `PRODUCT_DEFINITION` binder in the `TransientProcess`
    /// (`cxx:608-626`) and keeps it only when the binder's shape is inside the
    /// transferred `ShapesMap`. The port has no binder table, so the product
    /// name of `ProductDefinition -> Formation -> Product` is matched against
    /// the transferred roots and their sub-shapes.
    fn collect_shape_pd_maps(
        &self,
        content: &str,
        model: &crate::model::BRepModel,
        shapes_map: &std::collections::HashSet<ShapeMapKey>,
    ) -> (HashMap<ShapeMapKey, ProductDefId>, HashMap<ProductDefId, String>) {
        use crate::step::dim_tol::parse_util::opt_ref;
        use crate::step::{data_section, parse_records};

        let mut shape_pd_map: HashMap<ShapeMapKey, ProductDefId> = HashMap::new();
        let mut pd_file_map: HashMap<ProductDefId, String> = HashMap::new();

        let data = data_section(content).unwrap_or(content);
        let Ok(records) = parse_records(data) else {
            return (shape_pd_map, pd_file_map);
        };
        // Product name -> transferred shape key.
        let mut by_name: HashMap<&str, ShapeMapKey> = HashMap::new();
        for ms in &model.shapes {
            let mut s0 = ms.shape.clone();
            s0.set_location(&TopLocLocation::identity());
            let key = shape_map_key(&s0);
            if shapes_map.contains(&key) {
                by_name.entry(ms.name.as_str()).or_insert(key);
            }
        }
        if by_name.is_empty() {
            return (shape_pd_map, pd_file_map);
        }
        for (&pd, rec) in &records {
            if !rec.type_name.eq_ignore_ascii_case("PRODUCT_DEFINITION") {
                continue;
            }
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
            let name = crate::step::dim_tol::parse_util::req_str(prec.args.get(1).map(String::as_str));
            let Some(key) = by_name.get(name.as_str()).cloned() else {
                continue;
            };
            shape_pd_map.insert(key, pd);
            // OCCT binds a null ExternFile for every concerned PD (`cxx:622-623`).
            pd_file_map.entry(pd).or_default();
        }
        (shape_pd_map, pd_file_map)
    }

    /// `STEPConstruct_ExternRefs::LoadExternRefs` phase of `Transfer`
    /// (`cxx:650-740`).
    ///
    /// Every slot is gated on format (`STEP AP203` / `STEP AP214`),
    /// non-empty file name, a resolvable absolute path that differs from the
    /// main file, and a `ProductDefinition` that is part of the current
    /// transfer. The file is then read by [`Self::read_extern_file`] with the
    /// slot's progress range (`cxx:737-738`).
    fn load_extern_refs(
        &mut self,
        content: &str,
        doc: &mut XcafDocument,
        a_ps_root: &ProgressScope,
        pd_file_map: &mut HashMap<ProductDefId, String>,
    ) {
        use crate::step::construct::{absolute_extern_path, ExternRefs};
        use crate::step::{data_section, parse_records};

        if pd_file_map.is_empty() {
            return;
        }
        let data = data_section(content).unwrap_or(content);
        let Ok(records) = parse_records(data) else {
            return;
        };
        let mut ext_refs = ExternRefs::new();
        if !ext_refs.load_extern_refs(&records) {
            return;
        }
        let nb = ext_refs.nb_extern_refs();
        // `Message_ProgressScope aPSE(aPSRoot.Next(), nullptr, ExtRefs.NbExternRefs())`
        // (`cxx:654`).
        let a_pse = ProgressScope::new(&a_ps_root.next_step(), None, nb as f64, false);

        // Main file name and directory (`cxx:641-649`).
        let main_path = self.file_path.clone().unwrap_or_default();
        let main_full = std::path::Path::new(&main_path);
        let dpath = main_full.parent().map(|p| p.to_path_buf()).unwrap_or_default();
        let main_name = main_full
            .file_name()
            .map(|n| n.to_string_lossy().to_string())
            .unwrap_or_default();
        let main_abs = if main_name.is_empty() {
            String::new()
        } else {
            absolute_extern_path(&dpath.to_string_lossy(), &main_name)
                .to_string_lossy()
                .to_string()
        };

        for i in 1..=nb {
            // `i <= NbExternRefs() && aPSE.More()` (`cxx:656`).
            if !a_pse.more() {
                break;
            }
            let _a_range = a_pse.next_step();
            // Format gate (`cxx:659-675`).
            let format = ext_refs.format(i).to_string();
            if !format.is_empty()
                && !format.eq_ignore_ascii_case("STEP AP203")
                && !format.eq_ignore_ascii_case("STEP AP214")
            {
                continue;
            }
            // File name gate (`cxx:685-697`).
            let filename = ext_refs.file_name(i);
            if filename.is_empty() {
                continue;
            }
            // Absolute path and main-file check (`cxx:699-712`).
            let fullname = absolute_extern_path(&dpath.to_string_lossy(), &filename)
                .to_string_lossy()
                .to_string();
            let fullname = if fullname.is_empty() { filename.clone() } else { fullname };
            if !main_abs.is_empty() && fullname.eq_ignore_ascii_case(&main_abs) {
                continue;
            }
            // Product definition gate (`cxx:726-735`).
            let Some(pd) = ext_refs.prod_def(i) else {
                continue;
            };
            if !pd_file_map.contains_key(&pd) {
                continue;
            }
            // `ReadExternFile(filename, fullname, doc, aRange)` (`cxx:737-738`).
            let _ef = self.read_extern_file(&filename, &fullname, doc);
            pd_file_map.insert(pd, filename);
        }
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
