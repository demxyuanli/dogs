//! `STEPCAFControl_Writer::transfer` (`STEPCAFControl_Writer.cxx:612-888`).
//!
//! Layout:
//! - this module: `StepModelType`, the `Transfer` entry points, `prepareUnit`,
//!   `transferExternFiles`, and `Write` / `WriteStream` / `Perform`;
//! - `step_text`: `build_step_text` (model / assembly serialization order);
//! - `styles`: SHUO overrides, assemble sub-shape styles, product shape
//!   attributes, visual materials;
//! - `props`: classical materials, `STEPConstruct_ValidationProps`
//!   area / volume / centroid, plus the label -> `PRODUCT_DEFINITION_SHAPE`
//!   resolution shared with `writeShapeAspect`;
//! - `metadata`: `writeMetadata` named-data chain;
//! - `literals`: STEP literal helpers and the `ENDSEC;` insertion point.

use std::path::Path;

use occt_core::message::{ProgressRange, ProgressScope};
use occt_topo::abs::ShapeType;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{shape_map_key, ShapeMapKey};

use crate::if_select::enums::ReturnStatus;
use crate::xcaf_doc::{DocumentTool, ShapeTool, XcafDocument};

use super::CafWriter;

mod literals;
mod metadata;
mod props;
mod step_text;
mod styles;

/// `label_shape_aspect_target` and `step_quote` are also used by
/// `writer::write_dgts`.
pub(super) use literals::step_quote;
pub(super) use props::label_shape_aspect_target;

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
        self.transfer_labels_with_progress(
            doc,
            labels,
            mode,
            multi,
            is_extern_file,
            ProgressRange::default(),
        )
    }

    /// Core `transfer` with the caller's progress range (`cxx:612-888`, last argument).
    pub fn transfer_labels_with_progress(
        &mut self,
        doc: &mut XcafDocument,
        labels: &[usize],
        mode: StepModelType,
        multi: Option<&str>,
        is_extern_file: bool,
        the_progress: ProgressRange,
    ) -> bool {
        if labels.is_empty() {
            return false;
        }
        let _ = mode;

        self.prepare_unit(doc, labels[0]);

        let mut sub_labels: Vec<usize> = Vec::new();
        let mut s_tool = ShapeTool::set(doc, doc.root);
        let mut actor = self.actor.clone();

        // `Message_ProgressScope aPS(theProgress, "Labels", theLabels.Length())` (`cxx:637`).
        let a_ps = ProgressScope::new(&the_progress, Some("Labels"), labels.len() as f64, false);

        // `aLabelIter.More() && aPS.More()` (`cxx:638-639`).
        for &cur_l in labels {
            if !a_ps.more() {
                break;
            }
            // `Message_ProgressRange aRange = aPS.Next();` (`cxx:639`).
            let a_range = a_ps.next_step();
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
                // `Message_ProgressScope aPS1(aRange, nullptr, 2)` (`cxx:745`).
                let a_ps1 = ProgressScope::new(&a_range, None, 2.0, false);
                let sass =
                    self.transfer_extern_files(doc, &mut s_tool, cur_l, &mut sub_labels, multi.unwrap());
                if a_ps1.user_break() {
                    return false;
                }
                self.pending_shapes.push(sass);
            }
        }

        // `if (aPS.UserBreak()) return false;` (`cxx:759-762`).
        if a_ps.user_break() {
            return false;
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
        let text = self.build_step_text(doc, &mut s_tool, &sub_labels, multi.is_some());
        self.step_text = Some(text);
        true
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
            self.files.insert(name.clone(), ef);
            // The part goes through its own `Transfer` + write session in OCCT
            // (`cxx:898-920`: a fresh reader/writer pair per extern file), so
            // its STEP text is serialized here for `Write` to send
            // (`Writer.cxx:343` `anExtFile->GetWS()->SendAll`).
            let text = self.build_step_text(doc, s_tool, &[label], true);
            self.extern_texts.insert(name, text);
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
            // `anExtFile->GetWS()->SendAll(aFileName)` (`Writer.cxx:343`).
            let ext_status = match self.extern_texts.get(&name) {
                Some(text) if std::fs::write(&path, text).is_ok() => ReturnStatus::RetDone,
                _ => ReturnStatus::RetError,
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
