//! `createGDTObjectInXCAF` (`STEPCAFControl_Reader.cxx:3859-4471`).

use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, GeomToleranceData};
use crate::xcaf_doc::{DimTolTool, XcafDocument};

use super::kind::{geom_tol_subtype, GdtEntKind};
use super::super::CafReader;

/// Inputs resolved before the XCAF create arm (`cxx:4412-4471`).
///
/// Shape-aspect / GISU Shareds walk fills `ri_entities_*` and
/// `shape_labels_*` once TransferBRep binders / `entity_labels` are bound
/// (`cxx:3914-4410` via `shareds::build_create_gdt_input` +
/// `bind_entity_labels_from_transfer`).
#[derive(Debug, Clone, Default)]
pub struct CreateGdtInput {
    pub ent_id: usize,
    pub kind: Option<GdtEntKind>,
    pub type_name: String,
    pub semantic_name: Option<String>,
    pub shape_labels_1: Vec<usize>,
    pub shape_labels_2: Vec<usize>,
    pub is_all_around: bool,
    pub is_all_over: bool,
    /// Representation-item entity ids from GISU / All-Over ABSR (`cxx:3914-4327`).
    pub ri_entities_1: Vec<usize>,
    pub ri_entities_2: Vec<usize>,
}

impl CafReader {
    /// `createGDTObjectInXCAF` XCAF arm once shape labels are known
    /// (`cxx:4412-4471`).
    ///
    /// Shareds/GISU collection lives in [`super::shareds`]; callers that only
    /// have RI entity ids without TransferBRep binders hit the empty-label
    /// early-out (`cxx:4329-4331`).
    pub fn create_gdt_object_in_xcaf(
        &mut self,
        doc: &mut XcafDocument,
        input: &CreateGdtInput,
    ) -> Option<usize> {
        let kind = input.kind?;
        if input.shape_labels_1.is_empty() {
            // `cxx:4329-4331` — no representation items resolved to labels.
            // RI entity ids may still be present in `ri_entities_1` when
            // TransferBRep::ShapeResult binders are missing.
            let _ = &input.ri_entities_1;
            return None;
        }

        let dgt = DimTolTool::set(doc, doc.root);
        let gdtl = match kind {
            GdtEntKind::DimensionalSize | GdtEntKind::DimensionalLocation => {
                let lab = dgt.add_dimension(doc);
                dgt.lock(doc, lab);
                let mut name = String::from("DGT:Dimensional_");
                if kind == GdtEntKind::DimensionalSize {
                    name.push_str("Size");
                } else {
                    name.push_str("Location");
                }
                doc.set_name(lab, name);
                if !input.shape_labels_2.is_empty() {
                    dgt.set_dimension_sequences(
                        doc,
                        &input.shape_labels_1,
                        &input.shape_labels_2,
                        lab,
                    );
                } else {
                    dgt.set_dimension_sequences(doc, &input.shape_labels_1, &[], lab);
                }
                lab
            }
            GdtEntKind::GeometricTolerance => {
                let lab = dgt.add_geom_tolerance(doc);
                dgt.lock(doc, lab);
                doc.set_name(lab, "DGT:GeomTolerance");
                dgt.set_geom_tolerance_seq(doc, &input.shape_labels_1, lab);
                if let Some(l) = doc.get_mut(lab) {
                    if let Some(DgtAttr::GeomTolerance(ref mut data)) = l.dgt {
                        apply_all_around_over(data, input.is_all_around, input.is_all_over);
                    }
                }
                let _ = geom_tol_subtype(&input.type_name);
                lab
            }
            GdtEntKind::DraughtingCallout
            | GdtEntKind::AnnotationOccurrence
            | GdtEntKind::TessellatedAnnotationOccurrence => {
                // Presentation-only PMI is handled in `ReadGDTs` (`cxx:5498-5528`).
                return None;
            }
        };

        if let Some(ref sem) = input.semantic_name {
            doc.set_name(gdtl, sem.clone());
        }
        self.gdt_map.insert(input.ent_id, gdtl);

        // `readDatumsAP242` (`cxx:4469`).
        let _ = self.read_datums_ap242(doc, input.ent_id, gdtl);

        Some(gdtl)
    }
}

fn apply_all_around_over(data: &mut GeomToleranceData, all_around: bool, all_over: bool) {
    // XCAFDimTolObjects_GeomToleranceModif_All_Around / All_Over
    // (`cxx:4452-4459`). Stored as modifier codes 100/101 until full
    // GeomToleranceModif enum grows those variants.
    if all_around {
        data.modifiers.push(100);
    } else if all_over {
        data.modifiers.push(101);
    }
}
