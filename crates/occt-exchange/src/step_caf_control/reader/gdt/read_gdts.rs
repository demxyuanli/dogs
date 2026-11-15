//! `ReadGDTs` (`STEPCAFControl_Reader.cxx:5307-5532`).

use crate::step_caf_control::gdt_property::DimensionType;
use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, DimensionData};
use crate::xcaf_doc::{DimTolTool, XcafDocument};

use super::create::CreateGdtInput;
use super::kind::GdtEntKind;
use super::scan::scan_gdt_entities;
use super::set_dim::DimObjectInput;
use super::set_geom::GeomTolObjectInput;
use super::super::CafReader;

impl CafReader {
    /// `ReadGDTs` (`cxx:5307-5532`).
    ///
    /// Iterates GDT-related STEP records (text scan stand-in for
    /// `aModel->NbEntities` + `IsKind`). Typed entity construction and
    /// TransientProcess shape binding remain UNPORTED where cited.
    pub fn read_gdts(&mut self, doc: &mut XcafDocument) -> bool {
        let _dgt = DimTolTool::set(doc, doc.root);

        let content = match &self.content {
            Some(c) if !c.is_empty() => c.clone(),
            _ => {
                // No model text: still succeed like an empty entity loop.
                return true;
            }
        };

        let ents = scan_gdt_entities(&content);
        for ent in &ents {
            match ent.kind {
                GdtEntKind::DimensionalSize
                | GdtEntKind::DimensionalLocation
                | GdtEntKind::GeometricTolerance => {
                    // `createGDTObjectInXCAF` (`cxx:5336`).
                    // Shape labels require GISU + TransferBRep — UNPORTED
                    // (STEPCAFControl_Reader.cxx:3914-4410).
                    let input = CreateGdtInput {
                        ent_id: ent.id,
                        kind: Some(ent.kind),
                        type_name: ent.type_name.clone(),
                        semantic_name: None,
                        shape_labels_1: Vec::new(),
                        shape_labels_2: Vec::new(),
                        is_all_around: false,
                        is_all_over: false,
                    };
                    if let Some(gdtl) = self.create_gdt_object_in_xcaf(doc, &input) {
                        if ent.kind == GdtEntKind::GeometricTolerance {
                            let _ = self.set_geom_tol_object_to_xcaf(
                                doc,
                                gdtl,
                                &GeomTolObjectInput {
                                    type_name: ent.type_name.clone(),
                                    ..Default::default()
                                },
                            );
                        } else {
                            let _ = self.set_dim_object_to_xcaf(
                                doc,
                                gdtl,
                                &DimObjectInput::default(),
                            );
                        }
                    }
                }
                GdtEntKind::DraughtingCallout
                | GdtEntKind::AnnotationOccurrence
                | GdtEntKind::TessellatedAnnotationOccurrence => {
                    // Presentation PMI without semantic GDT (`cxx:5349-5528`).
                    // UNPORTED: DraughtingModelItemAssociation / collectShapeAspect /
                    // readPMIPresentation / AnnotationPlane
                    // (STEPCAFControl_Reader.cxx:5349-5528).
                    let _ = self.create_presentation_dimension_stub(doc, ent.id, false);
                }
            }
        }
        true
    }

    /// XCAF arm for presentation-only common/dimension labels (`cxx:5498-5528`).
    ///
    /// Called when presentation geometry is available; without WS binders the
    /// shape sequence is empty -> Common_label.
    pub fn create_presentation_dimension_stub(
        &mut self,
        doc: &mut XcafDocument,
        ent_id: usize,
        has_shapes: bool,
    ) -> Option<usize> {
        let dgt = DimTolTool::set(doc, doc.root);
        let gdtl = dgt.add_dimension(doc);
        self.gdt_map.insert(ent_id, gdtl);
        dgt.lock(doc, gdtl);

        let mut data = DimensionData::default();
        let name = if !has_shapes {
            data.dim_type = DimensionType::CommonLabel as i32;
            "DGT:Common_label"
        } else {
            data.dim_type = DimensionType::LocationNone as i32;
            // DimensionPresentation — not in DimensionType enum subset;
            // LocationNone stands in until the enum grows that variant.
            "DGT:Dimension"
        };
        doc.set_name(gdtl, name);
        dgt.set_dimension_sequences(doc, &[], &[], gdtl);
        if let Some(l) = doc.get_mut(gdtl) {
            l.dgt = Some(DgtAttr::Dimension(data));
        }
        Some(gdtl)
    }
}
