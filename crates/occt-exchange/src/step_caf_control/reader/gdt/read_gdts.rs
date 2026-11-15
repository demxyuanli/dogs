//! `ReadGDTs` (`STEPCAFControl_Reader.cxx:5307-5532`).

use crate::step::dim_tol::GdtEntityIndex;
use crate::step_caf_control::gdt_property::DimensionType;
use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, DimensionData};
use crate::xcaf_doc::{DimTolTool, ShapeTool, XcafDocument};

use super::kind::GdtEntKind;
use super::scan::scan_gdt_entities;
use super::set_dim::{collect_dim_object_input, DimObjectInput};
use super::set_geom::{collect_geom_tol_object_input, GeomTolObjectInput};
use super::shareds::build_create_gdt_input;
use super::super::CafReader;

impl CafReader {
    /// `ReadGDTs` (`cxx:5307-5532`).
    pub fn read_gdts(&mut self, doc: &mut XcafDocument) -> bool {
        let _dgt = DimTolTool::set(doc, doc.root);

        let content = match &self.content {
            Some(c) if !c.is_empty() => c.clone(),
            _ => return true,
        };

        let idx = match GdtEntityIndex::from_content(&content) {
            Ok(i) => i,
            Err(_) => {
                // Fall back to text scan only.
                return self.read_gdts_scan_only(doc, &content);
            }
        };
        self.gdt_index = Some(idx);
        let ents = scan_gdt_entities(&content);
        let entity_labels = self.entity_labels.clone();
        let tp = self.transient_process();

        for ent in &ents {
            match ent.kind {
                GdtEntKind::DimensionalSize
                | GdtEntKind::DimensionalLocation
                | GdtEntKind::GeometricTolerance => {
                    let mut s_tool = ShapeTool::set(doc, doc.root);
                    let input = {
                        let idx = self.gdt_index.as_ref().unwrap();
                        build_create_gdt_input(
                            idx,
                            ent.id,
                            ent.kind,
                            &ent.type_name,
                            tp.as_deref(),
                            &mut s_tool,
                            doc,
                            &entity_labels,
                        )
                    };
                    if let Some(gdtl) = self.create_gdt_object_in_xcaf(doc, &input) {
                        if ent.kind == GdtEntKind::GeometricTolerance {
                            let geom_in = {
                                let idx = self.gdt_index.as_ref().unwrap();
                                collect_geom_tol_object_input(idx, ent.id, &ent.type_name)
                            };
                            let _ = self.set_geom_tol_object_to_xcaf(doc, gdtl, &geom_in);
                        } else {
                            let dim_in = {
                                let idx = self.gdt_index.as_ref().unwrap();
                                collect_dim_object_input(idx, ent.id)
                            };
                            let _ = self.set_dim_object_to_xcaf(doc, gdtl, &dim_in);
                        }
                    }
                }
                GdtEntKind::DraughtingCallout
                | GdtEntKind::AnnotationOccurrence
                | GdtEntKind::TessellatedAnnotationOccurrence => {
                    // Presentation PMI (`cxx:5349-5528`).
                    let has_shapes = self
                        .gdt_index
                        .as_ref()
                        .map(|idx| presentation_has_shapes(idx, ent.id))
                        .unwrap_or(false);
                    let _ = self.create_presentation_dimension_stub(doc, ent.id, has_shapes);
                }
            }
        }
        true
    }

    fn read_gdts_scan_only(&mut self, doc: &mut XcafDocument, content: &str) -> bool {
        let ents = scan_gdt_entities(content);
        for ent in &ents {
            match ent.kind {
                GdtEntKind::DimensionalSize
                | GdtEntKind::DimensionalLocation
                | GdtEntKind::GeometricTolerance => {
                    let input = super::create::CreateGdtInput {
                        ent_id: ent.id,
                        kind: Some(ent.kind),
                        type_name: ent.type_name.clone(),
                        ..Default::default()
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
                            let _ = self.set_dim_object_to_xcaf(doc, gdtl, &DimObjectInput::default());
                        }
                    }
                }
                GdtEntKind::DraughtingCallout
                | GdtEntKind::AnnotationOccurrence
                | GdtEntKind::TessellatedAnnotationOccurrence => {
                    let _ = self.create_presentation_dimension_stub(doc, ent.id, false);
                }
            }
        }
        true
    }

    /// XCAF arm for presentation-only common/dimension labels (`cxx:5498-5528`).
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

fn presentation_has_shapes(idx: &GdtEntityIndex, ent_id: usize) -> bool {
    // DraughtingModelItemAssociation / GISU identified items (`cxx:5349-5440`).
    for &sharer in idx.sharings_of(ent_id) {
        if let Some(gisu) = idx.gisus.get(&sharer) {
            if !gisu.identified_item.is_empty() {
                return true;
            }
        }
        if idx.dmias.contains_key(&sharer)
            || idx.is_kind(sharer, "DRAUGHTING_MODEL_ITEM_ASSOCIATION")
        {
            return true;
        }
    }
    for &shared in idx.shareds_of(ent_id) {
        if idx
            .gisus
            .get(&shared)
            .map(|g| !g.identified_item.is_empty())
            == Some(true)
        {
            return true;
        }
    }
    false
}
