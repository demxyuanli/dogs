//! `setDatumToXCAF` / `readDatumsAP242`
//! (`STEPCAFControl_Reader.cxx:3328-3854`).

use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};
use crate::step_caf_control::gdt_property::get_datum_target_type;
use crate::xcaf_doc::{DimTolTool, ShapeTool, XcafDocument};

use super::shareds::{collect_shape_aspect, get_shape_label};
use super::super::CafReader;

#[derive(Debug, Clone, Default)]
pub struct DatumToXcafInput {
    pub ent_id: usize,
    pub name: Option<String>,
    pub description: Option<String>,
    pub identification: Option<String>,
    pub position: i32,
    pub shape_labels: Vec<usize>,
    pub datum_target_description: Option<String>,
    pub is_datum_target: bool,
    pub datum_target_number: i32,
}

impl CafReader {
    /// XCAF create/link of `setDatumToXCAF` (`cxx:3588-3653`).
    pub fn set_datum_to_xcaf(
        &mut self,
        doc: &mut XcafDocument,
        gdtl: usize,
        input: &DatumToXcafInput,
    ) -> bool {
        let dgt = DimTolTool::set(doc, doc.root);
        let dat_l = dgt.add_datum(
            doc,
            input.name.clone(),
            input.description.clone(),
            input.identification.clone(),
        );
        self.gdt_map.insert(input.ent_id, dat_l);
        dgt.lock(doc, dat_l);
        dgt.set_datum_to_shapes(doc, &input.shape_labels, dat_l);
        dgt.set_datum_to_geom_tol(doc, dat_l, gdtl);

        if input.is_datum_target {
            if let Some(ref desc) = input.datum_target_description {
                let _ = get_datum_target_type(desc);
            }
            let _ = input.datum_target_number;
            let _ = input.position;
        }
        true
    }

    /// Collect phase of `setDatumToXCAF` (`cxx:3348-3586`).
    pub fn collect_datum_to_xcaf_input(
        &mut self,
        doc: &mut XcafDocument,
        datum_id: usize,
        position: i32,
    ) -> Option<DatumToXcafInput> {
        let idx = self.gdt_index.as_ref()?;
        let datum = idx.datums.get(&datum_id)?.clone();
        let mut sas = Vec::new();
        for &sharer in idx.sharings_of(datum_id) {
            if let Some(sar) = idx.shape_aspect_relationships.get(&sharer) {
                if let Some(relating) = sar.relating_shape_aspect {
                    collect_shape_aspect(idx, relating, &mut sas);
                }
            }
        }

        let entity_labels = self.entity_labels.clone();
        let tp = self.transient_process();
        let mut s_tool = ShapeTool::set(doc, doc.root);
        let mut shape_labels = Vec::new();
        let mut is_datum_target = false;
        let mut datum_target_description = None;
        let mut datum_target_number = 0;

        for &sa in &sas {
            let ty = idx.type_name(sa).map(type_upper).unwrap_or_default();
            if ty == "DATUM_TARGET" || ty == "PLACED_DATUM_TARGET_FEATURE" {
                is_datum_target = true;
                if let Some(dt) = idx.datum_targets.get(&sa) {
                    datum_target_description = dt.description.clone();
                    datum_target_number = dt.target_id.parse().unwrap_or(0);
                }
                // Target SRWP / FeatureForDT (`cxx:3403-3586`) UNPORTED without
                // ShapeRepresentationWithParameters + StepToGeom.
                continue;
            }
            for &sharer in idx.sharings_of(sa) {
                if let Some(gisu) = idx.gisus.get(&sharer) {
                    for &item in &gisu.identified_item {
                        if let Some(l) = get_shape_label(
                            idx,
                            item,
                            tp.as_deref(),
                            &mut s_tool,
                            doc,
                            &entity_labels,
                        ) {
                            shape_labels.push(l);
                        }
                    }
                }
            }
        }

        Some(DatumToXcafInput {
            ent_id: datum_id,
            name: Some(datum.name),
            description: datum.description,
            identification: Some(datum.identification),
            position,
            shape_labels,
            datum_target_description,
            is_datum_target,
            datum_target_number,
        })
    }

    /// `readDatumsAP242` (`cxx:3660-3854`).
    pub fn read_datums_ap242(
        &mut self,
        doc: &mut XcafDocument,
        ent_id: usize,
        gdtl: usize,
    ) -> bool {
        let Some(idx) = self.gdt_index.clone() else {
            return true;
        };

        let mut position_counter = 0i32;
        for &shared in idx.shareds_of(ent_id) {
            let Some(ds) = idx.datum_systems.get(&shared).cloned() else {
                continue;
            };
            // GISU axis (`cxx:3678-3704`) — MakeAxis2Placement UNPORTED.
            for &drc_id in &ds.constituents {
                position_counter += 1;
                // Modifiers (`cxx:3716-3761`) UNPORTED without CaseNumber decode.
                if let Some(drc) = idx.datum_ref_compartments.get(&drc_id) {
                    if let Some(base) = drc.base {
                        if idx.datums.contains_key(&base) {
                            if let Some(input) =
                                self.collect_datum_to_xcaf_input(doc, base, position_counter)
                            {
                                let _ = self.set_datum_to_xcaf(doc, gdtl, &input);
                            }
                        }
                    }
                }
                for &shared_drc in idx.shareds_of(drc_id) {
                    if idx.datums.contains_key(&shared_drc) {
                        if let Some(input) =
                            self.collect_datum_to_xcaf_input(doc, shared_drc, position_counter)
                        {
                            let _ = self.set_datum_to_xcaf(doc, gdtl, &input);
                        }
                    } else if idx.datum_ref_compartments.contains_key(&shared_drc)
                        || idx.is_kind(shared_drc, "DATUM_REFERENCE_ELEMENT")
                    {
                        if let Some(dre) = idx.datum_ref_compartments.get(&shared_drc) {
                            if let Some(base) = dre.base {
                                if idx.datums.contains_key(&base) {
                                    if let Some(input) = self
                                        .collect_datum_to_xcaf_input(doc, base, position_counter)
                                    {
                                        let _ = self.set_datum_to_xcaf(doc, gdtl, &input);
                                    }
                                }
                            }
                        }
                        for &inner in idx.shareds_of(shared_drc) {
                            if idx.datums.contains_key(&inner) {
                                if let Some(input) =
                                    self.collect_datum_to_xcaf_input(doc, inner, position_counter)
                                {
                                    let _ = self.set_datum_to_xcaf(doc, gdtl, &input);
                                }
                            }
                        }
                    }
                }
            }
        }
        let _ = idx;
        true
    }
}

#[allow(dead_code)]
fn _ty(_: &GdtEntityIndex) {}
