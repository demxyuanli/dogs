//! `setDatumToXCAF` / `readDatumsAP242`
//! (`STEPCAFControl_Reader.cxx:3328-3854`).

use occt_core::gp::GpAx2;

use crate::step::construct::{scale_measure_value, UnitContext};
use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};
use crate::step_caf_control::gdt_property::{
    datum_target_type_code, get_datum_target_type, DatumTargetType,
};
use crate::xcaf_doc::attrs::dim_tol::{DatumData, DgtAttr};
use crate::xcaf_doc::{DimTolTool, ShapeTool, XcafDocument};

use super::annotation::read_annotation;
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
    pub datum_target_length: Option<f64>,
    pub datum_target_width: Option<f64>,
    pub datum_target_axis: Option<GpAx2>,
    pub datum_target_type: i32,
    pub modifiers: Vec<i32>,
    pub modifier_with_value: Option<(i32, f64)>,
}

/// Decoded `DatumReferenceModifier` CaseNumber (`cxx:3727-3760`).
#[derive(Debug, Clone, Default)]
pub struct DatumRefModifiers {
    pub simple: Vec<i32>,
    pub with_value: Option<(i32, f64)>,
}

/// `CaseNumber` decode for DATUM_REFERENCE_MODIFIER select
/// (`cxx:3727` Case 2 = simple, `cxx:3733` Case 1 = with value).
pub fn decode_datum_reference_modifiers(
    idx: &GdtEntityIndex,
    modifier_ids: &[usize],
    local_length: f64,
) -> DatumRefModifiers {
    let mut out = DatumRefModifiers::default();
    for &mid in modifier_ids {
        let Some(rec) = idx.records.get(&mid) else {
            continue;
        };
        let ty = type_upper(&rec.type_name);
        // CaseNumber == 2: SIMPLE_DATUM_REFERENCE_MODIFIER member (`cxx:3727`).
        if ty.contains("SIMPLE_DATUM_REFERENCE_MODIFIER")
            || (!rec.members.is_empty()
                && rec
                    .members
                    .iter()
                    .any(|(t, _)| type_upper(t).contains("SIMPLE_DATUM_REFERENCE_MODIFIER")))
        {
            let val = rec
                .args
                .first()
                .and_then(|a| a.trim().trim_matches('.').parse::<i32>().ok())
                .or_else(|| {
                    rec.members
                        .iter()
                        .find(|(t, _)| type_upper(t).contains("SIMPLE"))
                        .and_then(|(_, a)| a.first())
                        .and_then(|s| s.trim().trim_matches('.').parse().ok())
                })
                .unwrap_or(0);
            out.simple.push(val);
            continue;
        }
        // CaseNumber == 1: DATUM_REFERENCE_MODIFIER_WITH_VALUE (`cxx:3733`).
        if ty.contains("WITH_VALUE")
            || ty.contains("DATUM_REFERENCE_MODIFIER_WITH_VALUE")
            || rec
                .members
                .iter()
                .any(|(t, _)| type_upper(t).contains("WITH_VALUE"))
        {
            let mod_type = rec
                .args
                .first()
                .and_then(|a| a.trim().trim_matches('.').parse::<i32>().ok())
                .unwrap_or(0)
                + 1; // `cxx:3738-3739` ModifierType() + 1
            let mut raw = None;
            let mut unit_id = None;
            for a in &rec.args {
                if let Ok(v) = a.trim().parse::<f64>() {
                    raw = Some(v);
                } else if let Some(u) = crate::step::dim_tol::parse_util::opt_ref(Some(a.as_str()))
                {
                    unit_id = Some(u);
                }
            }
            // Nested measure entity.
            for &shared in idx.shareds_of(mid) {
                if raw.is_none() {
                    if let Some(v) = read_raw_measure(idx, shared) {
                        raw = Some(v);
                        unit_id = unit_id.or(Some(shared));
                    }
                }
            }
            if let Some(v) = raw {
                let factor = if let Some(uid) = unit_id {
                    let mut ctx = UnitContext::default();
                    if ctx.compute_factors_named_unit(&idx.records, uid, local_length) == 0
                        && ctx.has_length()
                        && ctx.length_factor() > 0.0
                    {
                        ctx.length_factor()
                    } else {
                        UnitContext::factor_for_measure(&idx.records, uid, local_length, false)
                    }
                } else {
                    1.0
                };
                out.with_value = Some((mod_type, v * factor));
            }
        }
    }
    out
}

fn read_raw_measure(idx: &GdtEntityIndex, item: usize) -> Option<f64> {
    let rec = idx.records.get(&item)?;
    for a in &rec.args {
        if let Ok(v) = a.trim().parse::<f64>() {
            return Some(v);
        }
        if let Some(open) = a.find('(') {
            if let Some(close) = a.rfind(')') {
                if let Ok(v) = a[open + 1..close].trim().parse::<f64>() {
                    return Some(v);
                }
            }
        }
    }
    for (_, margs) in &rec.members {
        for a in margs {
            if let Ok(v) = a.trim().parse::<f64>() {
                return Some(v);
            }
        }
    }
    None
}

/// SRWP / FeatureForDT parameters (`cxx:3510-3581`).
#[derive(Debug, Clone, Default)]
pub struct DatumTargetParams {
    pub length: Option<f64>,
    pub width: Option<f64>,
    pub axis: Option<GpAx2>,
    pub valid: bool,
}

pub fn collect_datum_target_srwp(
    idx: &GdtEntityIndex,
    target_id: usize,
    local_length: f64,
) -> DatumTargetParams {
    let mut out = DatumTargetParams::default();
    // PropertyDefinition sharings (`cxx:3513-3518`).
    for &sharer in idx.sharings_of(target_id) {
        if !idx.is_kind(sharer, "PROPERTY_DEFINITION") {
            continue;
        }
        for &sdr in idx.sharings_of(sharer) {
            if !idx.is_kind(sdr, "SHAPE_DEFINITION_REPRESENTATION") {
                continue;
            }
            // UsedRepresentation (`cxx:3529`).
            let repr_ids: Vec<usize> = if let Some(rec) = idx.records.get(&sdr) {
                crate::step::dim_tol::parse_util::ref_or_list(rec.args.get(1).map(String::as_str))
            } else {
                idx.shareds_of(sdr).to_vec()
            };
            for rid in repr_ids {
                let ty = idx.type_name(rid).map(type_upper).unwrap_or_default();
                if !ty.contains("SHAPE_REPRESENTATION_WITH_PARAMETERS")
                    && !ty.contains("REPRESENTATION")
                {
                    continue;
                }
                out.valid = true;
                let items: Vec<usize> = if let Some(rec) = idx.records.get(&rid) {
                    let mut ids = crate::step::dim_tol::parse_util::ref_or_list(
                        rec.args.get(1).map(String::as_str),
                    );
                    if ids.is_empty() {
                        ids = idx.shareds_of(rid).to_vec();
                    }
                    ids
                } else {
                    idx.shareds_of(rid).to_vec()
                };
                for item in items {
                    let ity = idx.type_name(item).map(type_upper).unwrap_or_default();
                    if ity.contains("AXIS2_PLACEMENT") {
                        if let Some(ax) =
                            super::annotation::read_annotation_plane(idx, item, local_length)
                        {
                            out.axis = Some(ax);
                        }
                    } else if ity.contains("MEASURE_WITH_UNIT") || ity.contains("REPR_ITEM_AND") {
                        if let Some(raw) = read_raw_measure(idx, item) {
                            let scaled =
                                scale_measure_value(&idx.records, item, raw, local_length);
                            let name = idx
                                .records
                                .get(&item)
                                .and_then(|r| r.args.first())
                                .map(|s| {
                                    crate::step::dim_tol::parse_util::req_str(Some(s.as_str()))
                                        .to_ascii_lowercase()
                                })
                                .unwrap_or_default();
                            if name.contains("target length") || name.contains("target diameter") {
                                out.length = Some(scaled);
                            } else {
                                out.width = Some(scaled);
                            }
                        }
                    }
                }
            }
        }
    }
    out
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

        let mut data = DatumData {
            name: input.name.clone(),
            description: input.description.clone(),
            identification: input.identification.clone(),
            position: input.position,
            is_datum_target: input.is_datum_target,
            datum_target_number: input.datum_target_number,
            datum_target_length: input.datum_target_length,
            datum_target_width: input.datum_target_width,
            datum_target_axis: input.datum_target_axis.clone(),
            datum_target_type: input.datum_target_type,
            modifiers: input.modifiers.clone(),
            modifier_with_value: input.modifier_with_value,
            ..Default::default()
        };
        if let Some(ref desc) = input.datum_target_description {
            let _ = get_datum_target_type(desc);
        }
        if let Some(idx) = self.gdt_index.as_ref() {
            let ann = read_annotation(idx, input.ent_id, 1.0);
            if ann.has_plane {
                data.plane = ann.plane;
                data.text_attach = ann.text_attach;
                data.presentation_name = ann.present_name;
            }
        }
        if let Some(l) = doc.get_mut(dat_l) {
            l.dgt = Some(DgtAttr::Datum(data));
        }
        true
    }

    /// Collect phase of `setDatumToXCAF` (`cxx:3348-3586`).
    pub fn collect_datum_to_xcaf_input(
        &mut self,
        doc: &mut XcafDocument,
        datum_id: usize,
        position: i32,
        modifiers: &DatumRefModifiers,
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
        let mut datum_target_length = None;
        let mut datum_target_width = None;
        let mut datum_target_axis = None;
        let mut datum_target_type = datum_target_type_code(DatumTargetType::Area);

        for &sa in &sas {
            let ty = idx.type_name(sa).map(type_upper).unwrap_or_default();
            if ty == "DATUM_TARGET" || ty == "PLACED_DATUM_TARGET_FEATURE" {
                is_datum_target = true;
                if let Some(dt) = idx.datum_targets.get(&sa) {
                    datum_target_description = dt.description.clone();
                    datum_target_number = dt.target_id.parse().unwrap_or(0);
                }
                if let Some(ref desc) = datum_target_description {
                    if let Some(ty) = get_datum_target_type(desc) {
                        datum_target_type = datum_target_type_code(ty);
                    }
                }
                let params = collect_datum_target_srwp(idx, sa, 1.0);
                if params.valid {
                    datum_target_length = params.length;
                    datum_target_width = params.width;
                    datum_target_axis = params.axis;
                }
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
            datum_target_length,
            datum_target_width,
            datum_target_axis,
            datum_target_type,
            modifiers: modifiers.simple.clone(),
            modifier_with_value: modifiers.with_value,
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
            // GISU axis (`cxx:3678-3704`).
            for &sharer in idx.sharings_of(shared) {
                if let Some(gisu) = idx.gisus.get(&sharer) {
                    if let Some(&item) = gisu.identified_item.first() {
                        if idx
                            .type_name(item)
                            .map(|t| type_upper(t).contains("AXIS2_PLACEMENT"))
                            .unwrap_or(false)
                        {
                            if let Some(ax) =
                                super::annotation::read_annotation_plane(&idx, item, 1.0)
                            {
                                if let Some(l) = doc.get_mut(gdtl) {
                                    if let Some(DgtAttr::GeomTolerance(ref mut data)) = l.dgt {
                                        data.axis = Some(ax);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            for &drc_id in &ds.constituents {
                position_counter += 1;
                let mods = idx
                    .datum_ref_compartments
                    .get(&drc_id)
                    .map(|d| {
                        decode_datum_reference_modifiers(&idx, &d.modifiers, 1.0)
                    })
                    .unwrap_or_default();
                if let Some(drc) = idx.datum_ref_compartments.get(&drc_id) {
                    if let Some(base) = drc.base {
                        if idx.datums.contains_key(&base) {
                            if let Some(input) =
                                self.collect_datum_to_xcaf_input(doc, base, position_counter, &mods)
                            {
                                let _ = self.set_datum_to_xcaf(doc, gdtl, &input);
                            }
                        }
                    }
                }
                for &shared_drc in idx.shareds_of(drc_id) {
                    if idx.datums.contains_key(&shared_drc) {
                        if let Some(input) = self.collect_datum_to_xcaf_input(
                            doc,
                            shared_drc,
                            position_counter,
                            &mods,
                        ) {
                            let _ = self.set_datum_to_xcaf(doc, gdtl, &input);
                        }
                    } else if idx.datum_ref_compartments.contains_key(&shared_drc)
                        || idx.is_kind(shared_drc, "DATUM_REFERENCE_ELEMENT")
                    {
                        let elem_mods = idx
                            .datum_ref_compartments
                            .get(&shared_drc)
                            .map(|d| {
                                decode_datum_reference_modifiers(&idx, &d.modifiers, 1.0)
                            })
                            .unwrap_or_else(|| mods.clone());
                        if let Some(dre) = idx.datum_ref_compartments.get(&shared_drc) {
                            if let Some(base) = dre.base {
                                if idx.datums.contains_key(&base) {
                                    if let Some(input) = self.collect_datum_to_xcaf_input(
                                        doc,
                                        base,
                                        position_counter,
                                        &elem_mods,
                                    ) {
                                        let _ = self.set_datum_to_xcaf(doc, gdtl, &input);
                                    }
                                }
                            }
                        }
                        for &inner in idx.shareds_of(shared_drc) {
                            if idx.datums.contains_key(&inner) {
                                if let Some(input) = self.collect_datum_to_xcaf_input(
                                    doc,
                                    inner,
                                    position_counter,
                                    &elem_mods,
                                ) {
                                    let _ = self.set_datum_to_xcaf(doc, gdtl, &input);
                                }
                            }
                        }
                    }
                }
            }
        }
        true
    }
}
