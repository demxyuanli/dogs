//! `setDimObjectToXCAF` (`STEPCAFControl_Reader.cxx:4490-4998`).

use crate::step::construct::scale_measure_value;
use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};
use crate::step_caf_control::gdt_property::{
    get_dim_modifiers, get_dim_qualifier_type, get_dim_type, DimensionType,
};
use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, DimensionData};
use crate::xcaf_doc::XcafDocument;

use super::annotation::read_annotation;
use super::super::CafReader;

/// Values collected for a dimension object before `SetObject` (`cxx:4775-`).
#[derive(Debug, Clone, Default)]
pub struct DimObjectInput {
    pub values: Vec<f64>,
    pub type_name: Option<String>,
    pub qualifier_name: Option<String>,
    pub modifier_descriptions: Vec<String>,
    pub descriptions: Vec<(String, String)>,
    pub is_plus_minus: bool,
    pub ent_id: usize,
}

/// Collect dimension measure / qualifier graph (`cxx:4523-4773`).
pub fn collect_dim_object_input(idx: &GdtEntityIndex, ent_id: usize) -> DimObjectInput {
    let mut input = DimObjectInput {
        ent_id,
        ..Default::default()
    };
    if let Some(ty) = idx.type_name(ent_id) {
        input.type_name = Some(ty.to_string());
    }

    for &sharer in idx.sharings_of(ent_id) {
        let Some(sty) = idx.type_name(sharer).map(type_upper) else {
            continue;
        };
        if sty.contains("PLUS_MINUS_TOLERANCE") {
            input.is_plus_minus = true;
            // ToleranceValue range (`cxx:4700-4763`) — measure + UnitContext.
            for &shared in idx.shareds_of(sharer) {
                collect_plus_minus_bounds(idx, shared, &mut input);
            }
            continue;
        }
        if !sty.contains("DIMENSIONAL_CHARACTERISTIC_REPRESENTATION") {
            continue;
        }
        for &repr in idx.shareds_of(sharer) {
            if !idx.is_kind_of(repr, |t| {
                let u = type_upper(t);
                u.contains("SHAPE_DIMENSION_REPRESENTATION") || u.contains("REPRESENTATION")
            }) {
                continue;
            }
            collect_repr_items(idx, repr, &mut input);
        }
        for &repr in idx.sharings_of(sharer) {
            collect_repr_items(idx, repr, &mut input);
        }
    }
    input
}

fn collect_plus_minus_bounds(idx: &GdtEntityIndex, ent: usize, input: &mut DimObjectInput) {
    let ty = idx.type_name(ent).map(type_upper).unwrap_or_default();
    if ty.contains("TOLERANCE_VALUE") || ty.contains("MEASURE") || ty.contains("REPR_ITEM") {
        if let Some(v) = read_measure_value_scaled(idx, ent) {
            input.values.push(v);
        }
    }
    for &s in idx.shareds_of(ent) {
        if let Some(v) = read_measure_value_scaled(idx, s) {
            input.values.push(v);
        }
    }
}

fn collect_repr_items(idx: &GdtEntityIndex, repr: usize, input: &mut DimObjectInput) {
    let item_ids: Vec<usize> = if let Some(rec) = idx.records.get(&repr) {
        let mut ids = crate::step::dim_tol::parse_util::ref_or_list(
            rec.args.get(1).map(String::as_str),
        );
        if ids.is_empty() {
            ids = idx.shareds_of(repr).to_vec();
        }
        ids
    } else {
        idx.shareds_of(repr).to_vec()
    };

    for item in item_ids {
        let Some(ity) = idx.type_name(item).map(type_upper) else {
            continue;
        };
        if ity.contains("MEASURE_WITH_UNIT") || ity.contains("REPR_ITEM_AND") {
            if let Some(v) = read_measure_value_scaled(idx, item) {
                let name = idx
                    .records
                    .get(&item)
                    .and_then(|r| r.args.first())
                    .map(|s| crate::step::dim_tol::parse_util::req_str(Some(s.as_str())))
                    .unwrap_or_default();
                if name.to_ascii_lowercase().contains("upper") {
                    if input.values.len() < 2 {
                        input.values.push(v);
                    } else {
                        input.values[1] = v;
                    }
                } else if input.values.is_empty() {
                    input.values.push(v);
                } else {
                    input.values.push(v);
                }
            }
        } else if ity.contains("QUALIFIED_REPRESENTATION_ITEM") {
            for &q in idx.shareds_of(item) {
                if let Some(rec) = idx.records.get(&q) {
                    if let Some(n) = rec.args.first() {
                        let name = crate::step::dim_tol::parse_util::req_str(Some(n.as_str()));
                        if !name.is_empty() {
                            input.qualifier_name = Some(name);
                        }
                    }
                }
            }
        } else if ity.contains("DESCRIPTIVE_REPRESENTATION_ITEM") {
            if let Some(rec) = idx.records.get(&item) {
                let desc = crate::step::dim_tol::parse_util::req_str(
                    rec.args.get(1).map(String::as_str),
                );
                let name = crate::step::dim_tol::parse_util::req_str(
                    rec.args.first().map(String::as_str),
                );
                input.descriptions.push((desc, name));
            }
        }
    }
}

fn read_measure_value_scaled(idx: &GdtEntityIndex, item: usize) -> Option<f64> {
    let raw = read_measure_value(idx, item)?;
    Some(scale_measure_value(&idx.records, item, raw, 1.0))
}

fn read_measure_value(idx: &GdtEntityIndex, item: usize) -> Option<f64> {
    let rec = idx.records.get(&item)?;
    for a in &rec.args {
        let t = a.trim();
        if let Ok(v) = t.parse::<f64>() {
            return Some(v);
        }
    }
    for (_, margs) in &rec.members {
        for a in margs {
            if let Ok(v) = a.trim().parse::<f64>() {
                return Some(v);
            }
        }
    }
    for &r in idx.shareds_of(item) {
        if let Some(v) = read_measure_value(idx, r) {
            return Some(v);
        }
    }
    None
}

impl CafReader {
    /// Apply resolved dimension values onto an existing dimension label
    /// (`cxx:4775-4998` SetObject arm).
    pub fn set_dim_object_to_xcaf(
        &mut self,
        doc: &mut XcafDocument,
        dim_l: usize,
        input: &DimObjectInput,
    ) -> bool {
        if input.values.is_empty() || input.values[0] < 0.0 {
            return false;
        }

        let mut data = DimensionData::default();
        data.values = normalize_dim_values(&input.values, input.is_plus_minus);

        if let Some(ref name) = input.type_name {
            if let Some(ty) = get_dim_type(name) {
                data.dim_type = dim_type_code(ty);
            }
        }
        if let Some(ref q) = input.qualifier_name {
            if let Some(qual) = get_dim_qualifier_type(q) {
                data.qualifiers.push(format!("{qual:?}"));
            }
        }
        let mods = get_dim_modifiers(&input.modifier_descriptions);
        for m in mods {
            data.qualifiers.push(format!("{m:?}"));
        }
        for (desc, name) in &input.descriptions {
            data.description = Some(desc.clone());
            if data.name.is_none() {
                data.name = Some(name.clone());
            }
        }

        // Annotation plane / presentation (`cxx:4840-4992` via readAnnotation).
        if let Some(idx) = self.gdt_index.as_ref() {
            let ann = read_annotation(idx, input.ent_id, 1.0);
            if ann.has_plane {
                data.plane = ann.plane;
                data.text_attach = ann.text_attach;
                data.presentation_name = ann.present_name;
            }
        }

        if let Some(l) = doc.get_mut(dim_l) {
            l.dgt = Some(DgtAttr::Dimension(data));
        }
        true
    }
}

fn normalize_dim_values(values: &[f64], is_plus_minus: bool) -> Vec<f64> {
    match values.len() {
        0 => Vec::new(),
        1 => vec![values[0]],
        2 => {
            if values[1] < 0.0 {
                vec![values[0]]
            } else {
                vec![values[0], values[1]]
            }
        }
        _ => {
            let a = values[0];
            let mut b = values[1];
            let mut c = values[2];
            if !is_plus_minus {
                b = a - b;
                c -= a;
            }
            vec![a, b, c]
        }
    }
}

fn dim_type_code(ty: DimensionType) -> i32 {
    ty as i32
}
