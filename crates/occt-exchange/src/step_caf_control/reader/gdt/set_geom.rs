//! `setGeomTolObjectToXCAF` (`STEPCAFControl_Reader.cxx:5112-5303`).

use crate::step::construct::scale_measure_value;
use crate::step::dim_tol::{parse_util::type_upper, GdtEntityIndex};
use crate::xcaf_doc::attrs::dim_tol::{DgtAttr, GeomToleranceData};
use crate::xcaf_doc::XcafDocument;

use super::annotation::read_annotation;
use super::kind::{get_tol_type, geom_tol_subtype, tol_type_code};
use super::super::CafReader;

/// Values for a geom-tolerance object before `SetObject` (`cxx:5132-5302`).
#[derive(Debug, Clone, Default)]
pub struct GeomTolObjectInput {
    pub type_name: String,
    pub member_type: i32,
    pub value: Option<f64>,
    pub modifiers: Vec<i32>,
    pub max_value_modifier: Option<f64>,
    pub zone_modif: Option<i32>,
    pub zone_modif_value: Option<f64>,
    pub type_of_value: Option<i32>,
    pub ent_id: usize,
}

/// Collect magnitude / zone / modifiers (`cxx:5135-5298`).
pub fn collect_geom_tol_object_input(
    idx: &GdtEntityIndex,
    ent_id: usize,
    type_name: &str,
) -> GeomTolObjectInput {
    let mut input = GeomTolObjectInput {
        type_name: type_name.to_string(),
        ent_id,
        ..Default::default()
    };

    if let Some(gt) = idx.geometric_tolerances.get(&ent_id) {
        if let Some(mag) = gt.magnitude {
            input.value = read_measure_value_scaled(idx, mag);
        }
        for (i, _) in gt.modifiers.iter().enumerate() {
            input.modifiers.push(i as i32);
        }
        if let Some(max) = gt.maximum_upper_tolerance {
            input.max_value_modifier = read_measure_value_scaled(idx, max);
        }
    }

    for &sharer in idx.sharings_of(ent_id) {
        let Some(sty) = idx.type_name(sharer).map(type_upper) else {
            continue;
        };
        if sty == "TOLERANCE_ZONE" || sty.contains("ZONE_DEFINITION") {
            if let Some(tz) = idx.tolerance_zones.get(&sharer) {
                if let Some(form) = tz.form {
                    if let Some(f) = idx.tolerance_zone_forms.get(&form) {
                        let n = f.name.to_ascii_lowercase();
                        if n.contains("diameter") {
                            input.type_of_value = Some(1);
                        } else if n.contains("cylindrical") {
                            input.zone_modif = Some(1);
                        }
                    }
                }
            }
            // Projected / runout zone values with UnitContext (`cxx:5220-5285`).
            for &item in idx.shareds_of(sharer) {
                if let Some(v) = read_measure_value_scaled(idx, item) {
                    input.zone_modif_value = Some(v);
                    break;
                }
            }
        }
        if sty.contains("MAXIMUM_TOLERANCE") || sty.contains("UNEQUALLY_DISPOSED") {
            for &r in idx.shareds_of(sharer) {
                if let Some(v) = read_measure_value_scaled(idx, r) {
                    input.max_value_modifier = Some(v);
                    break;
                }
            }
        }
    }

    for tz in idx.tolerance_zones.values() {
        if tz.defining_tolerance.contains(&ent_id) {
            if let Some(form) = tz.form {
                if let Some(f) = idx.tolerance_zone_forms.get(&form) {
                    if f.name.to_ascii_lowercase().contains("diameter") {
                        input.type_of_value = Some(1);
                    }
                }
            }
        }
    }

    input
}

fn read_measure_value_scaled(idx: &GdtEntityIndex, item: usize) -> Option<f64> {
    let raw = read_measure_value(idx, item)?;
    Some(scale_measure_value(&idx.records, item, raw, 1.0))
}

fn read_measure_value(idx: &GdtEntityIndex, item: usize) -> Option<f64> {
    let rec = idx.records.get(&item)?;
    for a in &rec.args {
        if let Ok(v) = a.trim().parse::<f64>() {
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
    /// Apply resolved geom-tolerance fields onto an existing label
    /// (`cxx:5112-5303`).
    pub fn set_geom_tol_object_to_xcaf(
        &mut self,
        doc: &mut XcafDocument,
        tol_l: usize,
        input: &GeomTolObjectInput,
    ) -> bool {
        let subtype = geom_tol_subtype(&input.type_name);
        let Some(ty) = get_tol_type(subtype, input.member_type) else {
            return false;
        };

        let mut data = match doc.get(tol_l).and_then(|l| l.dgt.clone()) {
            Some(DgtAttr::GeomTolerance(d)) => d,
            _ => GeomToleranceData::default(),
        };
        data.tol_type = tol_type_code(ty);
        if let Some(v) = input.value {
            data.values = vec![v];
        }
        data.modifiers.extend_from_slice(&input.modifiers);
        if let Some(m) = input.max_value_modifier {
            data.modifiers.push(-1);
            data.values.push(m);
        }
        if let Some(z) = input.zone_modif_value {
            data.values.push(z);
        }
        let _ = input.zone_modif;
        let _ = input.type_of_value;

        // readAnnotation presentation (`cxx:5301`).
        if let Some(idx) = self.gdt_index.as_ref() {
            let ann = read_annotation(idx, input.ent_id, 1.0);
            if ann.has_plane {
                data.plane = ann.plane;
                data.text_attach = ann.text_attach;
                data.presentation_name = ann.present_name;
            }
        }

        if let Some(l) = doc.get_mut(tol_l) {
            l.dgt = Some(DgtAttr::GeomTolerance(data));
        }
        true
    }
}
