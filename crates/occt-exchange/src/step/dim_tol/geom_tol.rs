//! Thin `StepDimTol_GeometricTolerance*` tables.

use super::parse_util::{opt_ref, opt_str, ref_or_list, req_str, type_upper};
use super::super::transfer::Record;

#[derive(Debug, Clone, Default)]
pub struct GeometricTolerance {
    pub id: usize,
    pub type_name: String,
    pub name: String,
    pub description: Option<String>,
    pub magnitude: Option<usize>,
    pub toleranced_shape_aspect: Option<usize>,
    pub datum_system: Vec<usize>,
    pub modifiers: Vec<usize>,
    pub maximum_upper_tolerance: Option<usize>,
    pub unequally_disposed_value: Option<usize>,
}

impl GeometricTolerance {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        if !is_geometric_tolerance_type(&rec.type_name) && rec.members.is_empty() {
            return None;
        }
        if !rec.members.is_empty() {
            return from_complex(id, rec);
        }
        let u = type_upper(&rec.type_name);
        let mut ent = Self {
            id,
            type_name: rec.type_name.clone(),
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            magnitude: opt_ref(rec.args.get(2).map(String::as_str)),
            toleranced_shape_aspect: opt_ref(rec.args.get(3).map(String::as_str)),
            ..Default::default()
        };
        if u.contains("WITH_DATUM_REFERENCE") || u.contains("WTH_DAT_REF") {
            ent.datum_system = ref_or_list(rec.args.get(4).map(String::as_str));
        }
        if u.contains("WITH_MODIFIERS") || u.contains("WTH_MOD") {
            let idx = if ent.datum_system.is_empty() { 4 } else { 5 };
            ent.modifiers = ref_or_list(rec.args.get(idx).map(String::as_str));
        }
        if u.contains("MAXIMUM_TOLERANCE") || u.contains("MAX_TOL") {
            ent.maximum_upper_tolerance = opt_ref(rec.args.get(4).map(String::as_str));
        }
        if u.contains("UNEQUALLY_DISPOSED") || u.contains("UNEQ_DIS") {
            ent.unequally_disposed_value = opt_ref(rec.args.last().map(String::as_str));
        }
        Some(ent)
    }
}

fn from_complex(id: usize, rec: &Record) -> Option<GeometricTolerance> {
    let mut ent = GeometricTolerance {
        id,
        type_name: if rec.type_name.is_empty() {
            rec.members
                .iter()
                .map(|(t, _)| t.as_str())
                .collect::<Vec<_>>()
                .join("_AND_")
        } else {
            rec.type_name.clone()
        },
        ..Default::default()
    };
    for (ty, args) in &rec.members {
        let u = type_upper(ty);
        if (u == "GEOMETRIC_TOLERANCE" || u.ends_with("_TOLERANCE")) && ent.name.is_empty() {
            ent.name = req_str(args.first().map(String::as_str));
            ent.description = opt_str(args.get(1).map(String::as_str));
            ent.magnitude = opt_ref(args.get(2).map(String::as_str));
            ent.toleranced_shape_aspect = opt_ref(args.get(3).map(String::as_str));
        }
        if u.contains("WITH_DATUM_REFERENCE") {
            if let Some(a) = args.first() {
                ent.datum_system = ref_or_list(Some(a.as_str()));
            }
        }
        if u.contains("WITH_MODIFIERS") {
            if let Some(a) = args.first() {
                ent.modifiers = ref_or_list(Some(a.as_str()));
            }
        }
        if u.contains("MAXIMUM_TOLERANCE") {
            ent.maximum_upper_tolerance = opt_ref(args.first().map(String::as_str));
        }
        if u.contains("UNEQUALLY_DISPOSED") {
            ent.unequally_disposed_value = opt_ref(args.first().map(String::as_str));
        }
    }
    if ent.name.is_empty() && ent.magnitude.is_none() {
        return None;
    }
    Some(ent)
}

pub fn is_geometric_tolerance_type(type_name: &str) -> bool {
    let u = type_upper(type_name);
    if u.contains("GEOMETRIC_TOLERANCE") || u.starts_with("GEO_TOL_AND_") {
        return true;
    }
    matches!(
        u.as_str(),
        "ANGULARITY_TOLERANCE"
            | "CIRCULAR_RUNOUT_TOLERANCE"
            | "COAXIALITY_TOLERANCE"
            | "CONCENTRICITY_TOLERANCE"
            | "CYLINDRICITY_TOLERANCE"
            | "FLATNESS_TOLERANCE"
            | "LINE_PROFILE_TOLERANCE"
            | "PARALLELISM_TOLERANCE"
            | "PERPENDICULARITY_TOLERANCE"
            | "POSITION_TOLERANCE"
            | "ROUNDNESS_TOLERANCE"
            | "STRAIGHTNESS_TOLERANCE"
            | "SURFACE_PROFILE_TOLERANCE"
            | "SYMMETRY_TOLERANCE"
            | "TOTAL_RUNOUT_TOLERANCE"
            | "MODIFIED_GEOMETRIC_TOLERANCE"
    )
}
