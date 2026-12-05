//! Thin `StepDimTol_ToleranceZone*` tables.

use super::parse_util::{opt_ref, opt_str, ref_or_list, req_str, type_upper};
use super::super::transfer::Record;

#[derive(Debug, Clone, Default)]
pub struct ToleranceZone {
    pub id: usize,
    pub name: String,
    pub description: Option<String>,
    pub of_shape: Option<usize>,
    pub product_definitional: Option<String>,
    pub defining_tolerance: Vec<usize>,
    pub form: Option<usize>,
}

#[derive(Debug, Clone, Default)]
pub struct ToleranceZoneDefinition {
    pub id: usize,
    pub type_name: String,
    pub zone: Option<usize>,
    pub boundaries: Vec<usize>,
    pub projection_end: Option<usize>,
    /// `PROJECTED_ZONE_DEFINITION::ProjectionLength` (`RWStepDimTol_
    /// RWProjectedZoneDefinition.cxx` writes `zone, boundaries, projection_end,
    /// projection_length`).
    pub projection_length: Option<usize>,
    pub orientation: Option<usize>,
}

#[derive(Debug, Clone, Default)]
pub struct ToleranceZoneForm {
    pub id: usize,
    pub name: String,
}

impl ToleranceZone {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        if type_upper(&rec.type_name) != "TOLERANCE_ZONE" {
            return None;
        }
        Some(Self {
            id,
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            of_shape: opt_ref(rec.args.get(2).map(String::as_str)),
            product_definitional: opt_str(rec.args.get(3).map(String::as_str)),
            defining_tolerance: ref_or_list(rec.args.get(4).map(String::as_str)),
            form: opt_ref(rec.args.get(5).map(String::as_str)),
        })
    }
}

impl ToleranceZoneDefinition {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        let u = type_upper(&rec.type_name);
        if !u.contains("ZONE_DEFINITION") && u != "TOLERANCE_ZONE_DEFINITION" {
            return None;
        }
        let mut ent = Self {
            id,
            type_name: rec.type_name.clone(),
            zone: opt_ref(rec.args.first().map(String::as_str)),
            boundaries: ref_or_list(rec.args.get(1).map(String::as_str)),
            ..Default::default()
        };
        if u.contains("PROJECTED") {
            ent.projection_end = opt_ref(rec.args.get(2).map(String::as_str));
            ent.projection_length = opt_ref(rec.args.get(3).map(String::as_str));
        }
        if u.contains("RUNOUT") {
            ent.orientation = opt_ref(rec.args.get(2).map(String::as_str));
        }
        Some(ent)
    }
}

impl ToleranceZoneForm {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        if type_upper(&rec.type_name) != "TOLERANCE_ZONE_FORM" {
            return None;
        }
        Some(Self {
            id,
            name: req_str(rec.args.first().map(String::as_str)),
        })
    }
}
