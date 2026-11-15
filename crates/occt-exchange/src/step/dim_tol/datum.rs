//! Thin `StepDimTol` datum family.

use super::parse_util::{opt_ref, opt_str, ref_or_list, req_str, type_upper};
use super::super::transfer::Record;

#[derive(Debug, Clone, Default)]
pub struct Datum {
    pub id: usize,
    pub name: String,
    pub description: Option<String>,
    pub of_shape: Option<usize>,
    pub product_definitional: Option<String>,
    pub identification: String,
}

#[derive(Debug, Clone, Default)]
pub struct DatumFeature {
    pub id: usize,
    pub name: String,
    pub description: Option<String>,
    pub of_shape: Option<usize>,
    pub product_definitional: Option<String>,
}

#[derive(Debug, Clone, Default)]
pub struct DatumTarget {
    pub id: usize,
    pub type_name: String,
    pub name: String,
    pub description: Option<String>,
    pub of_shape: Option<usize>,
    pub product_definitional: Option<String>,
    pub target_id: String,
}

#[derive(Debug, Clone, Default)]
pub struct DatumSystem {
    pub id: usize,
    pub name: String,
    pub description: Option<String>,
    pub of_shape: Option<usize>,
    pub product_definitional: Option<String>,
    pub constituents: Vec<usize>,
}

#[derive(Debug, Clone, Default)]
pub struct DatumReferenceCompartment {
    pub id: usize,
    pub type_name: String,
    pub name: String,
    pub description: Option<String>,
    pub of_shape: Option<usize>,
    pub product_definitional: Option<String>,
    pub base: Option<usize>,
    pub modifiers: Vec<usize>,
}

#[derive(Debug, Clone, Default)]
pub struct DatumReference {
    pub id: usize,
    pub referenced_datum: Option<usize>,
    pub modifier: Option<usize>,
}

impl Datum {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        if type_upper(&rec.type_name) != "DATUM" {
            return None;
        }
        Some(Self {
            id,
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            of_shape: opt_ref(rec.args.get(2).map(String::as_str)),
            product_definitional: opt_str(rec.args.get(3).map(String::as_str)),
            identification: req_str(rec.args.get(4).map(String::as_str)),
        })
    }
}

impl DatumFeature {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        if type_upper(&rec.type_name) != "DATUM_FEATURE" {
            return None;
        }
        Some(Self {
            id,
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            of_shape: opt_ref(rec.args.get(2).map(String::as_str)),
            product_definitional: opt_str(rec.args.get(3).map(String::as_str)),
        })
    }
}

impl DatumTarget {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        let u = type_upper(&rec.type_name);
        if u != "DATUM_TARGET" && u != "PLACED_DATUM_TARGET_FEATURE" {
            return None;
        }
        Some(Self {
            id,
            type_name: rec.type_name.clone(),
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            of_shape: opt_ref(rec.args.get(2).map(String::as_str)),
            product_definitional: opt_str(rec.args.get(3).map(String::as_str)),
            target_id: req_str(rec.args.get(4).map(String::as_str)),
        })
    }

    pub fn is_placed(&self) -> bool {
        type_upper(&self.type_name) == "PLACED_DATUM_TARGET_FEATURE"
    }
}

impl DatumSystem {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        if type_upper(&rec.type_name) != "DATUM_SYSTEM" {
            return None;
        }
        Some(Self {
            id,
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            of_shape: opt_ref(rec.args.get(2).map(String::as_str)),
            product_definitional: opt_str(rec.args.get(3).map(String::as_str)),
            constituents: ref_or_list(rec.args.get(4).map(String::as_str)),
        })
    }
}

impl DatumReferenceCompartment {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        let u = type_upper(&rec.type_name);
        if u != "DATUM_REFERENCE_COMPARTMENT" && u != "DATUM_REFERENCE_ELEMENT" {
            return None;
        }
        Some(Self {
            id,
            type_name: rec.type_name.clone(),
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            of_shape: opt_ref(rec.args.get(2).map(String::as_str)),
            product_definitional: opt_str(rec.args.get(3).map(String::as_str)),
            base: opt_ref(rec.args.get(4).map(String::as_str)),
            modifiers: ref_or_list(rec.args.get(5).map(String::as_str)),
        })
    }
}

impl DatumReference {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        if type_upper(&rec.type_name) != "DATUM_REFERENCE" {
            return None;
        }
        Some(Self {
            id,
            referenced_datum: opt_ref(rec.args.first().map(String::as_str)),
            modifier: opt_ref(rec.args.get(1).map(String::as_str)),
        })
    }
}
