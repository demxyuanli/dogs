//! Thin `StepRepr_ShapeAspect*` tables.

use crate::step::dim_tol::parse_util::{opt_ref, opt_str, req_str, type_upper};
use crate::step::transfer::Record;

/// `StepRepr_ShapeAspect` (`RWStepRepr_RWShapeAspect`: name, description, of_shape, product_definitional).
#[derive(Debug, Clone, Default)]
pub struct ShapeAspect {
    pub id: usize,
    pub type_name: String,
    pub name: String,
    pub description: Option<String>,
    pub of_shape: Option<usize>,
    pub product_definitional: Option<String>,
}

/// `StepRepr_ShapeAspectRelationship`.
#[derive(Debug, Clone, Default)]
pub struct ShapeAspectRelationship {
    pub id: usize,
    pub type_name: String,
    pub name: String,
    pub description: Option<String>,
    pub relating_shape_aspect: Option<usize>,
    pub related_shape_aspect: Option<usize>,
}

impl ShapeAspect {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        if !is_shape_aspect_type(&rec.type_name) {
            return None;
        }
        Some(Self {
            id,
            type_name: rec.type_name.clone(),
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            of_shape: opt_ref(rec.args.get(2).map(String::as_str)),
            product_definitional: opt_str(rec.args.get(3).map(String::as_str)),
        })
    }

    pub fn is_derived(&self) -> bool {
        type_upper(&self.type_name).contains("DERIVED_SHAPE_ASPECT")
    }

    pub fn is_all_around(&self) -> bool {
        type_upper(&self.type_name) == "ALL_AROUND_SHAPE_ASPECT"
    }

    pub fn is_datum_feature(&self) -> bool {
        type_upper(&self.type_name) == "DATUM_FEATURE"
    }

    pub fn is_datum_target(&self) -> bool {
        let u = type_upper(&self.type_name);
        u == "DATUM_TARGET" || u == "PLACED_DATUM_TARGET_FEATURE"
    }
}

impl ShapeAspectRelationship {
    pub fn from_record(id: usize, rec: &Record) -> Option<Self> {
        let u = type_upper(&rec.type_name);
        if u != "SHAPE_ASPECT_RELATIONSHIP"
            && u != "SHAPE_ASPECT_DERIVING_RELATIONSHIP"
            && u != "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP"
            && !u.ends_with("SHAPE_ASPECT_RELATIONSHIP")
        {
            return None;
        }
        Some(Self {
            id,
            type_name: rec.type_name.clone(),
            name: req_str(rec.args.first().map(String::as_str)),
            description: opt_str(rec.args.get(1).map(String::as_str)),
            relating_shape_aspect: opt_ref(rec.args.get(2).map(String::as_str)),
            related_shape_aspect: opt_ref(rec.args.get(3).map(String::as_str)),
        })
    }

    pub fn is_deriving(&self) -> bool {
        type_upper(&self.type_name).contains("DERIVING")
    }

    pub fn is_feature_for_datum_target(&self) -> bool {
        type_upper(&self.type_name) == "FEATURE_FOR_DATUM_TARGET_RELATIONSHIP"
    }
}

pub fn is_shape_aspect_type(type_name: &str) -> bool {
    let u = type_upper(type_name);
    matches!(
        u.as_str(),
        "SHAPE_ASPECT"
            | "DERIVED_SHAPE_ASPECT"
            | "COMPOSITE_SHAPE_ASPECT"
            | "ALL_AROUND_SHAPE_ASPECT"
            | "BETWEEN_SHAPE_ASPECT"
            | "DATUM"
            | "DATUM_FEATURE"
            | "DATUM_TARGET"
            | "PLACED_DATUM_TARGET_FEATURE"
            | "DATUM_SYSTEM"
            | "COMMON_DATUM"
            | "TOLERANCE_ZONE"
    ) || u.ends_with("_SHAPE_ASPECT")
}

pub fn is_dimensional_location_type(type_name: &str) -> bool {
    let u = type_upper(type_name);
    u.contains("DIMENSIONAL_LOCATION") || u == "ANGULAR_LOCATION"
}

pub fn is_derived_shape_aspect(type_name: &str) -> bool {
    type_upper(type_name).contains("DERIVED_SHAPE_ASPECT")
}

pub fn is_shape_aspect_type_name(type_name: &str) -> bool {
    is_shape_aspect_type(type_name)
}
