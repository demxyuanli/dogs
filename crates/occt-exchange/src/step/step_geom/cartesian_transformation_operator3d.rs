//! `StepGeom_CartesianTransformationOperator3d`
//! (`StepGeom_CartesianTransformationOperator3d.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_ref, parse_str, Record};

use super::{CartesianPoint, Direction, StepGeomHandle};

/// `StepGeom_CartesianTransformationOperator3d`.
#[derive(Debug, Clone)]
pub struct CartesianTransformationOperator3d {
    pub name: String,
    pub axis1: Option<Arc<Direction>>,
    pub axis2: Option<Arc<Direction>>,
    pub axis3: Option<Arc<Direction>>,
    pub local_origin: Arc<CartesianPoint>,
    pub scale: Option<f64>,
}

impl CartesianTransformationOperator3d {
    /// Decode from physical-file args.
    ///
    /// OCCT `RWStepGeom_RWCartesianTransformationOperator3d::ReadStep`
    /// (`cxx:39-128`) expects 8 params and starts fields at param 3 (two
    /// functionally_defined_transformation name strings precede). Files that
    /// emit the EXPRESS 6-field form (name, axis1, axis2, origin, scale, axis3)
    /// are accepted as a fallback.
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        let ty = rec.type_name.to_ascii_uppercase();
        if !ty.contains("CARTESIAN_TRANSFORMATION_OPERATOR") {
            return None;
        }
        let (name_i, a1_i, a2_i, origin_i, scale_i, a3_i) = if rec.args.len() >= 8 {
            (2, 3, 4, 5, 6, 7)
        } else if rec.args.len() >= 6 {
            (0, 1, 2, 3, 4, 5)
        } else {
            return None;
        };
        let name = rec
            .args
            .get(name_i)
            .map(|s| parse_str(s))
            .unwrap_or_default();
        let axis1 = optional_dir(rec.args.get(a1_i).map(String::as_str), typed);
        let axis2 = optional_dir(rec.args.get(a2_i).map(String::as_str), typed);
        let origin_ref = parse_ref(rec.args.get(origin_i)?)?;
        let local_origin = typed.get(&origin_ref)?.as_cartesian_point()?.clone();
        let scale = rec
            .args
            .get(scale_i)
            .map(|s| s.trim())
            .filter(|s| !s.is_empty() && *s != "$")
            .and_then(|s| parse_f64(s).ok());
        let axis3 = optional_dir(rec.args.get(a3_i).map(String::as_str), typed);
        Some(Self {
            name,
            axis1,
            axis2,
            axis3,
            local_origin,
            scale,
        })
    }

    pub fn has_axis1(&self) -> bool {
        self.axis1.is_some()
    }
    pub fn has_axis2(&self) -> bool {
        self.axis2.is_some()
    }
    pub fn has_axis3(&self) -> bool {
        self.axis3.is_some()
    }
    pub fn has_scale(&self) -> bool {
        self.scale.is_some()
    }
}

fn optional_dir(
    arg: Option<&str>,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
) -> Option<Arc<Direction>> {
    let a = arg?.trim();
    if a.is_empty() || a == "$" {
        return None;
    }
    let r = parse_ref(a)?;
    typed.get(&r)?.as_direction().cloned()
}
