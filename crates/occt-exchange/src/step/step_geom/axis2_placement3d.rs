//! `StepGeom_Axis2Placement3d` (`StepGeom_Axis2Placement3d.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_ref, parse_str, Record};

use super::{CartesianPoint, Direction, StepGeomHandle};

/// `StepGeom_Axis2Placement3d`.
#[derive(Debug, Clone)]
pub struct Axis2Placement3d {
    pub name: String,
    pub location: Arc<CartesianPoint>,
    pub axis: Option<Arc<Direction>>,
    pub ref_direction: Option<Arc<Direction>>,
}

impl Axis2Placement3d {
    /// `Init` fields from a physical-file record (`RW` + `cxx:23-37`).
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("AXIS2_PLACEMENT_3D") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let loc_ref = parse_ref(rec.args.get(1)?)?;
        let location = typed.get(&loc_ref)?.as_cartesian_point()?.clone();
        let axis = optional_dir(rec.args.get(2).map(String::as_str), typed);
        let ref_direction = optional_dir(rec.args.get(3).map(String::as_str), typed);
        Some(Self {
            name,
            location,
            axis,
            ref_direction,
        })
    }

    pub fn has_axis(&self) -> bool {
        self.axis.is_some()
    }

    pub fn has_ref_direction(&self) -> bool {
        self.ref_direction.is_some()
    }
}

fn optional_dir(
    arg: Option<&str>,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
) -> Option<Arc<Direction>> {
    let a = arg?.trim();
    if a.is_empty() || a == "$" || a.eq_ignore_ascii_case(".F.") {
        return None;
    }
    let r = parse_ref(a)?;
    typed.get(&r)?.as_direction().cloned()
}
