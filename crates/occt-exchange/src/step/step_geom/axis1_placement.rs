//! `StepGeom_Axis1Placement` (`StepGeom_Axis1Placement.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_ref, parse_str, Record};

use super::{CartesianPoint, Direction, StepGeomHandle};

/// `StepGeom_Axis1Placement`.
#[derive(Debug, Clone)]
pub struct Axis1Placement {
    pub name: String,
    pub location: Arc<CartesianPoint>,
    pub axis: Option<Arc<Direction>>,
}

impl Axis1Placement {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("AXIS1_PLACEMENT") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let loc_ref = parse_ref(rec.args.get(1)?)?;
        let location = typed.get(&loc_ref)?.as_cartesian_point()?.clone();
        let axis = rec
            .args
            .get(2)
            .and_then(|a| parse_ref(a))
            .and_then(|r| typed.get(&r))
            .and_then(|h| h.as_direction().cloned());
        Some(Self {
            name,
            location,
            axis,
        })
    }

    pub fn has_axis(&self) -> bool {
        self.axis.is_some()
    }
}
