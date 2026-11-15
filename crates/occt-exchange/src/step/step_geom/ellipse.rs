//! `StepGeom_Ellipse` (`StepGeom_Ellipse.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_ref, parse_str, Record};

use super::{Axis2Placement3d, StepGeomHandle};

/// `StepGeom_Ellipse`.
#[derive(Debug, Clone)]
pub struct Ellipse {
    pub name: String,
    pub position: Arc<Axis2Placement3d>,
    pub semi_axis1: f64,
    pub semi_axis2: f64,
}

impl Ellipse {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("ELLIPSE") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let ax_ref = parse_ref(rec.args.get(1)?)?;
        let position = typed.get(&ax_ref)?.as_axis2_placement3d()?.clone();
        let semi_axis1 = parse_f64(rec.args.get(2)?).ok()?;
        let semi_axis2 = parse_f64(rec.args.get(3)?).ok()?;
        Some(Self {
            name,
            position,
            semi_axis1,
            semi_axis2,
        })
    }
}
