//! `StepGeom_Circle` (`StepGeom_Circle.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_ref, parse_str, Record};

use super::{Axis2Placement3d, StepGeomHandle};

/// `StepGeom_Circle`.
#[derive(Debug, Clone)]
pub struct Circle {
    pub name: String,
    pub position: Arc<Axis2Placement3d>,
    pub radius: f64,
}

impl Circle {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("CIRCLE") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let ax_ref = parse_ref(rec.args.get(1)?)?;
        let position = typed.get(&ax_ref)?.as_axis2_placement3d()?.clone();
        let radius = parse_f64(rec.args.get(2)?).ok()?;
        Some(Self {
            name,
            position,
            radius,
        })
    }
}
