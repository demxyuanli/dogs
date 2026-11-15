//! `StepGeom_Vector` (`StepGeom_Vector.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_ref, parse_str, Record};

use super::{Direction, StepGeomHandle};

/// `StepGeom_Vector`.
#[derive(Debug, Clone)]
pub struct Vector {
    pub name: String,
    pub orientation: Arc<Direction>,
    pub magnitude: f64,
}

impl Vector {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("VECTOR") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let dir_ref = parse_ref(rec.args.get(1)?)?;
        let orientation = typed.get(&dir_ref)?.as_direction()?.clone();
        let magnitude = parse_f64(rec.args.get(2)?).ok()?;
        Some(Self {
            name,
            orientation,
            magnitude,
        })
    }
}
