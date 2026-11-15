//! `StepGeom_Line` (`StepGeom_Line.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_ref, parse_str, Record};

use super::{CartesianPoint, StepGeomHandle, Vector};

/// `StepGeom_Line`.
#[derive(Debug, Clone)]
pub struct Line {
    pub name: String,
    pub pnt: Arc<CartesianPoint>,
    pub dir: Arc<Vector>,
}

impl Line {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("LINE") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let pnt_ref = parse_ref(rec.args.get(1)?)?;
        let dir_ref = parse_ref(rec.args.get(2)?)?;
        let pnt = typed.get(&pnt_ref)?.as_cartesian_point()?.clone();
        let dir = typed.get(&dir_ref)?.as_vector()?.clone();
        Some(Self { name, pnt, dir })
    }
}
