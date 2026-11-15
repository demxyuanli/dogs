//! `StepGeom_OffsetCurve3d` (`StepGeom_OffsetCurve3d.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_ref, parse_str, Record};

use super::{Direction, StepGeomHandle};

/// `StepGeom_OffsetCurve3d`.
#[derive(Debug, Clone)]
pub struct OffsetCurve3d {
    pub entity_id: usize,
    pub name: String,
    pub basis_curve: Arc<StepGeomHandle>,
    pub ref_direction: Arc<Direction>,
    pub distance: f64,
}

impl OffsetCurve3d {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("OFFSET_CURVE_3D") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let basis_ref = parse_ref(rec.args.get(1)?)?;
        let dir_ref = parse_ref(rec.args.get(2)?)?;
        let distance = parse_f64(rec.args.get(3)?).ok()?;
        let basis_curve = typed.get(&basis_ref)?.clone();
        let ref_direction = typed.get(&dir_ref)?.as_direction()?.clone();
        Some(Self {
            entity_id,
            name,
            basis_curve,
            ref_direction,
            distance,
        })
    }
}
