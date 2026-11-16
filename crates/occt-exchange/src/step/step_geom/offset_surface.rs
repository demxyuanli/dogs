//! `StepGeom_OffsetSurface` (`StepGeom_OffsetSurface.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_logical, parse_ref, parse_str, Record};

use super::StepGeomHandle;

/// `StepGeom_OffsetSurface`.
#[derive(Debug, Clone)]
pub struct OffsetSurface {
    pub entity_id: usize,
    pub name: String,
    pub basis_surface: Arc<StepGeomHandle>,
    pub distance: f64,
    /// `StepGeom_OffsetSurface::SelfIntersect` (OCCT Init default `LFalse`).
    pub self_intersect: bool,
}

impl OffsetSurface {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("OFFSET_SURFACE") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let basis_ref = parse_ref(rec.args.get(1)?)?;
        let distance = parse_f64(rec.args.get(2)?).ok()?;
        // Optional 4th attr; 3-arg legacy and 4-arg OwnParams both accepted.
        let self_intersect = parse_logical(rec.args.get(3).map(String::as_str), false);
        let basis_surface = typed.get(&basis_ref)?.clone();
        Some(Self {
            entity_id,
            name,
            basis_surface,
            distance,
            self_intersect,
        })
    }
}
