//! `StepGeom_CompositeCurve` / segment decode (`StepGeom_CompositeCurve.cxx`).
//!
//! GeometricSet routes this through `TranslateCompositeCurve`; the typed payload
//! holds segment curve refs for that translator / MakeCurve residual path.

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_logical, parse_ref, parse_ref_list, parse_str, Record};

use super::StepGeomHandle;

/// One `COMPOSITE_CURVE_SEGMENT` (transition, same_sense, parent_curve).
#[derive(Debug, Clone)]
pub struct CompositeCurveSegment {
    pub parent_curve: Arc<StepGeomHandle>,
    pub same_sense: bool,
}

/// `StepGeom_CompositeCurve`.
#[derive(Debug, Clone)]
pub struct CompositeCurve {
    pub entity_id: usize,
    pub name: String,
    pub segments: Vec<CompositeCurveSegment>,
    pub self_intersect: bool,
}

impl CompositeCurve {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
        records: &HashMap<usize, Record>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("COMPOSITE_CURVE") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let seg_refs = rec
            .args
            .get(1)
            .map(|s| parse_ref_list(s))
            .unwrap_or_default();
        let mut segments = Vec::new();
        for sid in seg_refs {
            let Some(seg_rec) = records.get(&sid) else {
                continue;
            };
            // COMPOSITE_CURVE_SEGMENT(transition, same_sense, parent_curve)
            let parent_ref = parse_ref(seg_rec.args.get(2)?)?;
            let parent_curve = typed.get(&parent_ref)?.clone();
            let same_sense = parse_logical(seg_rec.args.get(1).map(String::as_str), true);
            segments.push(CompositeCurveSegment {
                parent_curve,
                same_sense,
            });
        }
        let self_intersect = parse_logical(rec.args.get(2).map(String::as_str), false);
        Some(Self {
            entity_id,
            name,
            segments,
            self_intersect,
        })
    }
}
