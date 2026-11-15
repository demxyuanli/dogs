//! `StepGeom_Pcurve` (`StepGeom_Pcurve.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_ref, parse_str, Record};

use super::StepGeomHandle;

/// `StepGeom_Pcurve`: name, basis_surface, reference_to_curve (DRI).
#[derive(Debug, Clone)]
pub struct Pcurve {
    pub entity_id: usize,
    pub name: String,
    pub basis_surface: Arc<StepGeomHandle>,
    /// `DEFINITIONAL_REPRESENTATION` entity id (`ReferenceToCurve`).
    pub reference_to_curve: usize,
}

impl Pcurve {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("PCURVE") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let basis_ref = parse_ref(rec.args.get(1)?)?;
        let basis_surface = typed.get(&basis_ref)?.clone();
        let reference_to_curve = parse_ref(rec.args.get(2)?)?;
        Some(Self {
            entity_id,
            name,
            basis_surface,
            reference_to_curve,
        })
    }
}
