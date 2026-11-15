//! `StepGeom_TrimmedCurve` (`StepGeom_TrimmedCurve.cxx` / RW decode).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::format::parse_trimming_select;
use crate::step::transfer::{parse_ref, parse_str, Record};

use super::{CartesianPoint, StepGeomHandle};

/// Master representation tag (`StepGeom_TrimmingPreference`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TrimmingPreference {
    Unspecified,
    Cartesian,
    Parameter,
}

impl TrimmingPreference {
    pub fn from_step(s: &str) -> Self {
        match s.trim() {
            ".CARTESIAN." => Self::Cartesian,
            ".PARAMETER." => Self::Parameter,
            _ => Self::Unspecified,
        }
    }

    /// `MakeTrimmedCurve` master_rep int (`StepToGeom.cxx:2339-2350`).
    pub fn as_master_rep(self) -> i32 {
        match self {
            Self::Cartesian => 1,
            Self::Parameter => 2,
            Self::Unspecified => 0,
        }
    }
}

/// One side of a trimming select list (parameter values + cartesian points).
#[derive(Debug, Clone, Default)]
pub struct TrimmingSelectSide {
    pub params: Vec<f64>,
    pub points: Vec<Arc<CartesianPoint>>,
}

impl TrimmingSelectSide {
    pub fn nb_selects(&self) -> usize {
        self.params.len() + self.points.len()
    }
}

/// `StepGeom_TrimmedCurve`.
#[derive(Debug, Clone)]
pub struct TrimmedCurve {
    pub entity_id: usize,
    pub name: String,
    pub basis_curve: Arc<StepGeomHandle>,
    pub trim1: TrimmingSelectSide,
    pub trim2: TrimmingSelectSide,
    pub sense_agreement: bool,
    pub master_representation: TrimmingPreference,
}

impl TrimmedCurve {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("TRIMMED_CURVE") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let basis_ref = parse_ref(rec.args.get(1)?)?;
        let basis_curve = typed.get(&basis_ref)?.clone();
        let trim1 = decode_trim_side(rec.args.get(2)?, typed);
        let trim2 = decode_trim_side(rec.args.get(3)?, typed);
        let sense_agreement = match rec.args.get(4).map(|s| s.trim()) {
            Some(".F.") | Some("F") | Some("false") => false,
            _ => true,
        };
        let master_representation =
            TrimmingPreference::from_step(rec.args.get(5).map(|s| s.as_str()).unwrap_or(""));
        Some(Self {
            entity_id,
            name,
            basis_curve,
            trim1,
            trim2,
            sense_agreement,
            master_representation,
        })
    }
}

fn decode_trim_side(
    arg: &str,
    typed: &HashMap<usize, Arc<StepGeomHandle>>,
) -> TrimmingSelectSide {
    let (params, point_refs) = parse_trimming_select(arg);
    let mut points = Vec::new();
    for r in point_refs {
        if let Some(p) = typed.get(&r).and_then(|h| h.as_cartesian_point()) {
            points.push(p.clone());
        }
    }
    TrimmingSelectSide { params, points }
}
