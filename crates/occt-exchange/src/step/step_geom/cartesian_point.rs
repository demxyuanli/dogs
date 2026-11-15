//! `StepGeom_CartesianPoint` (`StepGeom_CartesianPoint.cxx`).

use crate::step::transfer::{parse_f64, parse_str, parse_xy, parse_xyz, Record, split_top};

/// `StepGeom_CartesianPoint`.
#[derive(Debug, Clone)]
pub struct CartesianPoint {
    pub name: String,
    pub coordinates: Vec<f64>,
}

impl CartesianPoint {
    pub fn from_record(rec: &Record) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("CARTESIAN_POINT") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let coords_arg = rec.args.get(1)?;
        let coords = if let Ok(xyz) = parse_xyz(coords_arg) {
            vec![xyz.x(), xyz.y(), xyz.z()]
        } else if let Ok((x, y)) = parse_xy(coords_arg) {
            vec![x, y]
        } else {
            // Fallback: bare list without requiring exact arity helper.
            let s = coords_arg.trim();
            let inner = s.trim_start_matches('(').trim_end_matches(')');
            let parts = split_top(inner);
            let mut v = Vec::new();
            for p in parts {
                v.push(parse_f64(&p).ok()?);
            }
            if v.len() < 2 {
                return None;
            }
            v
        };
        Some(Self { name, coordinates: coords })
    }

    pub fn nb_coordinates(&self) -> usize {
        self.coordinates.len()
    }

    pub fn coordinates_value(&self, i: usize) -> Option<f64> {
        self.coordinates.get(i.checked_sub(1)?).copied()
    }
}
