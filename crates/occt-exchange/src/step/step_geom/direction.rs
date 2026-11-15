//! `StepGeom_Direction` (`StepGeom_Direction.cxx`).

use crate::step::transfer::{parse_f64, parse_str, parse_xy, parse_xyz, Record, split_top};

/// `StepGeom_Direction`.
#[derive(Debug, Clone)]
pub struct Direction {
    pub name: String,
    pub direction_ratios: Vec<f64>,
}

impl Direction {
    pub fn from_record(rec: &Record) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("DIRECTION") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let ratios_arg = rec.args.get(1)?;
        let ratios = if let Ok(xyz) = parse_xyz(ratios_arg) {
            vec![xyz.x(), xyz.y(), xyz.z()]
        } else if let Ok((x, y)) = parse_xy(ratios_arg) {
            vec![x, y]
        } else {
            let s = ratios_arg.trim();
            let inner = s.trim_start_matches('(').trim_end_matches(')');
            let mut v = Vec::new();
            for p in split_top(inner) {
                v.push(parse_f64(&p).ok()?);
            }
            if v.len() < 2 {
                return None;
            }
            v
        };
        Some(Self {
            name,
            direction_ratios: ratios,
        })
    }

    pub fn nb_direction_ratios(&self) -> usize {
        self.direction_ratios.len()
    }

    pub fn direction_ratios_value(&self, i: usize) -> Option<f64> {
        self.direction_ratios.get(i.checked_sub(1)?).copied()
    }
}
