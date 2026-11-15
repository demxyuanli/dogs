//! `StepGeom_BSplineCurveWithKnots` (+ rational complex weights).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_logical, parse_ref_list, parse_str, Record};
use crate::step::{parse_real_list, parse_usize_list};

use super::{CartesianPoint, StepGeomHandle};

/// Typed `B_SPLINE_CURVE_WITH_KNOTS` payload for `MakeBSplineCurve`.
#[derive(Debug, Clone)]
pub struct BSplineCurveWithKnots {
    pub name: String,
    pub degree: usize,
    pub control_points: Vec<Arc<CartesianPoint>>,
    pub closed_curve: bool,
    pub knot_multiplicities: Vec<usize>,
    pub knots: Vec<f64>,
    /// Present only for the rational complex (`WeightsData`).
    pub weights: Option<Vec<f64>>,
}

impl BSplineCurveWithKnots {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        let ty = rec.type_name.to_ascii_uppercase();
        if ty != "B_SPLINE_CURVE_WITH_KNOTS"
            && !ty.contains("B_SPLINE_CURVE_WITH_KNOTS")
            && ty != "BEZIER_CURVE"
            && ty != "UNIFORM_CURVE"
            && ty != "QUASI_UNIFORM_CURVE"
        {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let degree = parse_f64(rec.args.get(1)?).ok()? as usize;
        let pole_refs = parse_ref_list(rec.args.get(2)?);
        let mut control_points = Vec::with_capacity(pole_refs.len());
        for r in pole_refs {
            control_points.push(typed.get(&r)?.as_cartesian_point()?.clone());
        }
        let n = control_points.len();
        if n == 0 {
            return None;
        }

        let closed_curve = parse_logical(rec.args.get(4).map(String::as_str), false);

        // Bezier / Uniform / QuasiUniform synthesise knots (`cxx:295-383`).
        let (knot_multiplicities, knots) = match ty.as_str() {
            "BEZIER_CURVE" => {
                if degree < 1 {
                    return None;
                }
                (vec![degree + 1, degree + 1], vec![0.0, 1.0])
            }
            "UNIFORM_CURVE" => {
                let nb = n + degree + 1;
                (vec![1; nb], (0..nb).map(|i| i as f64).collect())
            }
            "QUASI_UNIFORM_CURVE" => {
                let nb = n.saturating_sub(degree) + 1;
                if nb < 2 {
                    return None;
                }
                let mut m = vec![1usize; nb];
                m[0] = degree + 1;
                m[nb - 1] = degree + 1;
                (m, (0..nb).map(|i| i as f64).collect())
            }
            _ => {
                let mults = parse_usize_list(rec.args.get(6).map(|s| s.as_str()).unwrap_or("()"));
                let knots = parse_real_list(rec.args.get(7).map(|s| s.as_str()).unwrap_or("()"));
                if mults.is_empty() || knots.is_empty() {
                    return None;
                }
                (mults, knots)
            }
        };

        let weights = match rec.args.get(3).map(|s| s.trim()) {
            Some(w) if w.starts_with('(') && ty != "BEZIER_CURVE" => {
                let ws = parse_real_list(w);
                if ws.len() == n {
                    Some(ws)
                } else {
                    None
                }
            }
            _ => None,
        };

        Some(Self {
            name,
            degree,
            control_points,
            closed_curve,
            knot_multiplicities,
            knots,
            weights,
        })
    }
}
