//! `StepGeom_BSplineSurfaceWithKnots` (+ rational complex weights).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_f64, parse_logical, parse_ref, parse_str, Record};
use crate::step::{parse_nested_lists, parse_real_list, parse_usize_list};

use super::{CartesianPoint, StepGeomHandle};

/// Typed `B_SPLINE_SURFACE_WITH_KNOTS` payload for `MakeBSplineSurface`.
#[derive(Debug, Clone)]
pub struct BSplineSurfaceWithKnots {
    pub name: String,
    pub u_degree: usize,
    pub v_degree: usize,
    /// Control points as U-major rows (`NbControlPointsListI` x `J`).
    pub control_points: Vec<Vec<Arc<CartesianPoint>>>,
    pub u_closed: bool,
    pub v_closed: bool,
    pub u_multiplicities: Vec<usize>,
    pub v_multiplicities: Vec<usize>,
    pub u_knots: Vec<f64>,
    pub v_knots: Vec<f64>,
    pub weights: Option<Vec<Vec<f64>>>,
}

impl BSplineSurfaceWithKnots {
    pub fn from_record(
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        let ty = rec.type_name.to_ascii_uppercase();
        if !ty.contains("B_SPLINE_SURFACE_WITH_KNOTS") && ty != "B_SPLINE_SURFACE_WITH_KNOTS" {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let u_degree = parse_f64(rec.args.get(1)?).ok()? as usize;
        let v_degree = parse_f64(rec.args.get(2)?).ok()? as usize;
        let grid_arg = rec.args.get(3)?;
        let rows = parse_nested_lists(grid_arg);
        if rows.is_empty() {
            return None;
        }
        let mut control_points = Vec::with_capacity(rows.len());
        for row in &rows {
            let mut r = Vec::with_capacity(row.len());
            for cell in row {
                let id = parse_ref(cell)?;
                r.push(typed.get(&id)?.as_cartesian_point()?.clone());
            }
            if r.is_empty() {
                return None;
            }
            control_points.push(r);
        }
        let nu = control_points.len();
        let nv = control_points[0].len();
        if control_points.iter().any(|r| r.len() != nv) {
            return None;
        }

        let u_closed = parse_logical(rec.args.get(5).map(String::as_str), false);
        let v_closed = parse_logical(rec.args.get(6).map(String::as_str), false);

        // Layout after self_intersect: u_mults, v_mults, u_knots, v_knots, ...
        let u_multiplicities =
            parse_usize_list(rec.args.get(8).map(|s| s.as_str()).unwrap_or("()"));
        let v_multiplicities =
            parse_usize_list(rec.args.get(9).map(|s| s.as_str()).unwrap_or("()"));
        let u_knots = parse_real_list(rec.args.get(10).map(|s| s.as_str()).unwrap_or("()"));
        let v_knots = parse_real_list(rec.args.get(11).map(|s| s.as_str()).unwrap_or("()"));
        if u_multiplicities.is_empty()
            || v_multiplicities.is_empty()
            || u_knots.is_empty()
            || v_knots.is_empty()
        {
            return None;
        }

        // Rational complex may place a weight grid in a merged slot (index 4).
        let weights = match rec.args.get(4).map(|s| s.trim()) {
            Some(w) if w.starts_with('(') => {
                let nested = parse_nested_lists(w);
                if nested.len() == nu && nested.iter().all(|r| r.len() == nv) {
                    let mut grid = Vec::with_capacity(nu);
                    for row in nested {
                        let mut wr = Vec::with_capacity(nv);
                        for cell in row {
                            wr.push(parse_f64(&cell).ok()?);
                        }
                        grid.push(wr);
                    }
                    Some(grid)
                } else {
                    None
                }
            }
            _ => None,
        };

        Some(Self {
            name,
            u_degree,
            v_degree,
            control_points,
            u_closed,
            v_closed,
            u_multiplicities,
            v_multiplicities,
            u_knots,
            v_knots,
            weights,
        })
    }
}
