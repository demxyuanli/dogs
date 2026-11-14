//! `ShapeUpgrade_ConvertCurve3dToBezier`
//! (`ShapeUpgrade_ConvertCurve3dToBezier.cxx:36-273`).

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::bezier_curve::GeomBezierCurve;
use occt_geom::bspline_to_bezier::split_bspline_to_beziers;
use occt_geom::convert_approx_curve::GeomConvertApproxCurve;
use occt_geom::convert_bspl::curve_to_bspline_curve;
use occt_geom::trimmed::GeomTrimmedCurve;
use occt_geom::Curve;
use occt_core::convert::ParameterisationType;

use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_OK,
};

use super::split_curve3d::SplitCurve3d;

/// `ShapeUpgrade_ConvertCurve3dToBezier`.
#[derive(Clone)]
pub struct ConvertCurve3dToBezier {
    split: SplitCurve3d,
    curve: Option<Arc<dyn Curve>>,
    segments: Vec<Arc<dyn Curve>>,
    split_params: Vec<f64>,
    status: i32,
    line_mode: bool,
    circle_mode: bool,
    conic_mode: bool,
}

impl Default for ConvertCurve3dToBezier {
    fn default() -> Self {
        Self::new()
    }
}

impl ConvertCurve3dToBezier {
    pub fn new() -> Self {
        Self {
            split: SplitCurve3d::new(),
            curve: None,
            segments: Vec::new(),
            split_params: Vec::new(),
            status: SHAPEEXTEND_OK,
            line_mode: true,
            circle_mode: true,
            conic_mode: true,
        }
    }

    pub fn set_line_mode(&mut self, mode: bool) {
        self.line_mode = mode;
    }
    pub fn get_line_mode(&self) -> bool {
        self.line_mode
    }
    pub fn set_circle_mode(&mut self, mode: bool) {
        self.circle_mode = mode;
    }
    pub fn get_circle_mode(&self) -> bool {
        self.circle_mode
    }
    pub fn set_conic_mode(&mut self, mode: bool) {
        self.conic_mode = mode;
    }
    pub fn get_conic_mode(&self) -> bool {
        self.conic_mode
    }

    pub fn init(&mut self, c: Arc<dyn Curve>, first: f64, last: f64) {
        self.curve = Some(c.clone());
        self.split.init(c, first, last);
    }

    pub fn set_split_values(&mut self, values: &[f64]) {
        self.split.set_split_values(values);
    }

    pub fn split_values(&self) -> &[f64] {
        self.split.split_values()
    }

    pub fn split_params(&self) -> &[f64] {
        &self.split_params
    }

    pub fn segments(&self) -> &[Arc<dyn Curve>] {
        &self.segments
    }

    pub fn get_curves(&self) -> &[Arc<dyn Curve>] {
        self.split.get_curves()
    }

    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    /// `Compute` (`cxx:47-216`).
    pub fn compute(&mut self) {
        self.segments.clear();
        self.split_params.clear();
        let precision = PCONFUSION;
        let first = self.split.split_values()[0];
        let last = *self.split.split_values().last().unwrap();
        let Some(curve) = self.curve.clone() else {
            return;
        };

        if curve.is_geom_trimmed() {
            if let Some((bas, _, _)) = curve.untrimmed_basis() {
                let mut converter = ConvertCurve3dToBezier::new();
                converter.line_mode = self.line_mode;
                converter.circle_mode = self.circle_mode;
                converter.conic_mode = self.conic_mode;
                converter.init(bas, first, last);
                converter.set_split_values(self.split.split_values());
                converter.compute();
                *self.split.base_mut().split_values_mut() =
                    converter.split.split_values().to_vec();
                self.split.base_mut().nb_curves =
                    (self.split.split_values().len() - 1) as i32;
                self.status |= converter.status;
                self.segments = converter.segments;
                self.split_params = converter.split_params;
                return;
            }
        }

        if curve.bezier_poles().is_some() {
            self.split.base_mut().nb_curves = (self.split.split_values().len() - 1) as i32;
            self.split_params.push(first);
            self.split_params.push(last);
            if first < precision && last > 1.0 - precision {
                self.segments.push(curve);
                self.status = SHAPEEXTEND_OK;
            } else if let Some(poles) = curve.bezier_poles() {
                let mut bes = match curve.bezier_weights() {
                    Some(w) => GeomBezierCurve::with_weights(poles.to_vec(), w.to_vec())
                        .unwrap_or_else(|_| GeomBezierCurve::new(poles.to_vec()).unwrap()),
                    None => GeomBezierCurve::new(poles.to_vec()).unwrap(),
                };
                bes.segment(first, last);
                self.segments.push(Arc::new(bes));
                self.status = SHAPEEXTEND_DONE2;
            }
            return;
        }

        if curve.is_line() {
            self.split.base_mut().nb_curves = (self.split.split_values().len() - 1) as i32;
            self.split_params.push(first);
            self.split_params.push(last);
            if !self.line_mode {
                self.segments.push(curve);
                self.status = SHAPEEXTEND_OK;
                return;
            }
            let poles = vec![curve.d0(first), curve.d0(last)];
            let bezier = GeomBezierCurve::new(poles).expect("line bezier");
            self.segments.push(Arc::new(bezier));
            self.status = SHAPEEXTEND_DONE1;
            return;
        }

        let is_conic = curve.gp_circ().is_some()
            || curve.gp_ellipse().is_some()
            || curve.gp_hyperbola().is_some()
            || curve.gp_parabola().is_some();
        let is_circle = curve.gp_circ().is_some();
        if (is_conic && !self.conic_mode) || (is_circle && !self.circle_mode) {
            self.split.base_mut().nb_curves = (self.split.split_values().len() - 1) as i32;
            self.split_params.push(first);
            self.split_params.push(last);
            self.segments.push(curve);
            self.status = SHAPEEXTEND_OK;
            return;
        }

        let mut shift = 0.0;
        let mut first_p = first;
        let mut last_p = last;
        let a_bspline = if is_conic {
            let tcurve: Arc<dyn Curve> =
                Arc::new(GeomTrimmedCurve::new(curve.clone(), first, last));
            let approx =
                GeomConvertApproxCurve::new(tcurve.as_ref(), CONFUSION, Shape::C1, 100, 6);
            let bs = if approx.has_result() {
                approx.curve().cloned()
            } else {
                let t3d: Arc<dyn Curve> =
                    Arc::new(GeomTrimmedCurve::new(curve.clone(), first, last));
                curve_to_bspline_curve(t3d.as_ref(), ParameterisationType::QuasiAngular).ok()
            };
            let Some(bs) = bs else {
                return;
            };
            shift = first - bs.first_parameter();
            first_p = bs.first_parameter();
            last_p = bs.last_parameter();
            bs
        } else if let Some(bs) = curve.as_bspline_curve() {
            bs.clone()
        } else {
            match curve_to_bspline_curve(curve.as_ref(), ParameterisationType::QuasiAngular) {
                Ok(bs) => bs,
                Err(_) => return,
            }
        };

        let bf = a_bspline.first_parameter();
        let bl = a_bspline.last_parameter();
        if (first_p - bf).abs() < precision {
            first_p = bf;
        }
        if (last_p - bl).abs() < precision {
            last_p = bl;
        }
        if first_p < bf {
            first_p = bf;
            self.split.base_mut().split_values_mut()[0] = first_p;
        }
        if last_p > bl {
            last_p = bl;
            let n = self.split.split_values().len();
            self.split.base_mut().split_values_mut()[n - 1] = last_p;
        }

        let mut trimmed = a_bspline.clone();
        let _ = trimmed.segment(first_p, last_p, precision);
        let arcs = split_bspline_to_beziers(&trimmed);
        self.split_params.push(first + shift);
        let mut knots = vec![first_p];
        for arc in &arcs {
            knots.push(arc.u1);
            if arc.u1 + shift - *self.split_params.last().unwrap() > precision {
                let bez = match &arc.weights {
                    Some(w) => GeomBezierCurve::with_weights(arc.poles.clone(), w.clone())
                        .unwrap_or_else(|_| GeomBezierCurve::new(arc.poles.clone()).unwrap()),
                    None => GeomBezierCurve::new(arc.poles.clone()).unwrap(),
                };
                self.segments.push(Arc::new(bez));
                self.split_params.push(arc.u1 + shift);
            }
        }

        let mut j_split = 1usize;
        let mut first_sv = self.split.split_values()[0];
        while j_split < self.split.split_values().len() {
            let last_sv = self.split.split_values()[j_split];
            for i in 1..knots.len() {
                let valknot = knots[i] + shift;
                if valknot <= first_sv + precision {
                    continue;
                }
                if valknot >= last_sv - precision {
                    break;
                }
                self.split
                    .base_mut()
                    .split_values_mut()
                    .insert(j_split, valknot);
                j_split += 1;
            }
            first_sv = last_sv;
            j_split += 1;
        }
        self.split.base_mut().nb_curves = (self.split.split_values().len() - 1) as i32;
        self.status = SHAPEEXTEND_DONE1;
    }

    /// `Build` (`cxx:220-258`).
    pub fn build(&mut self, _segment: bool) {
        let prec = PCONFUSION;
        let nb = self.split.split_values().len();
        let mut resulting = Vec::with_capacity(nb.saturating_sub(1));
        let mut prev_par = 0.0;
        let mut j = 1usize;
        for i in 1..nb {
            let par = self.split.split_values()[i];
            while j < self.split_params.len() {
                if self.split_params[j] + prec > par {
                    break;
                } else {
                    prev_par = 0.0;
                }
                j += 1;
            }
            if j == 0 || j > self.segments.len() {
                continue;
            }
            let crv = self.segments[j - 1].clone();
            if let Some(poles) = crv.bezier_poles() {
                let mut bes = match crv.bezier_weights() {
                    Some(w) => GeomBezierCurve::with_weights(poles.to_vec(), w.to_vec())
                        .unwrap_or_else(|_| GeomBezierCurve::new(poles.to_vec()).unwrap()),
                    None => GeomBezierCurve::new(poles.to_vec()).unwrap(),
                };
                let u_fact = self.split_params[j] - self.split_params[j - 1];
                let pp = self.split.split_values()[i - 1];
                let length = (par - pp) / u_fact;
                bes.segment(prev_par, prev_par + length);
                prev_par += length;
                resulting.push(Arc::new(bes) as Arc<dyn Curve>);
            } else {
                resulting.push(crv);
            }
        }
        self.split.set_resulting_curves(resulting);
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute();
        self.build(segment);
    }

    /// Snapshot of the inner `SplitCurve3d` after `Compute` (for EdgeDivide knots).
    pub fn clone_split_tool(&self) -> SplitCurve3d {
        self.split.clone()
    }
}

