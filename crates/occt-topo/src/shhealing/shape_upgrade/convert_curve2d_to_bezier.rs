//! `ShapeUpgrade_ConvertCurve2dToBezier`
//! (`ShapeUpgrade_ConvertCurve2dToBezier.cxx`).

use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom2d::bezier_curve::Geom2dBezierCurve;
use occt_geom2d::bspline2d_to_bezier::split_bspline2d_to_beziers;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::curve_to_bspline_curve_bspl;
use occt_core::convert::ParameterisationType;

use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_OK};

use super::split_curve2d::SplitCurve2d;

/// `ShapeUpgrade_ConvertCurve2dToBezier`.
#[derive(Clone)]
pub struct ConvertCurve2dToBezier {
    split: SplitCurve2d,
    curve: Option<Arc<dyn Curve2d>>,
    segments: Vec<Arc<dyn Curve2d>>,
    split_params: Vec<f64>,
    status: i32,
}

impl Default for ConvertCurve2dToBezier {
    fn default() -> Self {
        Self::new()
    }
}

impl ConvertCurve2dToBezier {
    pub fn new() -> Self {
        Self {
            split: SplitCurve2d::new(),
            curve: None,
            segments: Vec::new(),
            split_params: Vec::new(),
            status: SHAPEEXTEND_OK,
        }
    }

    pub fn init(&mut self, c: Arc<dyn Curve2d>, first: f64, last: f64) {
        self.curve = Some(c.clone());
        self.split.init(c, first, last);
    }

    pub fn set_split_values(&mut self, values: &[f64]) {
        self.split.set_split_values(values);
    }

    pub fn split_values(&self) -> &[f64] {
        self.split.split_values()
    }

    pub fn segments(&self) -> &[Arc<dyn Curve2d>] {
        &self.segments
    }

    pub fn split_params(&self) -> &[f64] {
        &self.split_params
    }

    pub fn status(&self, status: i32) -> bool {
        crate::shape_extend::decode_status(self.status, status)
    }

    /// `Compute` (`ConvertCurve2dToBezier.cxx`, same structure as 3d).
    pub fn compute(&mut self) {
        self.segments.clear();
        self.split_params.clear();
        let precision = PCONFUSION;
        let first = self.split.split_values()[0];
        let last = *self.split.split_values().last().unwrap();
        let Some(curve) = self.curve.clone() else {
            return;
        };

        if let Some(basis) = curve.trimmed_basis() {
            let bas: Arc<dyn Curve2d> = Arc::from(basis.clone_dyn());
            let mut converter = ConvertCurve2dToBezier::new();
            converter.init(bas, first, last);
            converter.set_split_values(self.split.split_values());
            converter.compute();
            self.segments = converter.segments;
            self.split_params = converter.split_params;
            self.status |= converter.status;
            return;
        }

        if curve.is_bezier2d() {
            self.split_params.push(first);
            self.split_params.push(last);
            if first < precision && last > 1.0 - precision {
                self.segments.push(curve);
                self.status = SHAPEEXTEND_OK;
            } else if let Some(poles) = curve.poles2d() {
                let mut bes = match curve.bezier_weights2d() {
                    Some(w) => Geom2dBezierCurve::rational(poles.clone(), w.to_vec())
                        .unwrap_or_else(|_| Geom2dBezierCurve::new(poles.clone()).unwrap()),
                    None => Geom2dBezierCurve::new(poles).unwrap(),
                };
                bes.segment(first, last);
                self.segments.push(Arc::new(bes));
                self.status = SHAPEEXTEND_DONE2;
            }
            return;
        }

        if curve.is_line() {
            self.split_params.push(first);
            self.split_params.push(last);
            let p1 = curve.d0(first);
            let p2 = curve.d0(last);
            let bezier = Geom2dBezierCurve::new(vec![p1, p2]).expect("line bezier2d");
            self.segments.push(Arc::new(bezier));
            self.status = SHAPEEXTEND_DONE1;
            return;
        }

        let bs = if curve.is_bspline2d() {
            curve.bspline_copy2d()
        } else {
            curve_to_bspline_curve_bspl(curve.as_ref(), ParameterisationType::QuasiAngular)
        };
        let Some(mut bs) = bs else {
            return;
        };
        let _ = bs.segment(first, last, precision);
        let arcs = split_bspline2d_to_beziers(&bs);
        self.split_params.push(first);
        for arc in arcs {
            if arc.u1 - *self.split_params.last().unwrap() > precision {
                let bez = match &arc.weights {
                    Some(w) => Geom2dBezierCurve::rational(arc.poles.clone(), w.clone())
                        .unwrap_or_else(|_| Geom2dBezierCurve::new(arc.poles.clone()).unwrap()),
                    None => Geom2dBezierCurve::new(arc.poles.clone()).unwrap(),
                };
                self.segments.push(Arc::new(bez));
                self.split_params.push(arc.u1);
            }
        }
        self.status = SHAPEEXTEND_DONE1;
    }

    /// `Build` (`cxx` Build for 2d converter).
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
            if crv.is_bezier2d() {
                if let Some(poles) = crv.poles2d() {
                    let mut bes = match crv.bezier_weights2d() {
                        Some(w) => Geom2dBezierCurve::rational(poles.clone(), w.to_vec())
                            .unwrap_or_else(|_| Geom2dBezierCurve::new(poles.clone()).unwrap()),
                        None => Geom2dBezierCurve::new(poles).unwrap(),
                    };
                    let u_fact = self.split_params[j] - self.split_params[j - 1];
                    let pp = self.split.split_values()[i - 1];
                    let length = (par - pp) / u_fact;
                    bes.segment(prev_par, prev_par + length);
                    prev_par += length;
                    resulting.push(Arc::new(bes) as Arc<dyn Curve2d>);
                    continue;
                }
            }
            resulting.push(crv);
        }
        self.segments = resulting;
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute();
        self.build(segment);
    }

    /// Snapshot of the inner `SplitCurve2d` after `Compute`.
    pub fn clone_split_tool(&self) -> SplitCurve2d {
        self.split.clone()
    }

    pub fn get_curves(&self) -> &[Arc<dyn Curve2d>] {
        if !self.segments.is_empty() {
            &self.segments
        } else {
            self.split.get_curves()
        }
    }
}
