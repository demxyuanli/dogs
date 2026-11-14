//! `ShapeUpgrade_SplitCurve2d` (`ShapeUpgrade_SplitCurve2d.cxx:38-303`).

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::PCONFUSION;
use occt_geom2d::bezier_curve::Geom2dBezierCurve;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::offset::Geom2dOffsetCurve;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3};

use super::split_curve::SplitCurve;
use super::split_curve2d_continuity::compute_continuity_2d;

fn is_periodic2d(c: &dyn Curve2d) -> bool {
    let mut view: &dyn Curve2d = c;
    let mut hold: Option<Box<dyn Curve2d>> = None;
    for _ in 0..32 {
        if let Some(basis) = view.offset_basis() {
            hold = Some(basis.clone_dyn());
            view = hold.as_ref().unwrap().as_ref();
            continue;
        }
        if let Some(basis) = view.trimmed_basis() {
            hold = Some(basis.clone_dyn());
            view = hold.as_ref().unwrap().as_ref();
            continue;
        }
        break;
    }
    view.is_periodic()
}

fn deep_copy2d(c: &Arc<dyn Curve2d>) -> Arc<dyn Curve2d> {
    if c.is_bspline2d() {
        if let Some(bs) = c.bspline_copy2d() {
            return Arc::new(bs);
        }
    }
    if c.is_bezier2d() {
        // Rebuild from poles via clone_dyn when concrete segment is needed later.
        return Arc::from(c.clone_dyn());
    }
    if let Some(basis) = c.trimmed_basis() {
        let f = c.first_parameter();
        let l = c.last_parameter();
        let bas: Arc<dyn Curve2d> = Arc::from(basis.clone_dyn());
        return Arc::new(Geom2dTrimmedCurve::new(bas, f, l));
    }
    if let (Some(basis), Some(offset)) = (c.offset_basis(), c.offset_value()) {
        let bas: Arc<dyn Curve2d> = Arc::from(basis.clone_dyn());
        return Arc::new(Geom2dOffsetCurve::new(bas, offset));
    }
    c.clone()
}

/// `ShapeUpgrade_SplitCurve2d`.
#[derive(Clone)]
pub struct SplitCurve2d {
    base: SplitCurve,
    curve: Option<Arc<dyn Curve2d>>,
    resulting: Vec<Arc<dyn Curve2d>>,
    /// When set, `Compute` uses `SplitCurve2dContinuity` (`cxx:77-227`).
    continuity_criterion: Option<GeomAbsShape>,
    continuity_tol: f64,
}

impl Default for SplitCurve2d {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve2d {
    pub fn new() -> Self {
        Self {
            base: SplitCurve::new(),
            curve: None,
            resulting: Vec::new(),
            continuity_criterion: None,
            continuity_tol: PCONFUSION,
        }
    }

    /// Enable Continuity criterion (`SplitCurve2dContinuity::SetCriterion/SetTolerance`).
    pub fn enable_continuity(&mut self, criterion: GeomAbsShape, tol: f64) {
        self.continuity_criterion = Some(criterion);
        self.continuity_tol = tol;
    }

    pub fn set_continuity_criterion(&mut self, criterion: GeomAbsShape) {
        self.continuity_criterion = Some(criterion);
    }

    pub fn set_continuity_tolerance(&mut self, tol: f64) {
        self.continuity_tol = tol;
    }

    pub(crate) fn continuity_criterion(&self) -> Option<GeomAbsShape> {
        self.continuity_criterion
    }

    pub(crate) fn continuity_tolerance(&self) -> f64 {
        self.continuity_tol
    }

    pub(crate) fn curve(&self) -> Option<&Arc<dyn Curve2d>> {
        self.curve.as_ref()
    }

    pub(crate) fn set_curve(&mut self, c: Arc<dyn Curve2d>) {
        self.curve = Some(c);
    }

    pub(crate) fn base_mut(&mut self) -> &mut SplitCurve {
        &mut self.base
    }

    pub fn init_full(&mut self, c: Arc<dyn Curve2d>) {
        let (f, l) = (c.first_parameter(), c.last_parameter());
        self.init(c, f, l);
    }

    /// `Init(C, First, Last)` (`cxx:49-104`).
    pub fn init(&mut self, c: Arc<dyn Curve2d>, first: f64, last: f64) {
        let copy = deep_copy2d(&c);
        self.curve = Some(copy.clone());
        let precision = PCONFUSION;
        let mut first_par = first;
        let mut last_par = last;
        let mut a_curve = copy.clone();
        if let Some(basis) = a_curve.trimmed_basis() {
            a_curve = Arc::from(basis.clone_dyn());
        }
        if !is_periodic2d(c.as_ref()) {
            let f_p = a_curve.first_parameter();
            let l_p = a_curve.last_parameter();
            if (first_par - f_p).abs() < precision {
                first_par = f_p;
            }
            if (last_par - l_p).abs() < precision {
                last_par = l_p;
            }
            if first_par < f_p {
                first_par = f_p;
            }
            if last_par > l_p {
                last_par = l_p;
            }
            if (last_par - first_par) < precision {
                last_par = first_par + 2.0 * precision;
            }
        }
        self.base.init(first_par, last_par);
        self.base.nb_curves = 1;
    }

    /// `Build(Segment)` (`cxx:108-295`).
    pub fn build(&mut self, segment: bool) {
        let Some(curve) = self.curve.clone() else {
            return;
        };
        let first = self.base.split_values[0];
        let last = *self.base.split_values.last().unwrap();

        if self.base.split_values.len() > 2 {
            self.base.set_status(SHAPEEXTEND_DONE1);
        }

        if let Some(basis) = curve.trimmed_basis() {
            let bas: Arc<dyn Curve2d> = Arc::from(basis.clone_dyn());
            let mut spc = SplitCurve2d::new();
            spc.init(bas, first, last);
            spc.set_split_values(self.base.split_values());
            spc.build(segment);
            self.base.nb_curves = spc.resulting.len() as i32;
            if spc.resulting.len() == 1 {
                self.resulting = vec![Arc::new(Geom2dTrimmedCurve::new(
                    spc.resulting[0].clone(),
                    first,
                    last,
                )) as Arc<dyn Curve2d>];
            } else {
                self.resulting = spc.resulting;
            }
            self.base.or_status(spc.base.raw_status());
            return;
        }

        if let (Some(basis), Some(offset)) = (curve.offset_basis(), curve.offset_value()) {
            let bas: Arc<dyn Curve2d> = Arc::from(basis.clone_dyn());
            let mut spc = SplitCurve2d::new();
            spc.init(bas, first, last);
            spc.set_split_values(self.base.split_values());
            spc.build(segment);
            self.base.nb_curves = spc.resulting.len() as i32;
            self.resulting = spc
                .resulting
                .into_iter()
                .map(|piece| Arc::new(Geom2dOffsetCurve::new(piece, offset)) as Arc<dyn Curve2d>)
                .collect();
            self.base.or_status(spc.base.raw_status());
            return;
        }

        self.base.nb_curves = (self.base.split_values.len() - 1) as i32;
        self.resulting.clear();

        if self.base.nb_curves == 1 {
            let mut filled = true;
            if (curve.first_parameter() - first).abs() < PCONFUSION
                && (curve.last_parameter() - last).abs() < PCONFUSION
            {
                self.resulting.push(curve.clone());
            } else if !segment
                || (!curve.is_bspline2d() && !curve.is_bezier2d())
                || !self.base.status(SHAPEEXTEND_DONE2)
            {
                if curve.is_bspline2d() || curve.is_bezier2d() {
                    self.resulting
                        .push(segment_or_trim2d(&curve, first, last, &mut self.base));
                } else {
                    self.resulting.push(Arc::new(Geom2dTrimmedCurve::new(
                        deep_copy2d(&curve),
                        first,
                        last,
                    )) as Arc<dyn Curve2d>);
                }
            } else {
                filled = false;
            }
            if filled {
                return;
            }
        }

        if curve.is_bspline2d() {
            if let Some(bs) = curve.bspline_copy2d() {
                snap_knots2d(&bs, &mut self.base.split_values);
            }
        }

        for i in 0..self.base.nb_curves as usize {
            let firstt = self.base.split_values[i];
            let lastt = self.base.split_values[i + 1];
            let the_new = if segment {
                segment_or_trim2d(&curve, firstt, lastt, &mut self.base)
            } else {
                Arc::new(Geom2dTrimmedCurve::new(deep_copy2d(&curve), firstt, lastt))
                    as Arc<dyn Curve2d>
            };
            self.resulting.push(the_new);
        }
    }

    pub fn get_curves(&self) -> &[Arc<dyn Curve2d>] {
        &self.resulting
    }

    pub fn set_split_values(&mut self, values: &[f64]) {
        self.base.set_split_values(values);
    }

    pub fn split_values(&self) -> &[f64] {
        self.base.split_values()
    }

    pub fn compute(&mut self) {
        if self.continuity_criterion.is_some() {
            compute_continuity_2d(self);
        } else {
            self.base.compute();
        }
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute();
        self.build(segment);
    }

    pub fn status(&self, status: i32) -> bool {
        self.base.status(status)
    }

    pub(crate) fn take_status(&self) -> i32 {
        self.base.raw_status()
    }
}

fn snap_knots2d(bs: &Geom2dBSplineCurve, split: &mut [f64]) {
    let (knots, _) = bs.distinct_knots_and_mults();
    if knots.is_empty() {
        return;
    }
    let first_ind = 1i32;
    let last_ind = knots.len() as i32;
    let mut j = first_ind;
    for ii in 0..split.len() {
        let spval = split[ii];
        while j <= last_ind {
            let knot = knots[(j - 1) as usize];
            if spval > knot + PCONFUSION {
                j += 1;
                continue;
            }
            if spval < knot - PCONFUSION {
                break;
            }
            split[ii] = knot;
            break;
        }
        if j == last_ind {
            break;
        }
    }
}

fn segment_or_trim2d(
    curve: &Arc<dyn Curve2d>,
    first: f64,
    last: f64,
    base: &mut SplitCurve,
) -> Arc<dyn Curve2d> {
    if curve.is_bspline2d() {
        if let Some(mut bs) = curve.bspline_copy2d() {
            match bs.segment(first, last, PCONFUSION) {
                Ok(()) => {
                    base.or_status(SHAPEEXTEND_DONE3);
                    return Arc::new(bs);
                }
                Err(_) => {}
            }
        }
    }
    if curve.is_bezier2d() {
        if let Some(poles) = curve.poles2d() {
            let mut bez = match curve.bezier_weights2d() {
                Some(w) => Geom2dBezierCurve::rational(poles.clone(), w.to_vec())
                    .unwrap_or_else(|_| Geom2dBezierCurve::new(poles.clone()).unwrap()),
                None => Geom2dBezierCurve::new(poles).unwrap(),
            };
            bez.segment(first, last);
            base.or_status(SHAPEEXTEND_DONE3);
            return Arc::new(bez);
        }
    }
    Arc::new(Geom2dTrimmedCurve::new(deep_copy2d(curve), first, last)) as Arc<dyn Curve2d>
}
