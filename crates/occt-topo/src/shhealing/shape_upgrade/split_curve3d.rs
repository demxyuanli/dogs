//! `ShapeUpgrade_SplitCurve3d` (`ShapeUpgrade_SplitCurve3d.cxx:38-325`).

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::PCONFUSION;
use occt_geom::bezier_curve::GeomBezierCurve;
use occt_geom::trimmed::GeomTrimmedCurve;
use occt_geom::{Curve, GeomOffsetCurve};

use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3};

use super::split_curve::SplitCurve;
use super::split_curve3d_continuity::compute_continuity_3d;

fn is_periodic_curve(c: &dyn Curve) -> bool {
    let mut cur: Option<Arc<dyn Curve>> = None;
    let mut view: &dyn Curve = c;
    for _ in 0..32 {
        if let Some((basis, _)) = view.offset_curve() {
            cur = Some(basis);
            view = cur.as_ref().unwrap().as_ref();
            continue;
        }
        if view.is_geom_trimmed() {
            if let Some((basis, _, _)) = view.untrimmed_basis() {
                cur = Some(basis);
                view = cur.as_ref().unwrap().as_ref();
                continue;
            }
        }
        break;
    }
    view.is_periodic()
}

fn deep_copy(c: &Arc<dyn Curve>) -> Arc<dyn Curve> {
    if let Some(bs) = c.as_bspline_curve() {
        return Arc::new(bs.clone());
    }
    if let Some(poles) = c.bezier_poles() {
        let bez = match c.bezier_weights() {
            Some(w) => GeomBezierCurve::with_weights(poles.to_vec(), w.to_vec())
                .or_else(|_| GeomBezierCurve::new(poles.to_vec())),
            None => GeomBezierCurve::new(poles.to_vec()),
        };
        if let Ok(b) = bez {
            return Arc::new(b);
        }
    }
    if let Some((basis, f, l)) = c.geom_trimmed_immediate() {
        return Arc::new(GeomTrimmedCurve::new(deep_copy(&basis), f, l));
    }
    if let Some((basis, offset)) = c.offset_curve() {
        let dir = c
            .offset_curve_direction()
            .unwrap_or_else(occt_core::gp::GpDir::default_dir);
        return Arc::new(GeomOffsetCurve::new(deep_copy(&basis), offset, dir));
    }
    // Shared handle: OCCT Copy of an immutable elementary curve is observationally
    // equivalent for the Build paths that only wrap it in a trim.
    c.clone()
}

/// `ShapeUpgrade_SplitCurve3d`.
#[derive(Clone)]
pub struct SplitCurve3d {
    base: SplitCurve,
    /// `myCurve`.
    curve: Option<Arc<dyn Curve>>,
    /// `myResultingCurves`.
    resulting: Vec<Arc<dyn Curve>>,
    /// When set, `Compute` uses `SplitCurve3dContinuity` (`cxx:78-236`).
    continuity_criterion: Option<GeomAbsShape>,
    continuity_tol: f64,
}

impl Default for SplitCurve3d {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitCurve3d {
    /// `ShapeUpgrade_SplitCurve3d()` (`cxx:38`).
    pub fn new() -> Self {
        Self {
            base: SplitCurve::new(),
            curve: None,
            resulting: Vec::new(),
            continuity_criterion: None,
            continuity_tol: PCONFUSION,
        }
    }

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

    pub fn curve(&self) -> Option<&Arc<dyn Curve>> {
        self.curve.as_ref()
    }

    pub(crate) fn set_curve(&mut self, c: Arc<dyn Curve>) {
        self.curve = Some(c);
    }

    /// `Init(C)` (`cxx:42-45`).
    pub fn init_full(&mut self, c: Arc<dyn Curve>) {
        let (f, l) = (c.first_parameter(), c.last_parameter());
        self.init(c, f, l);
    }

    /// `Init(C, First, Last)` (`cxx:49-103`).
    pub fn init(&mut self, c: Arc<dyn Curve>, first: f64, last: f64) {
        let copy = deep_copy(&c);
        self.curve = Some(copy.clone());
        let precision = PCONFUSION;
        let mut first_par = first;
        let mut last_par = last;
        let mut a_curve = copy.clone();
        if a_curve.is_geom_trimmed() {
            if let Some((basis, _, _)) = a_curve.untrimmed_basis() {
                a_curve = basis;
            }
        }
        if !is_periodic_curve(c.as_ref()) {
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

    /// `Build(Segment)` (`cxx:107-317`).
    pub fn build(&mut self, segment: bool) {
        let Some(curve) = self.curve.clone() else {
            return;
        };
        let mut first = self.base.split_values[0];
        let mut last = *self.base.split_values.last().unwrap();

        if self.base.split_values.len() > 2 {
            self.base.set_status(SHAPEEXTEND_DONE1);
        }

        if curve.is_geom_trimmed() {
            if let Some((bas, _, _)) = curve.untrimmed_basis() {
                let mut spc = SplitCurve3d::new();
                spc.init(bas, first, last);
                spc.set_split_values(self.base.split_values());
                spc.build(segment);
                self.base.nb_curves = spc.resulting.len() as i32;
                if spc.resulting.len() == 1 {
                    self.resulting = vec![Arc::new(GeomTrimmedCurve::new(
                        spc.resulting[0].clone(),
                        first,
                        last,
                    )) as Arc<dyn Curve>];
                } else {
                    self.resulting = spc.resulting;
                }
                self.base.or_status(spc.base.raw_status());
                return;
            }
        }

        if let Some((bas, offset)) = curve.offset_curve() {
            let dir = curve
                .offset_curve_direction()
                .unwrap_or_else(occt_core::gp::GpDir::default_dir);
            let mut spc = SplitCurve3d::new();
            spc.init(bas, first, last);
            spc.set_split_values(self.base.split_values());
            spc.build(segment);
            self.base.nb_curves = spc.resulting.len() as i32;
            self.resulting = spc
                .resulting
                .into_iter()
                // `ShapeUpgrade_SplitCurve3d.cxx:155` re-wraps each piece
                // through `SetBasisCurve`, so the C0 test applies; a rejection
                // is unreachable because the wrapped curve already passed it.
                .filter_map(|piece| {
                    GeomOffsetCurve::try_new(piece, offset, dir, false)
                        .ok()
                        .map(|c| Arc::new(c) as Arc<dyn Curve>)
                })
                .collect();
            self.base.or_status(spc.base.raw_status());
            return;
        }

        if !is_periodic_curve(curve.as_ref()) {
            let precision = PCONFUSION;
            let first_par = curve.first_parameter();
            let last_par = curve.last_parameter();
            if (first - first_par).abs() < precision {
                first = first_par;
            }
            if (last - last_par).abs() < precision {
                last = last_par;
            }
            if first < first_par {
                first = first_par;
                self.base.split_values[0] = first;
            }
            if last > last_par {
                last = last_par;
                let n = self.base.split_values.len();
                self.base.split_values[n - 1] = last;
            }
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
                || (curve.as_bspline_curve().is_none() && curve.bezier_poles().is_none())
                || !self.base.status(SHAPEEXTEND_DONE2)
            {
                self.resulting.push(Arc::new(GeomTrimmedCurve::new(
                    deep_copy(&curve),
                    first,
                    last,
                )) as Arc<dyn Curve>);
            } else {
                filled = false;
            }
            if filled {
                return;
            }
        }

        if let Some(bs) = curve.as_bspline_curve() {
            let first_ind = bs.first_u_knot_index();
            let last_ind = bs.last_u_knot_index();
            let knots = bs.distinct_knots();
            let mut j = first_ind;
            for ii in 0..self.base.split_values.len() {
                let spval = self.base.split_values[ii];
                while j <= last_ind {
                    let knot = knots[(j - 1) as usize];
                    if spval > knot + PCONFUSION {
                        j += 1;
                        continue;
                    }
                    if spval < knot - PCONFUSION {
                        break;
                    }
                    self.base.split_values[ii] = knot;
                    break;
                }
                if j == last_ind {
                    break;
                }
            }
        }

        for i in 0..self.base.nb_curves as usize {
            let firstt = self.base.split_values[i];
            let lastt = self.base.split_values[i + 1];
            let the_new: Arc<dyn Curve> = if segment {
                if let Some(bs) = curve.as_bspline_curve() {
                    let mut copy = bs.clone();
                    match copy.segment(firstt, lastt, PCONFUSION) {
                        Ok(()) => {
                            self.base.or_status(SHAPEEXTEND_DONE3);
                            Arc::new(copy) as Arc<dyn Curve>
                        }
                        Err(_) => Arc::new(GeomTrimmedCurve::new(
                            deep_copy(&curve),
                            firstt,
                            lastt,
                        )) as Arc<dyn Curve>,
                    }
                } else if let Some(poles) = curve.bezier_poles() {
                    let mut bez = match curve.bezier_weights() {
                        Some(w) => GeomBezierCurve::with_weights(poles.to_vec(), w.to_vec())
                            .unwrap_or_else(|_| GeomBezierCurve::new(poles.to_vec()).unwrap()),
                        None => GeomBezierCurve::new(poles.to_vec()).unwrap(),
                    };
                    bez.segment(firstt, lastt);
                    self.base.or_status(SHAPEEXTEND_DONE3);
                    Arc::new(bez) as Arc<dyn Curve>
                } else {
                    Arc::new(GeomTrimmedCurve::new(deep_copy(&curve), firstt, lastt))
                        as Arc<dyn Curve>
                }
            } else {
                Arc::new(GeomTrimmedCurve::new(deep_copy(&curve), firstt, lastt)) as Arc<dyn Curve>
            };
            self.resulting.push(the_new);
        }
    }

    /// `GetCurves` (`cxx:321-325`).
    pub fn get_curves(&self) -> &[Arc<dyn Curve>] {
        &self.resulting
    }

    /// Replace the Build result list (used by ConvertCurve3dToBezier::Build).
    pub fn set_resulting_curves(&mut self, curves: Vec<Arc<dyn Curve>>) {
        self.resulting = curves;
        self.base.nb_curves = self.resulting.len() as i32;
    }

    pub fn set_split_values(&mut self, values: &[f64]) {
        self.base.set_split_values(values);
    }

    pub fn split_values(&self) -> &[f64] {
        self.base.split_values()
    }

    pub fn compute(&mut self) {
        if self.continuity_criterion.is_some() {
            compute_continuity_3d(self);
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

    pub(crate) fn base_mut(&mut self) -> &mut SplitCurve {
        &mut self.base
    }

    pub(crate) fn take_status(&self) -> i32 {
        self.base.raw_status()
    }
}

