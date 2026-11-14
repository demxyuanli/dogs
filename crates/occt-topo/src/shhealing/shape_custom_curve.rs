//! `ShapeCustom_Curve` (`ShapeCustom_Curve.cxx`).

use std::sync::Arc;

use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::Curve;

use crate::shhealing::shape_analysis_curve::is_closed_curve;

/// `ShapeCustom_Curve` (`ShapeCustom_Curve.hxx`).
pub struct ShapeCustomCurve {
    curve: Option<Arc<dyn Curve>>,
}

impl Default for ShapeCustomCurve {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeCustomCurve {
    /// `ShapeCustom_Curve()` (`cxx:22`).
    pub fn new() -> Self {
        Self { curve: None }
    }

    /// `ShapeCustom_Curve(C)` (`cxx:26-29`).
    pub fn with_curve(c: Arc<dyn Curve>) -> Self {
        let mut s = Self::new();
        s.init(c);
        s
    }

    /// `Init(C)` (`cxx:33-36`).
    pub fn init(&mut self, c: Arc<dyn Curve>) {
        self.curve = Some(c);
    }

    /// `ConvertToPeriodic(substitute, preci)` (`ShapeCustom_Curve.cxx:40-120`).
    pub fn convert_to_periodic(&mut self, substitute: bool, preci: f64) -> Option<Arc<dyn Curve>> {
        let Some(my) = self.curve.as_ref() else {
            return None;
        };
        let Some(bspl) = my.as_bspline_curve() else {
            return None;
        };
        let closed = is_closed_curve(my.as_ref(), preci);
        if !closed {
            return None;
        }
        let mut converted = false;
        let mut work = bspl.clone();
        if closed && !work.periodic() && work.nb_poles() > 3 {
            let mut set = true;
            let deg = work.degree() as i32;
            let nb_knots = work.distinct_knots().len() as i32;
            if work.multiplicity(1) == deg + 1 && work.multiplicity(nb_knots) == deg + 1 {
                let old_poles = work.poles.clone();
                let old_weights = work.weights.clone();
                let old_knots = work.distinct_knots().to_vec();
                let old_mults = work.multiplicities().to_vec();
                let nb = old_knots.len();
                let a = 0.5
                    * (work.distinct_knots()[1] - work.distinct_knots()[0]
                        + work.distinct_knots()[nb - 1]
                        - work.distinct_knots()[nb - 2]);
                let mut new_knots = vec![0.0; nb + 2];
                let mut new_mults = vec![0i32; nb + 2];
                new_knots[0] = old_knots[0] - a;
                new_knots[nb + 1] = old_knots[nb - 1] + a;
                new_mults[0] = 1;
                new_mults[nb + 1] = 1;
                for i in 1..=nb {
                    new_knots[i] = old_knots[i - 1];
                    new_mults[i] = old_mults[i - 1];
                }
                new_mults[1] = deg;
                new_mults[nb] = deg;
                let flat = occt_core::bspl::banded_interp::knot_sequence(
                    &new_knots,
                    &new_mults,
                    work.degree() as i32,
                );
                work = GeomBSplineCurve::from_parts(
                    old_poles,
                    old_weights,
                    flat,
                    work.degree(),
                    work.periodic(),
                );
            } else if work.multiplicity(1) > deg
                || work.multiplicity(nb_knots) > deg + 1
            {
                set = false;
            }
            if set {
                work.set_periodic();
                converted = true;
            }
        }
        if !converted {
            return None;
        }
        let new_curve: Arc<dyn Curve> = Arc::new(work);
        if substitute {
            self.curve = Some(new_curve.clone());
        }
        Some(new_curve)
    }
}
