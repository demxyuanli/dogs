//! `ShapeCustom_BSplineRestriction::ConvertCurve` (`cxx:1086-1407`).

use std::sync::Arc;

use occt_core::convert::ParameterisationType;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::bspline_curve::GeomBSplineCurve;
use occt_geom::convert_bspl::curve_to_bspline_curve;
use occt_geom::offset::GeomOffsetCurve;
use occt_geom::trimmed::{GeomTrimmedCurve, GeomTrimmedCurveBasis};
use occt_geom::{Curve, GeomConvertApproxCurve};

use super::helpers::{
    cont_to_integer, curve_is_periodic, integer_to_geom_abs_shape, shape_from_continuity_u8,
};
use super::ShapeCustomBSplineRestriction;

impl ShapeCustomBSplineRestriction {
    /// `ConvertCurve` (`ShapeCustom_BSplineRestriction.cxx:1086-1407`).
    pub fn convert_curve(
        &mut self,
        a_curve: &dyn Curve,
        is_convert: bool,
        first: f64,
        last: f64,
        tol_cur: &mut f64,
        is_of: bool,
    ) -> Option<Arc<dyn Curve>> {
        if let Some((basis, _, _)) = a_curve.untrimmed_basis() {
            if let Some(res) =
                self.convert_curve(basis.as_ref(), is_convert, first, last, tol_cur, is_of)
            {
                return Some(res);
            }
            if is_convert {
                *tol_cur = CONFUSION;
                return Some(Arc::from(a_curve.clone_dyn()));
            }
            return None;
        }

        if a_curve.gp_line().is_some() && self.params.conv_curve3d {
            let p1 = a_curve.d0(first);
            let p2 = a_curve.d0(last);
            let res = GeomBSplineCurve::from_poles_knots_mults(
                vec![p1, p2],
                vec![first, last],
                vec![2, 2],
                1,
            )
            .ok()?;
            return Some(Arc::new(res));
        }

        let is_conic = a_curve.gp_circ().is_some()
            || a_curve.gp_ellipse().is_some()
            || a_curve.gp_hyperbola().is_some()
            || a_curve.gp_parabola().is_some();
        if is_conic && self.params.conv_curve3d {
            let trimmed = GeomTrimmedCurve::new(Arc::from(a_curve.clone_dyn()), first, last);
            let approx = GeomConvertApproxCurve::new(
                &trimmed,
                self.tol3d,
                self.continuity2d,
                self.nb_max_seg,
                6,
            );
            let mut a_bspline = if approx.has_result() {
                approx.curve()?.clone()
            } else {
                curve_to_bspline_curve(&trimmed, ParameterisationType::QuasiAngular).ok()?
            };
            let shift = first - a_bspline.first_parameter();
            if shift.abs() > PCONFUSION {
                let mut knots = a_bspline.distinct_knots().to_vec();
                for k in &mut knots {
                    *k += shift;
                }
                let _ = a_bspline.set_knots(&knots);
            }
            if let Some(res) =
                self.convert_curve(&a_bspline, is_convert, first, last, tol_cur, false)
            {
                return Some(res);
            }
            *tol_cur = PCONFUSION;
            return Some(Arc::new(a_bspline));
        }

        if a_curve.bezier_poles().is_some() && self.params.conv_curve3d {
            let a_bspline =
                curve_to_bspline_curve(a_curve, ParameterisationType::QuasiAngular).ok()?;
            if let Some(res) =
                self.convert_curve(&a_bspline, is_convert, first, last, tol_cur, false)
            {
                return Some(res);
            }
            *tol_cur = PCONFUSION;
            return Some(Arc::new(a_bspline));
        }

        if let Some((basis, offset)) = a_curve.offset_curve() {
            if is_of {
                let dir = a_curve.offset_curve_direction()?;
                if let Some(res) =
                    self.convert_curve(basis.as_ref(), is_convert, first, last, tol_cur, true)
                {
                    if res.continuity() != 0 {
                        // `ShapeCustom_BSplineRestriction.cxx:1212` re-wraps
                        // through `SetBasisCurve`, so the C0 test applies.
                        return GeomOffsetCurve::try_new(res, offset, dir, false)
                            .ok()
                            .map(|c| Some(Arc::new(c) as Arc<dyn Curve>))
                            .unwrap_or(None);
                    }
                    if let Some(out) =
                        self.convert_curve(a_curve, is_convert, first, last, tol_cur, false)
                    {
                        return Some(out);
                    }
                    if is_convert {
                        *tol_cur = CONFUSION;
                        return Some(Arc::from(a_curve.clone_dyn()));
                    }
                    return None;
                }
                if is_convert {
                    *tol_cur = CONFUSION;
                    return Some(Arc::from(a_curve.clone_dyn()));
                }
                return None;
            }
        }

        let is_bspline = a_curve.as_bspline_curve().is_some();
        let is_bezier = a_curve.bezier_poles().is_some();
        let is_offset_forced = a_curve.offset_curve().is_some() && !is_of;
        if !(is_bspline || is_bezier || is_offset_forced) {
            if is_convert {
                *tol_cur = CONFUSION;
                return Some(Arc::from(a_curve.clone_dyn()));
            }
            return None;
        }

        if let Some(bs) = a_curve.as_bspline_curve() {
            let is_r = self.rational && bs.is_rational();
            if !is_r
                && (bs.degree() as i32) <= self.max_degree
                && (bs.distinct_knots().len() as i32 - 1) <= self.nb_max_seg
            {
                if is_convert {
                    *tol_cur = CONFUSION;
                    return Some(Arc::from(a_curve.clone_dyn()));
                }
                return None;
            }
        }
        if is_bezier {
            let deg = a_curve.bezier_poles().map(|p| p.len().saturating_sub(1) as i32).unwrap_or(1);
            let is_r = self.rational && a_curve.bezier_weights().is_some();
            if !is_r && deg <= self.max_degree {
                if is_convert {
                    *tol_cur = CONFUSION;
                    return Some(Arc::from(a_curve.clone_dyn()));
                }
                return None;
            }
        }

        let pf = a_curve.first_parameter();
        let pl = a_curve.last_parameter();
        let a_curve1: Arc<dyn Curve> = if curve_is_periodic(a_curve) && first != last {
            Arc::new(GeomTrimmedCurveBasis::new(
                Arc::from(a_curve.clone_dyn()),
                first,
                last,
            ))
        } else if pf < (first - PCONFUSION) || pl > (last + PCONFUSION) {
            let f = first.max(pf);
            let l = last.min(pl);
            if f != l {
                Arc::new(GeomTrimmedCurveBasis::new(
                    Arc::from(a_curve.clone_dyn()),
                    f,
                    l,
                ))
            } else {
                Arc::from(a_curve.clone_dyn())
            }
        } else {
            Arc::from(a_curve.clone_dyn())
        };

        let mut a_c = cont_to_integer(self.continuity3d)
            .min(cont_to_integer(shape_from_continuity_u8(a_curve.continuity())));
        if a_c == 0 {
            a_c = cont_to_integer(self.continuity3d);
        }
        let a_c1 = a_c;
        let mut max_seg = self.nb_max_seg;
        let mut max_deg = self.max_degree;
        let mut a_c_loop = a_c;
        while a_c_loop >= 0 {
            for _j in 1..=2 {
                let a_cont = integer_to_geom_abs_shape(a_c_loop);
                let an_approx =
                    GeomConvertApproxCurve::new(a_curve1.as_ref(), self.tol3d, a_cont, max_seg, max_deg);
                let done = an_approx.is_done();
                let Some(c_out) = an_approx.curve().cloned() else {
                    break;
                };
                let nbseg = c_out.distinct_knots().len().saturating_sub(1) as i32;
                let deg_c = c_out.degree() as i32;
                let err_ok = an_approx.max_error() < (*tol_cur).max(self.tol3d);
                if self.priority_degree && ((deg_c > max_deg) || !done || !err_ok) {
                    if max_seg < self.params.g_max_seg {
                        max_seg = self.params.g_max_seg;
                        a_c_loop = a_c1;
                        continue;
                    } else if is_convert {
                        *tol_cur = CONFUSION;
                        return Some(Arc::from(a_curve.clone_dyn()));
                    }
                }
                if !self.priority_degree
                    && ((nbseg > self.params.g_max_seg) || !done || !err_ok)
                {
                    if max_deg < self.params.g_max_degree {
                        max_deg = self.params.g_max_degree;
                        a_c_loop = a_c1;
                        continue;
                    } else if is_convert {
                        *tol_cur = CONFUSION;
                        return Some(Arc::from(a_curve.clone_dyn()));
                    }
                }
                self.convert = true;
                *tol_cur = an_approx.max_error();
                self.curve3d_error = self.curve3d_error.max(an_approx.max_error());
                return Some(Arc::new(c_out));
            }
            a_c_loop -= 1;
        }
        None
    }
}
