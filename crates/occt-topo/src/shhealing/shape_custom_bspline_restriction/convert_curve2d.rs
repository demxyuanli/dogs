//! `ShapeCustom_BSplineRestriction::ConvertCurve2d` (`cxx:1497-1826`).

use std::sync::Arc;

use occt_core::convert::ParameterisationType;
use occt_core::precision::PCONFUSION;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::convert_approx_curve::Geom2dConvertApproxCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::curve_to_bspline_curve_bspl;
use occt_geom2d::offset::Geom2dOffsetCurve;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use super::helpers::{cont_to_integer, integer_to_geom_abs_shape, shape_from_continuity_u8};
use super::ShapeCustomBSplineRestriction;

fn curve2d_is_periodic(c: &dyn Curve2d) -> bool {
    let mut cur: Arc<dyn Curve2d> = Arc::from(c.clone_dyn());
    for _ in 0..32 {
        if let Some(basis) = cur.offset_basis() {
            cur = Arc::from(basis.clone_dyn());
            continue;
        }
        if let Some(basis) = cur.trimmed_basis() {
            cur = Arc::from(basis.clone_dyn());
            continue;
        }
        break;
    }
    cur.is_periodic()
}

impl ShapeCustomBSplineRestriction {
    /// `ConvertCurve2d` (`ShapeCustom_BSplineRestriction.cxx:1497-1826`).
    pub fn convert_curve2d(
        &mut self,
        a_curve: &dyn Curve2d,
        is_convert: bool,
        first: f64,
        last: f64,
        tol_cur: &mut f64,
        is_of: bool,
    ) -> Option<Arc<dyn Curve2d>> {
        if let Some(basis) = a_curve.trimmed_basis() {
            if let Some(res) =
                self.convert_curve2d(basis, is_convert, first, last, tol_cur, is_of)
            {
                return Some(res);
            }
            if is_convert {
                *tol_cur = PCONFUSION;
                return Some(Arc::from(a_curve.clone_dyn()));
            }
            return None;
        }

        if a_curve.is_line() && self.params.conv_curve2d {
            let p1 = a_curve.d0(first);
            let p2 = a_curve.d0(last);
            let flat = occt_core::bspl::banded_interp::knot_sequence(&[first, last], &[2, 2], 1);
            let res = Geom2dBSplineCurve::new(
                vec![p1.x(), p2.x()],
                vec![p1.y(), p2.y()],
                flat,
                1,
            )
            .ok()?;
            return Some(Arc::new(res));
        }

        let is_conic = a_curve.gp_circ2d().is_some()
            || a_curve.gp_elips2d().is_some()
            || a_curve.gp_hypr2d().is_some()
            || a_curve.gp_parab2d().is_some();
        if is_conic && self.params.conv_curve2d {
            let trimmed = Geom2dTrimmedCurve::new(Arc::from(a_curve.clone_dyn()), first, last);
            let approx = Geom2dConvertApproxCurve::new(
                &trimmed,
                self.tol2d,
                self.continuity2d,
                self.nb_max_seg,
                6,
            );
            let mut a_bspline = if approx.has_result() {
                approx.curve()?.clone()
            } else {
                curve_to_bspline_curve_bspl(&trimmed, ParameterisationType::QuasiAngular)?
            };
            let shift = first - a_bspline.first_parameter();
            if shift.abs() > PCONFUSION {
                let (mut knots, _) = a_bspline.distinct_knots_and_mults();
                for k in &mut knots {
                    *k += shift;
                }
                let _ = a_bspline.set_knots(&knots);
            }
            if let Some(res) =
                self.convert_curve2d(&a_bspline, is_convert, first, last, tol_cur, false)
            {
                return Some(res);
            }
            *tol_cur = PCONFUSION;
            return Some(Arc::new(a_bspline));
        }

        if a_curve.is_bezier2d() && self.params.conv_curve2d {
            let a_bspline =
                curve_to_bspline_curve_bspl(a_curve, ParameterisationType::QuasiAngular)?;
            if let Some(res) =
                self.convert_curve2d(&a_bspline, is_convert, first, last, tol_cur, false)
            {
                return Some(res);
            }
            *tol_cur = PCONFUSION;
            return Some(Arc::new(a_bspline));
        }

        if let Some(basis) = a_curve.offset_basis() {
            if is_of {
                let offset = a_curve.offset_value().unwrap_or(0.0);
                if let Some(res) =
                    self.convert_curve2d(basis, is_convert, first, last, tol_cur, true)
                {
                    if res.continuity() != 0 {
                        return Some(Arc::new(Geom2dOffsetCurve::new(res, offset)));
                    }
                    if let Some(out) =
                        self.convert_curve2d(a_curve, is_convert, first, last, tol_cur, false)
                    {
                        return Some(out);
                    }
                    if is_convert {
                        *tol_cur = PCONFUSION;
                        return Some(Arc::from(a_curve.clone_dyn()));
                    }
                    return None;
                }
                if is_convert {
                    *tol_cur = PCONFUSION;
                    return Some(Arc::from(a_curve.clone_dyn()));
                }
                return None;
            }
        }

        let is_bspline = a_curve.is_bspline2d();
        let is_bezier = a_curve.is_bezier2d();
        let is_offset_forced = a_curve.offset_basis().is_some() && !is_of;
        if !(is_bspline || is_bezier || is_offset_forced) {
            if is_convert {
                *tol_cur = PCONFUSION;
                return Some(Arc::from(a_curve.clone_dyn()));
            }
            return None;
        }

        if is_bspline {
            if let Some(bs) = a_curve.bspline_copy2d() {
                let (knots, _) = bs.distinct_knots_and_mults();
                let is_r = self.rational && bs.is_rational();
                if !is_r
                    && (bs.degree as i32) <= self.max_degree
                    && (knots.len() as i32 - 1) <= self.nb_max_seg
                {
                    if is_convert {
                        *tol_cur = PCONFUSION;
                        return Some(Arc::from(a_curve.clone_dyn()));
                    }
                    return None;
                }
            }
        }
        if is_bezier {
            let deg = a_curve
                .poles2d()
                .map(|p| p.len().saturating_sub(1) as i32)
                .unwrap_or(1);
            let is_r = self.rational && a_curve.bezier_weights2d().is_some();
            if !is_r && deg <= self.max_degree {
                if is_convert {
                    *tol_cur = PCONFUSION;
                    return Some(Arc::from(a_curve.clone_dyn()));
                }
                return None;
            }
        }

        let pf = a_curve.first_parameter();
        let pl = a_curve.last_parameter();
        let a_curve1: Arc<dyn Curve2d> = if curve2d_is_periodic(a_curve) && first != last {
            Arc::new(Geom2dTrimmedCurve::new(
                Arc::from(a_curve.clone_dyn()),
                first,
                last,
            ))
        } else if pf < (first - PCONFUSION) || pl > (last + PCONFUSION) {
            let f = first.max(pf);
            let l = last.min(pl);
            if f != l {
                Arc::new(Geom2dTrimmedCurve::new(Arc::from(a_curve.clone_dyn()), f, l))
            } else {
                Arc::from(a_curve.clone_dyn())
            }
        } else {
            Arc::from(a_curve.clone_dyn())
        };

        let mut a_c = cont_to_integer(self.continuity2d)
            .min(cont_to_integer(shape_from_continuity_u8(a_curve.continuity())));
        if a_c == 0 {
            a_c = cont_to_integer(self.continuity2d);
        }
        let a_c1 = a_c;
        let mut max_seg = self.nb_max_seg;
        let mut max_deg = self.max_degree;
        let mut a_c_loop = a_c;
        while a_c_loop >= 0 {
            let a_cont = integer_to_geom_abs_shape(a_c_loop);
            for _j in 1..=2 {
                let an_approx = Geom2dConvertApproxCurve::new(
                    a_curve1.as_ref(),
                    self.tol2d,
                    a_cont,
                    max_seg,
                    max_deg,
                );
                let done = an_approx.is_done();
                let Some(c_out) = an_approx.curve().cloned() else {
                    break;
                };
                let (knots, _) = c_out.distinct_knots_and_mults();
                let nbseg = knots.len().saturating_sub(1) as i32;
                let deg_c = c_out.degree as i32;
                let err_ok = an_approx.max_error() < self.tol2d.max(*tol_cur);
                if self.priority_degree && ((deg_c > max_deg) || !done || !err_ok) {
                    if max_seg < self.params.g_max_seg {
                        max_seg = self.params.g_max_seg;
                        a_c_loop = a_c1;
                        continue;
                    } else if is_convert {
                        *tol_cur = PCONFUSION;
                        return Some(Arc::from(a_curve.clone_dyn()));
                    }
                }
                if !self.priority_degree && ((nbseg >= max_seg) || !done || !err_ok) {
                    if max_deg < self.params.g_max_degree {
                        max_deg = self.params.g_max_degree;
                        a_c_loop = a_c1;
                        continue;
                    } else if is_convert {
                        *tol_cur = PCONFUSION;
                        return Some(Arc::from(a_curve.clone_dyn()));
                    }
                }
                self.convert = true;
                *tol_cur = an_approx.max_error();
                self.curve2d_error = self.curve2d_error.max(an_approx.max_error());
                return Some(Arc::new(c_out));
            }
            a_c_loop -= 1;
        }
        None
    }
}
