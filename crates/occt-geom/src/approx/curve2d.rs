//! `Approx_Curve2d` — approximate an `Adaptor2d_Curve2d` as a 2D B-spline.
//!
//! Source: `ModelingData/TKGeomBase/Approx/Approx_Curve2d.cxx:103-195`,
//! `.hxx:25-55`.
//!
//! Reuses [`ApproxAFunction1dPair3d`] with `tol_3d: None` (Only2d: Num1DSS = 2,
//! Num2DSS = Num3DSS = 0), the same subspace layout `Approx_CurveOnSurface`
//! takes for `theOnly2d` (`Approx_CurveOnSurface.cxx:403-424`).
//!
//! `C2D->Trim(First, Last, PConfusion)` (`cxx:112`) discards its return; the
//! evaluator then re-trims when `StartEnd` moves (`cxx:70-75`). Here
//! [`TrimmedAdaptor2d`] is the span the PrefAndRec cut points and the
//! evaluator read — same as `Geom2dAdaptor_Curve::Trim`
//! (`Geom2dAdaptor_Curve.cxx:577-584`).

use std::sync::Arc;

use occt_core::adv_approx::{ApproxAFunction1dPair3d, PrefAndRec};
use occt_core::kernel::geomabs::Shape;
use occt_geom2d::adaptor_trim::TrimmedAdaptor2d;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::Geom2dBSplineCurve;

/// `Approx_Curve2d` (`hxx:25-55`).
pub struct ApproxCurve2d {
    curve: Option<Geom2dBSplineCurve>,
    is_done: bool,
    has_result: bool,
    max_error_2d_u: f64,
    max_error_2d_v: f64,
}

impl ApproxCurve2d {
    /// `Approx_Curve2d(C2D, First, Last, TolU, TolV, Continuity, MaxDegree,
    /// MaxSegments)` (`cxx:103-170`).
    pub fn new(
        c2d: Arc<dyn Curve2d>,
        first: f64,
        last: f64,
        tol_u: f64,
        tol_v: f64,
        continuity: Shape,
        max_degree: i32,
        max_segments: i32,
    ) -> Result<Self, String> {
        // `cxx:112` + evaluator domain: trim reports the approximation window.
        let trimmed: Arc<dyn Curve2d> =
            Arc::new(TrimmedAdaptor2d::new(c2d, first, last));

        // `cxx:120-127`: PrefAndRec(CutPnts_C2, CutPnts_C3), default Weight 5.
        let cut_c2 = trimmed.parameter_intervals(4);
        let cut_c3 = trimmed.parameter_intervals(5);
        let cut = PrefAndRec::new(cut_c2, cut_c3, 5.0)
            .map_err(|_| "AdvApprox_PrefAndRec".to_string())?;

        let eval = |_a: f64, _b: f64, par: f64, order: i32, res: &mut [f64]| -> i32 {
            // `cxx:61-64`, `:66-69`.
            if res.len() != 2 {
                return 1;
            }
            if par < first || par > last {
                return 2;
            }
            match order {
                0 => {
                    let p = trimmed.d0(par);
                    res[0] = p.x();
                    res[1] = p.y();
                }
                1 => {
                    let (_, v1) = trimmed.d1(par);
                    res[0] = v1.x();
                    res[1] = v1.y();
                }
                2 => {
                    let (_, _, v2) = trimmed.d2(par);
                    res[0] = v2.x();
                    res[1] = v2.y();
                }
                _ => {
                    res[0] = 0.0;
                    res[1] = 0.0;
                    return 3;
                }
            }
            0
        };

        // `cxx:133-145`: Num1DSS = 2, Num2DSS = Num3DSS = 0.
        let a_approx = ApproxAFunction1dPair3d::approx(
            first,
            last,
            continuity,
            max_degree,
            max_segments,
            tol_u,
            tol_v,
            None,
            &cut,
            &eval,
        )
        .map_err(|_| "AdvApprox_ApproxAFunction".to_string())?;

        let mut this = Self {
            curve: None,
            is_done: a_approx.done,
            has_result: a_approx.has_result,
            max_error_2d_u: 0.0,
            max_error_2d_v: 0.0,
        };
        if this.has_result {
            // `cxx:152-168`.
            let degree = a_approx.degree as usize;
            let flat = occt_core::bspl::banded_interp::knot_sequence(
                &a_approx.knots,
                &a_approx.mults,
                a_approx.degree,
            );
            this.curve = Some(
                Geom2dBSplineCurve::new(
                    a_approx.poles_1d_u.clone(),
                    a_approx.poles_1d_v.clone(),
                    flat,
                    degree,
                )
                .map_err(|e| e.to_string())?,
            );
            this.max_error_2d_u = a_approx.max_error_u;
            this.max_error_2d_v = a_approx.max_error_v;
        }
        Ok(this)
    }

    /// `IsDone` (`cxx:172-175`).
    pub fn is_done(&self) -> bool {
        self.is_done
    }

    /// `HasResult` (`cxx:177-180`).
    pub fn has_result(&self) -> bool {
        self.has_result
    }

    /// `Curve` (`cxx:182-185`).
    pub fn curve(&self) -> Option<&Geom2dBSplineCurve> {
        self.curve.as_ref()
    }

    /// `MaxError2dU` (`cxx:187-190`).
    pub fn max_error_2d_u(&self) -> f64 {
        self.max_error_2d_u
    }

    /// `MaxError2dV` (`cxx:192-195`).
    pub fn max_error_2d_v(&self) -> f64 {
        self.max_error_2d_v
    }
}
