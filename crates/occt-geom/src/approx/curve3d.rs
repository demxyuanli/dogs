//! `Approx_Curve3d` — approximate an `Adaptor3d_Curve` as a 3D B-spline.
//!
//! Source: `ModelingData/TKGeomBase/Approx/Approx_Curve3d.cxx:32-190`,
//! `.hxx:25-55`.
//!
//! Twin of [`super::curve2d::ApproxCurve2d`]: one 3D subspace through
//! [`ApproxAFunction3d`] with PrefAndRec cuts on C2/C3 intervals.
//!
//! `Curve->Trim(First, Last, PConfusion)` in the evaluator (`cxx:70-75`) is
//! modelled by [`GeomTrimmedCurveBasis`], which keeps basis parameters like
//! `Adaptor3d_Curve::Trim`.

use std::cell::RefCell;
use std::sync::Arc;

use occt_core::adv_approx::{ApproxAFunction3d, PrefAndRec};
use occt_core::kernel::geomabs::Shape;
use occt_core::precision::PCONFUSION;

use crate::bspline_curve::GeomBSplineCurve;
use crate::curve::Curve;
use crate::trimmed::GeomTrimmedCurveBasis;

/// `Approx_Curve3d` (`hxx:25-55`).
pub struct ApproxCurve3d {
    curve: Option<GeomBSplineCurve>,
    is_done: bool,
    has_result: bool,
    max_error: f64,
}

impl ApproxCurve3d {
    /// `Approx_Curve3d(Curve, Tol3d, Order, MaxSegments, MaxDegree)`
    /// (`cxx:107-162`).
    pub fn new(
        curve: Arc<dyn Curve>,
        tol3d: f64,
        order: Shape,
        max_segments: i32,
        max_degree: i32,
    ) -> Result<Self, String> {
        let first = curve.first_parameter();
        let last = curve.last_parameter();

        // `cxx:123-130`: PrefAndRec(CutPnts_C2, CutPnts_C3).
        let cut_c2 = curve.parameter_intervals(4);
        let cut_c3 = curve.parameter_intervals(5);
        let cut = PrefAndRec::new(cut_c2, cut_c3, 5.0)
            .map_err(|_| "AdvApprox_PrefAndRec".to_string())?;

        // Evaluator state: re-trim when StartEnd moves (`cxx:70-75`).
        let fonct: RefCell<Arc<dyn Curve>> = RefCell::new(Arc::new(
            GeomTrimmedCurveBasis::new(curve.clone(), first, last),
        ));
        let start_end = RefCell::new([first, last]);

        let eval = |a: f64, b: f64, par: f64, der: i32, res: &mut [f64]| -> i32 {
            // `cxx:64-68`.
            if res.len() != 3 {
                return 1;
            }
            {
                let mut se = start_end.borrow_mut();
                if a != se[0] || b != se[1] {
                    *fonct.borrow_mut() =
                        Arc::new(GeomTrimmedCurveBasis::new(curve.clone(), a, b));
                    se[0] = a;
                    se[1] = b;
                    let _ = PCONFUSION;
                }
            }
            let c = fonct.borrow();
            match der {
                0 => {
                    let p = c.d0(par);
                    res[0] = p.x();
                    res[1] = p.y();
                    res[2] = p.z();
                }
                1 => {
                    let (_, v1) = c.d1(par);
                    res[0] = v1.x();
                    res[1] = v1.y();
                    res[2] = v1.z();
                }
                2 => {
                    let (_, _, v2) = c.d2(par);
                    res[0] = v2.x();
                    res[1] = v2.y();
                    res[2] = v2.z();
                }
                _ => {
                    res[0] = 0.0;
                    res[1] = 0.0;
                    res[2] = 0.0;
                    return 3;
                }
            }
            0
        };

        // `cxx:135-147`: Num1DSS = Num2DSS = 0, Num3DSS = 1.
        let a_approx = ApproxAFunction3d::approx(
            first,
            last,
            order,
            max_degree,
            max_segments,
            tol3d,
            &cut,
            &eval,
        )
        .map_err(|_| "AdvApprox_ApproxAFunction".to_string())?;

        let mut this = Self {
            curve: None,
            is_done: a_approx.done,
            has_result: a_approx.has_result,
            max_error: 0.0,
        };
        if this.has_result {
            this.curve = Some(
                GeomBSplineCurve::from_poles_knots_mults(
                    a_approx.poles.clone(),
                    a_approx.knots.clone(),
                    a_approx.mults.clone(),
                    a_approx.degree as usize,
                )
                .map_err(|e| e.to_string())?,
            );
            this.max_error = a_approx.max_error;
        }
        Ok(this)
    }

    /// `Curve` (`cxx:164-167`).
    pub fn curve(&self) -> Option<&GeomBSplineCurve> {
        self.curve.as_ref()
    }

    /// `IsDone` (`cxx:169-172`).
    pub fn is_done(&self) -> bool {
        self.is_done
    }

    /// `HasResult` (`cxx:174-177`).
    pub fn has_result(&self) -> bool {
        self.has_result
    }

    /// `MaxError` (`cxx:179-182`).
    pub fn max_error(&self) -> f64 {
        self.max_error
    }

    /// `Dump` (`cxx:184-190`).
    pub fn dump(&self) -> String {
        let mut o = String::from("******* Dump of ApproxCurve *******\n");
        if let Some(c) = &self.curve {
            o.push_str(&format!("*******Degree     {}\n", c.degree()));
            o.push_str(&format!(
                "*******NbSegments {}\n",
                c.distinct_knots().len().saturating_sub(1)
            ));
            o.push_str(&format!("*******Error      {}\n", self.max_error));
        }
        o
    }
}
