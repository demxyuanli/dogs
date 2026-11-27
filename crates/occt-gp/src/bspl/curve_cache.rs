//! `BSplCLib_Cache` for 2D and 3D curves.
//! Source: `BSplCLib_Cache.cxx` / `BSplCLib_Cache.hxx`,
//! `BSplCLib_BuildCache` Array2 (`BSplCLib_CurveComputation.pxx:1613-1672`).

use crate::bspl::cache_params::CacheParams;
use crate::bspl::coefs::{eval_polynomial, no_derivative_eval_polynomial};
use crate::bspl::curve_eval::{prepare_curve_eval, prepare_curve_eval_2d};
use crate::bspl::bohm::bohm;
use crate::bspl::plib_rational::rational_derivatives;
use crate::gp::{GpPnt, GpPnt2d, GpVec};

/// Cached span evaluator for Bezier / B-spline curves (`BSplCLib_Cache`).
#[derive(Debug, Clone)]
pub struct CurveCache {
    is_rational: bool,
    params: CacheParams,
    /// Row length in floats (`myRowLength`): 2 or 3 (with weight).
    row_length: usize,
    /// Flat poles/weights: `(degree+1) * row_length` floats.
    poles_weights: Vec<f64>,
}

impl CurveCache {
    /// `BSplCLib_Cache` 2d constructor (`cxx:28-38`).
    pub fn new_2d(
        degree: i32,
        periodic: bool,
        flat_knots: &[f64],
        weights: Option<&[f64]>,
    ) -> Self {
        let is_rational = weights.is_some();
        let row_length = if is_rational { 3 } else { 2 };
        Self {
            is_rational,
            params: CacheParams::new(degree, periodic, flat_knots),
            row_length,
            poles_weights: vec![0.0; ((degree + 1) as usize) * row_length],
        }
    }

    /// `IsCacheValid` (`cxx:56-59`).
    pub fn is_cache_valid(&self, parameter: f64) -> bool {
        self.params.is_cache_valid(parameter)
    }

    /// `BuildCache` for 2d poles (`cxx:63-89`).
    pub fn build_cache_2d(
        &mut self,
        parameter: f64,
        flat_knots: &[f64],
        poles: &[GpPnt2d],
        weights: Option<&[f64]>,
    ) {
        // `BSplCLib_Cache::BuildCache` (`cxx:63-89`): PeriodicNormalization,
        // LocateParameter, then `BSplCLib::BuildCache(SpanStart, SpanLength, ...)`.
        // Curve cache uses the span start / full length — NOT the BSplSLib mid-span
        // / half-length frame used by `SurfaceCache`.
        let mut new_u = self.params.periodic_normalization(parameter);
        new_u = self.params.locate_parameter(new_u, flat_knots);
        self.poles_weights = build_curve_cache_array_2d(
            self.params.span_start,
            self.params.span_length,
            self.params.is_periodic,
            self.params.degree,
            self.params.span_index,
            flat_knots,
            poles,
            weights,
            self.is_rational,
        );
        let _ = new_u;
    }

    /// `D0` for `gp_Pnt2d` (`cxx:190-195`).
    pub fn d0_2d(&self, parameter: f64) -> GpPnt2d {
        // `BSplCLib_Cache::D0` (`cxx:190-195`):
        // `(param - SpanStart) / SpanLength` — full span, not mid-span.
        let local = self.params.periodic_normalization(parameter);
        let local = (local - self.params.span_start) / self.params.span_length;
        self.d0_local_2d(local)
    }

    /// `D0Local` for `gp_Pnt2d` (`cxx:334-350`).
    fn d0_local_2d(&self, local_param: f64) -> GpPnt2d {
        let point = no_derivative_eval_polynomial(
            local_param,
            self.params.degree,
            self.row_length as i32,
            &self.poles_weights,
        );
        let mut p = GpPnt2d::new(
            point.first().copied().unwrap_or(0.0),
            point.get(1).copied().unwrap_or(0.0),
        );
        if self.is_rational {
            let w = point.get(2).copied().unwrap_or(1.0);
            if w.abs() > 0.0 {
                p = GpPnt2d::new(p.x() / w, p.y() / w);
            }
        }
        p
    }
}

/// `BSplCLib_BuildCache` Array2 for `Dimension == 2` (`pxx:1613-1672`).
fn build_curve_cache_array_2d(
    parameter: f64,
    span_domain: f64,
    periodic: bool,
    degree: i32,
    span_index: i32,
    flat_knots: &[f64],
    poles: &[GpPnt2d],
    weights: Option<&[f64]>,
    is_rational_on_param: bool,
) -> Vec<f64> {
    let mut prep = prepare_curve_eval_2d(
        parameter,
        span_index,
        degree,
        periodic,
        poles,
        weights,
        flat_knots,
        None,
    );
    let cache_shift = if is_rational_on_param && !prep.rational {
        prep.dim + 1
    } else {
        prep.dim
    };
    bohm(
        prep.u,
        degree,
        degree,
        &prep.knots,
        prep.dim,
        &mut prep.poles,
    );
    let rows = (degree + 1) as usize;
    let cols = cache_shift as usize;
    let mut out = vec![0.0f64; rows * cols];
    let mut coeff = 1.0e0;
    let mut poly = 0usize;
    let mut cache = 0usize;
    for _i in 0..=degree {
        for j in 0..prep.dim as usize {
            if cache + j < out.len() && poly + j < prep.poles.len() {
                out[cache + j] = prep.poles[poly + j] * coeff;
            }
        }
        coeff *= span_domain / ((_i + 1) as f64);
        poly += prep.dim as usize;
        cache += prep.dim as usize;
        if cache_shift > prep.dim {
            if cache < out.len() {
                out[cache] = 0.0;
            }
            cache += 1;
        }
    }
    if cache_shift > prep.dim && !out.is_empty() {
        // `pxx:1666-1670`: weight of the constant term is 1.
        let w_col = cache_shift as usize - 1;
        if w_col < cols {
            out[w_col] = 1.0;
        }
    }
    out
}

/// Cached span evaluator for 3D Bezier / B-spline curves (`BSplCLib_Cache`,
/// the `gp_Pnt` arm of `BSplCLib_Cache.cxx`).
///
/// `GeomAdaptor_Curve::EvalD0/EvalD1/EvalD2` route every non-boundary
/// B-spline evaluation through this cache (`GeomAdaptor_Curve.cxx:719-737`,
/// `:806-825`, `:894-913`): the span's poles are converted to power-basis
/// coefficients around the span start, so the value is a `PLib` polynomial
/// evaluation (normalized by `SpanLength`) instead of a de Boor `Bohm` pass.
#[derive(Debug, Clone)]
pub struct CurveCache3d {
    is_rational: bool,
    params: CacheParams,
    /// Row length in floats (`myRowLength`): 3 or 4 (with weight).
    row_length: usize,
    /// Flat power-basis poles/weights: `(degree+1) * row_length` floats.
    poles_weights: Vec<f64>,
}

impl CurveCache3d {
    /// `BSplCLib_Cache` 3d constructor (`cxx:42-53`).
    pub fn new_3d(
        degree: i32,
        periodic: bool,
        flat_knots: &[f64],
        weights: Option<&[f64]>,
    ) -> Self {
        let is_rational = weights.is_some();
        let row_length = if is_rational { 4 } else { 3 };
        Self {
            is_rational,
            params: CacheParams::new(degree, periodic, flat_knots),
            row_length,
            poles_weights: vec![0.0; ((degree + 1) as usize) * row_length],
        }
    }

    /// `IsCacheValid` (`cxx:56-59`).
    pub fn is_cache_valid(&self, parameter: f64) -> bool {
        self.params.is_cache_valid(parameter)
    }

    /// `BuildCache` for 3d poles (`cxx:93-117`).
    pub fn build_cache_3d(
        &mut self,
        parameter: f64,
        flat_knots: &[f64],
        poles: &[GpPnt],
        weights: Option<&[f64]>,
    ) {
        // `BSplCLib_Cache::BuildCache` (`cxx:93-117`): PeriodicNormalization,
        // LocateParameter, then `BSplCLib::BuildCache(SpanStart, SpanLength, ...)`.
        let new_u = self.params.periodic_normalization(parameter);
        let _ = self.params.locate_parameter(new_u, flat_knots);
        self.poles_weights = build_curve_cache_array_3d(
            self.params.span_start,
            self.params.span_length,
            self.params.is_periodic,
            self.params.degree,
            self.params.span_index,
            flat_knots,
            poles,
            weights,
            self.is_rational,
        );
    }

    /// `D0` for `gp_Pnt` (`cxx:197-202`).
    pub fn d0_3d(&self, parameter: f64) -> GpPnt {
        self.d0_local(self.local_parameter(parameter))
    }

    /// `D1` for `gp_Pnt`/`gp_Vec` (`cxx:234-239`).
    pub fn d1_3d(&self, parameter: f64) -> (GpPnt, GpVec) {
        let local = self.local_parameter(parameter);
        let mut deriv = [0.0f64; 8];
        self.calculate_derivative_local(local, 1, &mut deriv);
        let dim = self.derivative_dimension();
        (
            GpPnt::new(deriv[0], deriv[1], deriv[2]),
            GpVec::new(deriv[dim], deriv[dim + 1], deriv[dim + 2]),
        )
    }

    /// `D2` for `gp_Pnt`/`gp_Vec`/`gp_Vec` (`cxx:261-272`).
    pub fn d2_3d(&self, parameter: f64) -> (GpPnt, GpVec, GpVec) {
        let local = self.local_parameter(parameter);
        let mut deriv = [0.0f64; 12];
        self.calculate_derivative_local(local, 2, &mut deriv);
        let dim = self.derivative_dimension();
        let shift = dim << 1;
        (
            GpPnt::new(deriv[0], deriv[1], deriv[2]),
            GpVec::new(deriv[dim], deriv[dim + 1], deriv[dim + 2]),
            GpVec::new(deriv[shift], deriv[shift + 1], deriv[shift + 2]),
        )
    }

    /// `(param - SpanStart) / SpanLength` (`cxx:236-237`).
    fn local_parameter(&self, parameter: f64) -> f64 {
        let local = self.params.periodic_normalization(parameter);
        (local - self.params.span_start) / self.params.span_length
    }

    /// `aDim = myIsRational ? myRowLength - 1 : myRowLength`.
    fn derivative_dimension(&self) -> usize {
        if self.is_rational {
            self.row_length - 1
        } else {
            self.row_length
        }
    }

    /// `calculateDerivativeLocal` (`cxx:133-186`).
    fn calculate_derivative_local(&self, local_param: f64, derivative: i32, out: &mut [f64]) {
        let a_dimension = self.row_length;
        let mut tmp = [0.0f64; 16];
        let pnt_deriv: &mut [f64] = if self.is_rational { &mut tmp } else { out };
        // "When the degree of curve is lesser than the requested derivative,
        // nullify array cells corresponding to greater derivatives" (`cxx:147-156`).
        let mut a_derivative = derivative;
        if !self.is_rational && self.params.degree < derivative {
            a_derivative = self.params.degree;
            let from = (self.params.degree as usize) * a_dimension;
            let to = (((derivative + 1) as usize) * a_dimension).min(pnt_deriv.len());
            for ind in from..to {
                pnt_deriv[ind] = 0.0;
            }
        }
        let res = eval_polynomial(
            local_param,
            a_derivative,
            self.params.degree,
            a_dimension as i32,
            &self.poles_weights,
        );
        let n = res.len().min(pnt_deriv.len());
        pnt_deriv[..n].copy_from_slice(&res[..n]);
        // Unnormalize derivatives since those are computed normalized
        // (`cxx:165-177`): `aFactor /= SpanLength` per order.
        let mut factor = 1.0;
        for deriv in 1..=a_derivative {
            factor /= self.params.span_length;
            for ind in 0..a_dimension {
                let idx = (a_dimension as i32 * deriv) as usize + ind;
                if idx < pnt_deriv.len() {
                    pnt_deriv[idx] *= factor;
                }
            }
        }
        if self.is_rational {
            // `PLib::RationalDerivative` (`cxx:178-185`).
            let res = rational_derivatives(self.params.degree, a_derivative, &tmp);
            let n = res.len().min(out.len());
            out[..n].copy_from_slice(&res[..n]);
        }
    }

    /// `D0Local` for `gp_Pnt` (`cxx:208-224`).
    fn d0_local(&self, local_param: f64) -> GpPnt {
        let point = no_derivative_eval_polynomial(
            local_param,
            self.params.degree,
            self.row_length as i32,
            &self.poles_weights,
        );
        let p = GpPnt::new(
            point.first().copied().unwrap_or(0.0),
            point.get(1).copied().unwrap_or(0.0),
            point.get(2).copied().unwrap_or(0.0),
        );
        if self.is_rational {
            // `thePoint.ChangeCoord().Divide(aPoint[3])` (`cxx:221-223`).
            let w = point.get(3).copied().unwrap_or(1.0);
            if w.abs() > 0.0 {
                return GpPnt::new(p.x() / w, p.y() / w, p.z() / w);
            }
        }
        p
    }
}

/// `BSplCLib_BuildCache` Array2 for `Dimension == 3` (`pxx:1613-1672`).
fn build_curve_cache_array_3d(
    parameter: f64,
    span_domain: f64,
    periodic: bool,
    degree: i32,
    span_index: i32,
    flat_knots: &[f64],
    poles: &[GpPnt],
    weights: Option<&[f64]>,
    is_rational_on_param: bool,
) -> Vec<f64> {
    let mut prep = prepare_curve_eval(
        parameter,
        span_index,
        degree,
        periodic,
        poles,
        weights,
        flat_knots,
        None,
    );
    let cache_shift = if is_rational_on_param && !prep.rational {
        prep.dim + 1
    } else {
        prep.dim
    };
    bohm(
        prep.u,
        degree,
        degree,
        &prep.knots,
        prep.dim,
        &mut prep.poles,
    );
    let rows = (degree + 1) as usize;
    let cols = cache_shift as usize;
    let mut out = vec![0.0f64; rows * cols];
    let mut coeff = 1.0e0;
    let mut poly = 0usize;
    let mut cache = 0usize;
    for _i in 0..=degree {
        for j in 0..prep.dim as usize {
            if cache + j < out.len() && poly + j < prep.poles.len() {
                out[cache + j] = prep.poles[poly + j] * coeff;
            }
        }
        coeff *= span_domain / ((_i + 1) as f64);
        poly += prep.dim as usize;
        cache += prep.dim as usize;
        if cache_shift > prep.dim {
            if cache < out.len() {
                out[cache] = 0.0;
            }
            cache += 1;
        }
    }
    if cache_shift > prep.dim && !out.is_empty() {
        // `pxx:1666-1670`: weight of the constant term is 1.
        let w_col = cache_shift as usize - 1;
        if w_col < cols {
            out[w_col] = 1.0;
        }
    }
    out
}
