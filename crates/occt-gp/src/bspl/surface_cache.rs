//! `BSplSLib_Cache`. Source: `BSplSLib_Cache.cxx` / `BSplSLib_Cache.hxx`.

use crate::bspl::build_cache::build_cache_array;
use crate::bspl::cache_params::CacheParams;
use crate::bspl::coefs::{eval_polynomial, no_derivative_eval_polynomial};
use crate::bspl::rational_derivative::rational_derivative;
use crate::gp::{GpPnt, GpVec};

/// Cached span evaluator for Bezier / B-spline surfaces.
/// Source: `BSplSLib_Cache`.
#[derive(Debug, Clone)]
pub struct SurfaceCache {
    is_rational: bool,
    params_u: CacheParams,
    params_v: CacheParams,
    /// Flat poles/weights: `rows = max(deg)+1`, each row
    /// `dim * (min(deg)+1)` floats (`hxx:154-159`).
    poles_weights: Vec<f64>,
    /// Row length in floats (`myPolesWeights->RowLength()`).
    cache_cols: usize,
    /// Number of rows (`max(deg)+1`).
    cache_rows: usize,
}

impl SurfaceCache {
    /// `BSplSLib_Cache::BSplSLib_Cache` (`cxx:232-248`).
    pub fn new(
        degree_u: i32,
        periodic_u: bool,
        flat_knots_u: &[f64],
        degree_v: i32,
        periodic_v: bool,
        flat_knots_v: &[f64],
        weights: Option<&[Vec<f64>]>,
    ) -> Self {
        let is_rational = weights.is_some();
        let min_degree = degree_u.min(degree_v);
        let max_degree = degree_u.max(degree_v);
        let pw_col = if is_rational { 4 } else { 3 };
        let cache_cols = (pw_col * (min_degree + 1)) as usize;
        let cache_rows = (max_degree + 1) as usize;
        Self {
            is_rational,
            params_u: CacheParams::new(degree_u, periodic_u, flat_knots_u),
            params_v: CacheParams::new(degree_v, periodic_v, flat_knots_v),
            poles_weights: vec![0.0; cache_rows * cache_cols],
            cache_cols,
            cache_rows,
        }
    }

    /// `IsCacheValid` (`cxx:252-255`).
    pub fn is_cache_valid(&self, u: f64, v: f64) -> bool {
        self.params_u.is_cache_valid(u) && self.params_v.is_cache_valid(v)
    }

    /// `BuildCache` (`cxx:259-297`).
    pub fn build_cache(
        &mut self,
        u: f64,
        v: f64,
        flat_knots_u: &[f64],
        flat_knots_v: &[f64],
        poles: &[Vec<GpPnt>],
        weights: Option<&[Vec<f64>]>,
    ) {
        // `cxx:266-271`: PeriodicNormalization before LocateParameter.
        let mut new_u = self.params_u.periodic_normalization(u);
        let mut new_v = self.params_v.periodic_normalization(v);
        new_u = self.params_u.locate_parameter(new_u, flat_knots_u);
        new_v = self.params_v.locate_parameter(new_v, flat_knots_v);

        // `cxx:276-279`: BSplSLib span mid / half-length convention.
        let span_length_u = 0.5 * self.params_u.span_length;
        let span_start_u = self.params_u.span_start + span_length_u;
        let span_length_v = 0.5 * self.params_v.span_length;
        let span_start_v = self.params_v.span_start + span_length_v;

        let flat = build_cache_array(
            span_start_u,
            span_start_v,
            span_length_u,
            span_length_v,
            self.params_u.is_periodic,
            self.params_v.is_periodic,
            self.params_u.degree,
            self.params_v.degree,
            self.params_u.span_index,
            self.params_v.span_index,
            flat_knots_u,
            flat_knots_v,
            poles,
            weights,
            self.is_rational,
            self.cache_rows,
            self.cache_cols,
        );
        self.poles_weights = flat;
        let _ = new_u;
        let _ = new_v;
    }

    /// `D0` (`cxx:301-305`).
    pub fn d0(&self, u: f64, v: f64) -> GpPnt {
        let (local_u, local_v) = self.to_local_params_d0(u, v);
        self.d0_local(local_u, local_v)
    }

    /// `toLocalParamsD0` (`cxx:45-61`).
    fn to_local_params_d0(&self, u: f64, v: f64) -> (f64, f64) {
        let new_u = self.params_u.periodic_normalization(u);
        let new_v = self.params_v.periodic_normalization(v);
        let span_length_u = 0.5 * self.params_u.span_length;
        let span_start_u = self.params_u.span_start + span_length_u;
        let span_length_v = 0.5 * self.params_v.span_length;
        let span_start_v = self.params_v.span_start + span_length_v;
        (
            (new_u - span_start_u) / span_length_u,
            (new_v - span_start_v) / span_length_v,
        )
    }

    /// `toLocalParams` (`cxx:65-88`): the same local parameters plus the
    /// inverse half-span lengths, which `D1`/`D2` reuse for derivative scaling.
    fn to_local_params(&self, u: f64, v: f64) -> (f64, f64, f64, f64) {
        let new_u = self.params_u.periodic_normalization(u);
        let new_v = self.params_v.periodic_normalization(v);
        let span_length_u = 0.5 * self.params_u.span_length;
        let span_start_u = self.params_u.span_start + span_length_u;
        let span_length_v = 0.5 * self.params_v.span_length;
        let span_start_v = self.params_v.span_start + span_length_v;
        let inv_u = 1.0 / span_length_u;
        let inv_v = 1.0 / span_length_v;
        (
            (new_u - span_start_u) * inv_u,
            (new_v - span_start_v) * inv_v,
            inv_u,
            inv_v,
        )
    }

    /// `D0Local` (`cxx:309-345`).
    pub fn d0_local(&self, local_u: f64, local_v: f64) -> GpPnt {
        let dimension = if self.is_rational { 4 } else { 3 };
        let is_max_u = self.params_u.degree > self.params_v.degree;
        let (min_degree, max_degree) = if self.params_u.degree <= self.params_v.degree {
            (self.params_u.degree, self.params_v.degree)
        } else {
            (self.params_v.degree, self.params_u.degree)
        };
        let (min_param, max_param) = if is_max_u {
            (local_v, local_u)
        } else {
            (local_u, local_v)
        };

        let transient = no_derivative_eval_polynomial(
            max_param,
            max_degree,
            self.cache_cols as i32,
            &self.poles_weights,
        );
        let point = no_derivative_eval_polynomial(
            min_param,
            min_degree,
            dimension,
            &transient,
        );
        let mut p = GpPnt::new(
            point.first().copied().unwrap_or(0.0),
            point.get(1).copied().unwrap_or(0.0),
            point.get(2).copied().unwrap_or(0.0),
        );
        if self.is_rational {
            let w = point.get(3).copied().unwrap_or(1.0);
            if w.abs() > 0.0 {
                p = GpPnt::new(p.x() / w, p.y() / w, p.z() / w);
            }
        }
        let _ = self.cache_rows;
        p
    }

    /// `EvaluatePolynomials` (`cxx:91-224`): the derivative grid the
    /// `D1Local` / `D2Local` arms read.
    ///
    /// The cache stores `cache_cols = (dim) * (min_degree + 1)` per row, so the
    /// first evaluation runs along the maximum-degree parameter with
    /// `Dimension = cache_cols` and leaves `(max_deriv + 1)` rows of that width
    /// in `transient`; row `k` is then the order-`k` polynomial along the
    /// minimum-degree parameter. `row_stride = (min_deriv + 1) * dim` is the
    /// offset between consecutive orders in the returned array, exactly the
    /// `aRowStride` the C++ uses.
    fn evaluate_polynomials(
        &self,
        local_u: f64,
        local_v: f64,
        u_deriv_max: i32,
        v_deriv_max: i32,
    ) -> Vec<f64> {
        let dimension = if self.is_rational { 4 } else { 3 };
        let cache_cols = self.cache_cols as i32;
        let is_max_u = self.params_u.degree > self.params_v.degree;
        // `cxx:113-116`: the (min, max) parameter pair and the degree that goes
        // with each direction.
        let (min_param, max_param) = if is_max_u {
            (local_v, local_u)
        } else {
            (local_u, local_v)
        };
        let max_degree = if is_max_u {
            self.params_u.degree
        } else {
            self.params_v.degree
        };
        let min_degree = if is_max_u {
            self.params_v.degree
        } else {
            self.params_u.degree
        };
        let max_deriv = if is_max_u { u_deriv_max } else { v_deriv_max };
        let min_deriv = if is_max_u { v_deriv_max } else { u_deriv_max };
        let row_stride = (min_deriv + 1) * dimension;

        // `cxx:128-133`: one buffer for the max-degree rows and the min-degree
        // result blocks.
        let trans_len = std::cmp::max(
            ((max_deriv + 1) * cache_cols) as usize,
            ((min_deriv + 1) * dimension) as usize,
        );
        let mut transient = eval_polynomial(
            max_param,
            max_deriv,
            max_degree,
            cache_cols,
            &self.poles_weights,
        );
        transient.resize(trans_len, 0.0);

        let mut result = vec![0.0f64; ((u_deriv_max + 1) * (v_deriv_max + 1) * dimension) as usize];
        // Block 0 (`cxx:138-144`): orders `(0, 0) .. (0, min_deriv)`.
        let block0 = eval_polynomial(min_param, min_deriv, min_degree, dimension, &transient);
        copy_into(&mut result, 0, &block0);
        if max_deriv > 0 {
            // Block 1 (`cxx:146-158`): order 1 along the max-degree parameter.
            let deriv = if self.is_rational {
                min_deriv
            } else {
                min_deriv.min(1)
            };
            let block1 = eval_polynomial(
                min_param,
                deriv,
                min_degree,
                dimension,
                &transient[cache_cols as usize..],
            );
            copy_into(&mut result, row_stride as usize, &block1);
            if max_deriv > 1 {
                // Block 2 (`cxx:160-181`): order 2 along the max-degree
                // parameter; the polynomial arm only needs `(2, 0)`.
                let deriv2 = if self.is_rational { min_deriv } else { 0 };
                let base = (cache_cols << 1) as usize;
                let block2 = if deriv2 == 0 {
                    no_derivative_eval_polynomial(
                        min_param,
                        min_degree,
                        dimension,
                        &transient[base..],
                    )
                } else {
                    eval_polynomial(
                        min_param,
                        deriv2,
                        min_degree,
                        dimension,
                        &transient[base..],
                    )
                };
                copy_into(&mut result, (row_stride << 1) as usize, &block2);
            }
        }

        if self.is_rational {
            // `cxx:185-215`: `RationalDerivative` is not safe in place, so it
            // runs into a scratch array and the answer is copied back.
            let size = ((u_deriv_max + 1) * (v_deriv_max + 1) * 3) as usize;
            let mut temp = vec![0.0f64; size];
            let (n, m) = if is_max_u {
                (u_deriv_max, v_deriv_max)
            } else {
                (v_deriv_max, u_deriv_max)
            };
            let (deg_n, deg_m) = if is_max_u {
                (u_deriv_max, v_deriv_max)
            } else {
                (v_deriv_max, u_deriv_max)
            };
            rational_derivative(deg_n, deg_m, n, m, &result, &mut temp, true);
            result[..size].copy_from_slice(&temp[..size]);
        }
        result
    }

    /// `D1Local` (`cxx:349-403`).
    pub fn d1_local(&self, local_u: f64, local_v: f64) -> (GpPnt, GpVec, GpVec) {
        let d = self.evaluate_polynomials(local_u, local_v, 1, 1);
        let dim = 3usize;
        let point = GpPnt::new(d[0], d[1], d[2]);
        let (du, dv) = if self.params_u.degree > self.params_v.degree {
            (
                GpVec::new(d[dim << 1], d[(dim << 1) + 1], d[(dim << 1) + 2]),
                GpVec::new(d[dim], d[dim + 1], d[dim + 2]),
            )
        } else {
            (
                GpVec::new(d[dim], d[dim + 1], d[dim + 2]),
                GpVec::new(d[dim << 1], d[(dim << 1) + 1], d[(dim << 1) + 2]),
            )
        };
        let span_length_u = 0.5 * self.params_u.span_length;
        let span_length_v = 0.5 * self.params_v.span_length;
        (point, du.divided(span_length_u), dv.divided(span_length_v))
    }

    /// `D2Local` (`cxx:404-474`).
    pub fn d2_local(
        &self,
        local_u: f64,
        local_v: f64,
    ) -> (GpPnt, GpVec, GpVec, GpVec, GpVec, GpVec) {
        let d = self.evaluate_polynomials(local_u, local_v, 2, 2);
        let dim = 3usize;
        let s1 = dim;
        let s2 = dim << 1;
        let s3 = s2 + dim;
        let s4 = s3 + dim;
        let s6 = 6 * dim;
        let v = |o: usize| GpVec::new(d[o], d[o + 1], d[o + 2]);
        let point = GpPnt::new(d[0], d[1], d[2]);
        let (du, dvv_u, dv, dvv_v, duv) = if self.params_u.degree > self.params_v.degree {
            // `cxx:446-457`: [0]=P, [Dim]=DV, [2Dim]=DVV, [3Dim]=DU,
            // [4Dim]=DUV, [6Dim]=DUU.
            (v(s3), v(s6), v(s1), v(s2), v(s4))
        } else {
            (v(s1), v(s2), v(s3), v(s6), v(s4))
        };
        let lu = 0.5 * self.params_u.span_length;
        let lv = 0.5 * self.params_v.span_length;
        (
            point,
            du.divided(lu),
            dv.divided(lv),
            dvv_u.divided(lu * lu),
            dvv_v.divided(lv * lv),
            duv.divided(lu * lv),
        )
    }

    /// `D1` (`cxx:475-525`).
    pub fn d1(&self, u: f64, v: f64) -> (GpPnt, GpVec, GpVec) {
        let (local_u, local_v, inv_u, inv_v) = self.to_local_params(u, v);
        let d = self.evaluate_polynomials(local_u, local_v, 1, 1);
        let dim = 3usize;
        let point = GpPnt::new(d[0], d[1], d[2]);
        let (du, dv) = if self.params_u.degree > self.params_v.degree {
            (
                GpVec::new(d[dim << 1], d[(dim << 1) + 1], d[(dim << 1) + 2]),
                GpVec::new(d[dim], d[dim + 1], d[dim + 2]),
            )
        } else {
            (
                GpVec::new(d[dim], d[dim + 1], d[dim + 2]),
                GpVec::new(d[dim << 1], d[(dim << 1) + 1], d[(dim << 1) + 2]),
            )
        };
        (point, du.multiplied_scalar(inv_u), dv.multiplied_scalar(inv_v))
    }

    /// `D2` (`cxx:526-583`).
    pub fn d2(
        &self,
        u: f64,
        v: f64,
    ) -> (GpPnt, GpVec, GpVec, GpVec, GpVec, GpVec) {
        let (local_u, local_v, inv_u, inv_v) = self.to_local_params(u, v);
        let d = self.evaluate_polynomials(local_u, local_v, 2, 2);
        let dim = 3usize;
        let s1 = dim;
        let s2 = dim << 1;
        let s3 = s2 + dim;
        let s4 = s3 + dim;
        let s6 = 6 * dim;
        let g = |o: usize| GpVec::new(d[o], d[o + 1], d[o + 2]);
        let point = GpPnt::new(d[0], d[1], d[2]);
        let (du, duu, dv, dvv, duv) = if self.params_u.degree > self.params_v.degree {
            (g(s3), g(s6), g(s1), g(s2), g(s4))
        } else {
            (g(s1), g(s2), g(s3), g(s6), g(s4))
        };
        (
            point,
            du.multiplied_scalar(inv_u),
            dv.multiplied_scalar(inv_v),
            duu.multiplied_scalar(inv_u * inv_u),
            dvv.multiplied_scalar(inv_v * inv_v),
            duv.multiplied_scalar(inv_u * inv_v),
        )
    }
}

/// Copy `src` into `dst` at `offset`, saturating like the C++ pointer writes.
fn copy_into(dst: &mut [f64], offset: usize, src: &[f64]) {
    for (i, value) in src.iter().enumerate() {
        if let Some(slot) = dst.get_mut(offset + i) {
            *slot = *value;
        }
    }
}
