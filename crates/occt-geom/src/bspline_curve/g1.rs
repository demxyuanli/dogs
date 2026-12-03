//! `Geom_BSplineCurve::Knot`, `LocalD1` and `IsG1`
//! (`Geom_BSplineCurve_1.cxx:64-142`, `:455-479`).
//!
//! `IsG1` is what `Geom_OffsetSurface::SetBasisSurface`
//! (`Geom_OffsetSurface.cxx:216-237`) and `Geom_OffsetCurve::SetBasisCurve`
//! (`Geom_OffsetCurve.cxx:190-206`) ask before accepting a C0 basis, so the two
//! offset constructors cannot be faithful without it.

use crate::curve::Curve;
use occt_core::bspl::{curve_eval, locate};
use occt_core::gp::{GpPnt, GpVec};
use occt_core::precision::REAL_SMALL;

use super::curve::GeomBSplineCurve;

impl GeomBSplineCurve {
    /// `Geom_BSplineCurve::Knot(Index)` (`Geom_BSplineCurve_1.cxx:355-359`):
    /// 1-based index into the **distinct** knots.
    ///
    /// OCCT raises `Standard_OutOfRange` outside `[1, NbKnots]`; the port
    /// answers `f64::NAN` so a caller with a bad index cannot silently read a
    /// neighbouring knot.
    pub fn knot(&self, index: i32) -> f64 {
        if index < 1 {
            return f64::NAN;
        }
        self.distinct
            .get(index as usize - 1)
            .copied()
            .unwrap_or(f64::NAN)
    }

    /// `Geom_BSplineCurve::LocalD1(U, FromK1, ToK2, P, V1)`
    /// (`Geom_BSplineCurve_1.cxx:455-479`): `D1` restricted to the span between
    /// the two knot indices, so a knot of multiplicity `Degree` yields the two
    /// one-sided tangents when called as `(aKnot - 1, aKnot)` and
    /// `(aKnot, aKnot + 1)`.
    pub fn local_d1(&self, u: f64, from_k1: i32, to_k2: i32) -> Result<(GpPnt, GpVec), String> {
        if from_k1 == to_k2 {
            return Err("Geom_BSplineCurve::LocalD1: FromK1 == ToK2".into());
        }
        let degree = self.degree as i32;
        let (index, uu) = locate::locate_parameter_flat(
            degree,
            &self.knots,
            u,
            self.periodic,
            from_k1,
            to_k2,
        );
        let index = locate::flat_index(degree, index, &self.mults, self.periodic);
        Ok(curve_eval::curve_d1(
            uu,
            index,
            degree,
            self.periodic,
            &self.poles,
            self.weights.as_deref(),
            &self.knots,
            None,
        ))
    }

    /// `Geom_BSplineCurve::IsG1(theTf, theTl, theAngTol)`
    /// (`Geom_BSplineCurve_1.cxx:64-142`).
    ///
    /// Walks the interior knots of multiplicity at least `Degree` and compares
    /// the two one-sided tangents there. A periodic curve whose parameter range
    /// straddles its boundary is additionally checked at the seam.
    pub fn is_g1(&self, tf: f64, tl: f64, ang_tol: f64) -> bool {
        // `cxx:66-69`.
        if self.is_cn(1).unwrap_or(false) {
            return true;
        }
        let degree = self.degree as i32;
        let start = self.first_u_knot_index() + 1;
        let finish = self.last_u_knot_index() - 1;
        for a_nknot in start..=finish {
            // `cxx:75`: `const double aTpar = Knot(aNKnot);`
            let a_tpar = self.knot(a_nknot);
            if a_tpar.is_nan() || a_tpar < tf {
                continue;
            }
            if a_tpar > tl {
                break;
            }
            // `cxx:87-90`.
            if self.multiplicity(a_nknot) < degree {
                continue;
            }
            // `cxx:92-95`: the two one-sided jets.
            let (_, v1) = match self.local_d1(a_tpar, a_nknot - 1, a_nknot) {
                Ok(d) => d,
                Err(_) => return false,
            };
            let (_, v2) = match self.local_d1(a_tpar, a_nknot, a_nknot + 1) {
                Ok(d) => d,
                Err(_) => return false,
            };
            if !self.one_sided_g1(&v1, &v2, ang_tol) {
                return false;
            }
        }
        // `cxx:108-112`.
        if !self.is_periodic() {
            return true;
        }
        let a_first_param = self.first_parameter();
        let a_last_param = self.last_parameter();
        if (a_first_param - tf) * (tl - a_first_param) < 0.0
            && (a_last_param - tf) * (tl - a_last_param) < 0.0
        {
            // Range does not intersect the curve boundary.
            return true;
        }
        // `cxx:126-131`: `D1(Knot(FirstUKnotIndex()))` /
        // `D1(Knot(LastUKnotIndex()))`.
        let (_, v1) = self.d1(self.knot(self.first_u_knot_index()));
        let (_, v2) = self.d1(self.knot(self.last_u_knot_index()));
        self.one_sided_g1(&v1, &v2, ang_tol)
    }

    /// `cxx:97-102` / `:132-138`: a null tangent fails, a turning angle above
    /// `theAngTol` fails.
    fn one_sided_g1(&self, v1: &GpVec, v2: &GpVec, ang_tol: f64) -> bool {
        if v1.square_magnitude() <= REAL_SMALL || v2.square_magnitude() <= REAL_SMALL {
            return false;
        }
        v1.angle(v2).abs() <= ang_tol
    }
}
