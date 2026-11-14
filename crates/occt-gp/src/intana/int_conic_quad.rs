//! Hypr/Parab vs plane arms of `IntAna_IntConicQuad`
//! (`IntAna_IntConicQuad.cxx:268-397`, `:426-434`, `:567-575`).

use crate::elib::clib;
use crate::gp::{GpAx3, GpHypr, GpParab, GpPln, GpPnt};
use crate::math_direct_poly_roots::DirectPolynomialRoots;

use super::plane_quadric::IntAnaQuadric;

/// `RealEpsilon()` (`Standard_Real.hxx:161-164`).
const REAL_EPSILON: f64 = f64::EPSILON;

/// Plane-facing subset of `IntAna_IntConicQuad` used by `Intf_Tool::Inters3d`.
#[derive(Debug, Clone, Copy)]
pub struct IntAnaIntConicQuad {
    done: bool,
    parallel: bool,
    inquadric: bool,
    nbpts: i32,
    pnts: [GpPnt; 4],
    paramonc: [f64; 4],
}

impl Default for IntAnaIntConicQuad {
    fn default() -> Self {
        Self::new()
    }
}

impl IntAnaIntConicQuad {
    pub fn new() -> Self {
        Self {
            done: false,
            parallel: false,
            inquadric: false,
            nbpts: 0,
            pnts: [GpPnt::zero(); 4],
            paramonc: [0.0; 4],
        }
    }

    /// Ctor `IntAna_IntConicQuad(const gp_Parab&, const gp_Pln&, Tolang)`
    /// (`cxx:426-429`). `Tolang` is unused by the OCCT body.
    pub fn parabola_plane(p: &GpParab, pln: &GpPln, _tol_ang: f64) -> Self {
        let mut r = Self::new();
        r.perform_parabola_plane(p, pln, _tol_ang);
        r
    }

    /// `Perform(const gp_Parab&, const gp_Pln&, Tolang)` (`cxx:567-570`).
    pub fn perform_parabola_plane(&mut self, p: &GpParab, pln: &GpPln, _tol_ang: f64) {
        self.perform_parabola_quadric(p, &IntAnaQuadric::from_plane(pln));
    }

    /// `Perform(const gp_Parab&, const IntAna_Quadric&)` (`cxx:272-326`).
    pub fn perform_parabola_quadric(&mut self, p: &GpParab, quad: &IntAnaQuadric) {
        self.done = false;
        self.inquadric = false;
        self.parallel = false;

        let nc = quad.new_coefficients(&GpAx3::from_ax2(p.position()));
        let (qxx, qyy) = (nc[0], nc[1]);
        let qxy = nc[3];
        let (qx, qy, qcte) = (nc[6], nc[7], nc[9]);

        let f = p.focal;
        let un_sur_2p = 0.25 / f;

        let a4 = qxx * un_sur_2p * un_sur_2p;
        let a3 = (qxy + qxy) * un_sur_2p;
        let a2 = qyy + (qx + qx) * un_sur_2p;
        let a1 = qy + qy;
        let a0 = qcte;

        let pol = DirectPolynomialRoots::new5(a4, a3, a2, a1, a0);
        if pol.is_done() {
            self.done = true;
            if pol.infinite_roots() {
                self.inquadric = true;
            } else {
                self.nbpts = pol.nb_solutions();
                for i in 1..=self.nbpts {
                    let t = pol.value(i);
                    self.paramonc[(i - 1) as usize] = t;
                    self.pnts[(i - 1) as usize] = clib::parabola_value(p, t);
                }
            }
        }
    }

    /// Ctor `IntAna_IntConicQuad(const gp_Hypr&, const gp_Pln&, Tolang)`
    /// (`cxx:431-434`).
    pub fn hyperbola_plane(h: &GpHypr, pln: &GpPln, _tol_ang: f64) -> Self {
        let mut r = Self::new();
        r.perform_hyperbola_plane(h, pln, _tol_ang);
        r
    }

    /// `Perform(const gp_Hypr&, const gp_Pln&, Tolang)` (`cxx:572-575`).
    pub fn perform_hyperbola_plane(&mut self, h: &GpHypr, pln: &GpPln, _tol_ang: f64) {
        self.perform_hyperbola_quadric(h, &IntAnaQuadric::from_plane(pln));
    }

    /// `Perform(const gp_Hypr&, const IntAna_Quadric&)` (`cxx:334-397`).
    pub fn perform_hyperbola_quadric(&mut self, h: &GpHypr, quad: &IntAnaQuadric) {
        self.done = false;
        self.inquadric = false;
        self.parallel = false;

        let nc = quad.new_coefficients(&GpAx3::from_ax2(h.position()));
        let (qxx, qyy) = (nc[0], nc[1]);
        let qxy = nc[3];
        let (qx, qy, qcte) = (nc[6], nc[7], nc[9]);

        let r = h.major_radius;
        let rmin = h.minor_radius;
        let rr = r * r;
        let rminrmin = rmin * rmin;
        let rr_prod = r * rmin;

        let a4 = rr * qxx + rr_prod * (qxy + qxy) + rminrmin * qyy;
        let a3 = 4.0 * (r * qx + rmin * qy);
        let a2 = 2.0 * ((qcte + qcte) + qxx * rr - qyy * rminrmin);
        let a1 = 4.0 * (r * qx - rmin * qy);
        let a0 = qxx * rr - rr_prod * (qxy + qxy) + qyy * rminrmin;

        let pol = DirectPolynomialRoots::new5(a4, a3, a2, a1, a0);
        if pol.is_done() {
            self.done = true;
            if pol.infinite_roots() {
                self.inquadric = true;
            } else {
                self.nbpts = pol.nb_solutions();
                let mut bonnesolutions = 0i32;
                for i in 1..=self.nbpts {
                    let t = pol.value(i);
                    if t >= REAL_EPSILON {
                        let lnt = t.ln();
                        self.paramonc[bonnesolutions as usize] = lnt;
                        self.pnts[bonnesolutions as usize] = clib::hyperbola_value(h, lnt);
                        bonnesolutions += 1;
                    }
                }
                self.nbpts = bonnesolutions;
            }
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn is_in_quadric(&self) -> bool {
        assert!(self.done, "StdFail_NotDone in IntAna_IntConicQuad::IsInQuadric");
        self.inquadric
    }

    pub fn nb_points(&self) -> i32 {
        assert!(self.done, "StdFail_NotDone in IntAna_IntConicQuad::NbPoints");
        assert!(
            !self.inquadric,
            "Standard_DomainError in IntAna_IntConicQuad::NbPoints"
        );
        self.nbpts
    }

    pub fn point(&self, n: i32) -> &GpPnt {
        assert!(self.done, "StdFail_NotDone in IntAna_IntConicQuad::Point");
        assert!(
            !self.inquadric,
            "Standard_DomainError in IntAna_IntConicQuad::Point"
        );
        assert!(
            n > 0 && n <= self.nbpts,
            "Standard_OutOfRange in IntAna_IntConicQuad::Point"
        );
        &self.pnts[(n - 1) as usize]
    }

    pub fn param_on_conic(&self, n: i32) -> f64 {
        assert!(self.done, "StdFail_NotDone in IntAna_IntConicQuad::ParamOnConic");
        assert!(
            !self.inquadric,
            "Standard_DomainError in IntAna_IntConicQuad::ParamOnConic"
        );
        assert!(
            n > 0 && n <= self.nbpts,
            "Standard_OutOfRange in IntAna_IntConicQuad::ParamOnConic"
        );
        self.paramonc[(n - 1) as usize]
    }
}
