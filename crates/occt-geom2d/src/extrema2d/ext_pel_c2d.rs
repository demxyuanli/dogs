//! `Extrema_ExtPElC2d` -- extrema between a 2D point and an elementary
//! 2D curve. Source: `Extrema_ExtPElC2d.cxx` (405 lines) /
//! `Extrema_ExtPElC2d.hxx`.
//!
//! Bodies reuse the analytic arms in [`super::analytic_solvers`] that
//! already mirror `Perform(Lin/Circ/Elips/Hypr/Parab)`.

use super::analytic_solvers::{
    circle_all2d, ellipse_all2d, hyperbola_all2d, line_all2d, parabola_all2d, Extrema2d,
};
use super::prelude::*;
use occt_core::precision::CONFUSION;

/// `Extrema_ExtPElC2d` (`Extrema_ExtPElC2d.hxx`).
#[derive(Clone, Debug)]
pub struct ExtremaExtPElC2d {
    done: bool,
    nb_ext: i32,
    sq_dist: [f64; 4],
    is_min: [bool; 4],
    /// Parameter / point pairs; at most 4 solutions (`hxx`).
    points: [Extrema2d; 4],
}

impl Default for ExtremaExtPElC2d {
    fn default() -> Self {
        Self::new()
    }
}

impl ExtremaExtPElC2d {
    /// `Extrema_ExtPElC2d()` (`cxx:34-44`).
    pub fn new() -> Self {
        let zero = Extrema2d {
            p1: GpPnt2d::new(0.0, 0.0),
            p2: GpPnt2d::new(0.0, 0.0),
            distance: 0.0,
            u1: 0.0,
            u2: 0.0,
        };
        Self {
            done: false,
            nb_ext: 0,
            sq_dist: [f64::MAX; 4],
            is_min: [false; 4],
            points: [zero; 4],
        }
    }

    fn store(&mut self, sols: &[Extrema2d], is_min_first: bool) {
        self.nb_ext = 0;
        for (i, s) in sols.iter().take(4).enumerate() {
            self.sq_dist[i] = s.distance * s.distance;
            self.points[i] = *s;
            // Line / Circ: first is min (`cxx:78`, `:145`); Elips/Hypr/Parab:
            // `myIsMin[NoSol] = (NoSol == 0)` (`cxx:208`, `:277`, `:344`).
            self.is_min[i] = if is_min_first {
                i == 0
            } else {
                i == 0
            };
            self.nb_ext += 1;
        }
        self.done = true;
    }

    /// `Perform(P, Lin, Tol, Uinf, Usup)` (`cxx:57-80`).
    pub fn perform_line(&mut self, p: &GpPnt2d, l: &GpLin2d, tol: f64, uinf: f64, usup: f64) {
        let _ = tol;
        self.done = true;
        self.nb_ext = 0;
        let sols = line_all2d(l, p, uinf, usup);
        self.store(&sols, true);
        if let Some(s) = sols.first() {
            self.is_min[0] = true;
            let _ = s;
        }
    }

    /// `Extrema_ExtPElC2d(P, Lin, Tol, Uinf, Usup)` (`cxx:48-55`).
    pub fn new_line(p: &GpPnt2d, l: &GpLin2d, tol: f64, uinf: f64, usup: f64) -> Self {
        let mut r = Self::new();
        r.perform_line(p, l, tol, uinf, usup);
        r
    }

    /// `Perform(P, Circ, Tol, Uinf, Usup)` (`cxx:93-154`).
    pub fn perform_circle(&mut self, p: &GpPnt2d, c: &GpCirc2d, tol: f64, uinf: f64, usup: f64) {
        if c.pos.point.is_equal(p, tol) {
            self.done = false;
            self.nb_ext = 0;
            return;
        }
        let sols = circle_all2d(c, p, uinf, usup);
        self.store(&sols, true);
        // `cxx:144-145`: first is min, second is max when both exist.
        if self.nb_ext >= 1 {
            self.is_min[0] = true;
        }
        if self.nb_ext >= 2 {
            self.is_min[1] = false;
        }
    }

    pub fn new_circle(p: &GpPnt2d, c: &GpCirc2d, tol: f64, uinf: f64, usup: f64) -> Self {
        let mut r = Self::new();
        r.perform_circle(p, c, tol, uinf, usup);
        r
    }

    /// `Perform(P, Elips, Tol, Uinf, Usup)` (`cxx:166-213`).
    pub fn perform_ellipse(&mut self, p: &GpPnt2d, e: &GpElips2d, tol: f64, uinf: f64, usup: f64) {
        let or = e.pos.point;
        if or.is_equal(p, tol) && (e.major_radius - e.minor_radius).abs() <= tol {
            self.done = false;
            self.nb_ext = 0;
            return;
        }
        let sols = ellipse_all2d(e, p, uinf, usup);
        self.store(&sols, true);
        for i in 0..self.nb_ext as usize {
            self.is_min[i] = i == 0;
        }
    }

    pub fn new_ellipse(p: &GpPnt2d, e: &GpElips2d, tol: f64, uinf: f64, usup: f64) -> Self {
        let mut r = Self::new();
        r.perform_ellipse(p, e, tol, uinf, usup);
        r
    }

    /// `Perform(P, Hypr, Tol, Uinf, Usup)` (`cxx:227-285`).
    pub fn perform_hyperbola(
        &mut self,
        p: &GpPnt2d,
        h: &GpHypr2d,
        _tol: f64,
        uinf: f64,
        usup: f64,
    ) {
        let sols = hyperbola_all2d(h, p, uinf, usup);
        self.store(&sols, true);
        for i in 0..self.nb_ext as usize {
            self.is_min[i] = i == 0;
        }
    }

    pub fn new_hyperbola(p: &GpPnt2d, h: &GpHypr2d, tol: f64, uinf: f64, usup: f64) -> Self {
        let mut r = Self::new();
        r.perform_hyperbola(p, h, tol, uinf, usup);
        r
    }

    /// `Perform(P, Parab, Tol, Uinf, Usup)` (`cxx:297-352`).
    pub fn perform_parabola(
        &mut self,
        p: &GpPnt2d,
        pa: &GpParab2d,
        _tol: f64,
        uinf: f64,
        usup: f64,
    ) {
        let sols = parabola_all2d(pa, p, uinf, usup);
        self.store(&sols, true);
        for i in 0..self.nb_ext as usize {
            self.is_min[i] = i == 0;
        }
    }

    pub fn new_parabola(p: &GpPnt2d, pa: &GpParab2d, tol: f64, uinf: f64, usup: f64) -> Self {
        let mut r = Self::new();
        r.perform_parabola(p, pa, tol, uinf, usup);
        r
    }

    /// Convenience: full-range elementary dispatch with `Precision::Confusion`.
    pub fn perform_elementary(
        &mut self,
        p: &GpPnt2d,
        kind: Elementary2d,
        uinf: f64,
        usup: f64,
    ) {
        match kind {
            Elementary2d::Line(l) => self.perform_line(p, l, CONFUSION, uinf, usup),
            Elementary2d::Circle(c) => self.perform_circle(p, c, CONFUSION, uinf, usup),
            Elementary2d::Ellipse(e) => self.perform_ellipse(p, e, CONFUSION, uinf, usup),
            Elementary2d::Hyperbola(h) => self.perform_hyperbola(p, h, CONFUSION, uinf, usup),
            Elementary2d::Parabola(pa) => self.perform_parabola(p, pa, CONFUSION, uinf, usup),
        }
    }

    pub fn is_done(&self) -> bool {
        self.done
    }
    pub fn nb_ext(&self) -> i32 {
        self.nb_ext
    }
    pub fn square_distance(&self, n: i32) -> f64 {
        assert!(n >= 1 && n <= self.nb_ext);
        self.sq_dist[(n - 1) as usize]
    }
    pub fn is_min(&self, n: i32) -> bool {
        assert!(n >= 1 && n <= self.nb_ext);
        self.is_min[(n - 1) as usize]
    }
    /// Point on the curve at solution `n` (1-based).
    pub fn point(&self, n: i32) -> Extrema2d {
        assert!(n >= 1 && n <= self.nb_ext);
        self.points[(n - 1) as usize]
    }
}

/// Elementary 2D curve handle for [`ExtremaExtPElC2d::perform_elementary`].
pub enum Elementary2d<'a> {
    Line(&'a GpLin2d),
    Circle(&'a GpCirc2d),
    Ellipse(&'a GpElips2d),
    Hyperbola(&'a GpHypr2d),
    Parabola(&'a GpParab2d),
}
