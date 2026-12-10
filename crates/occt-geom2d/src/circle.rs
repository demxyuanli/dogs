//! 2D circle curve. Source: `Geom2d_Circle.hxx`
use occt_core::elib::{clib, clib2d};
use occt_core::gp::{GpAx22d, GpCirc2d, GpDir2d, GpPnt2d, GpVec2d, GpTrsf2d};
use crate::curve::Curve2d;

#[derive(Debug, Clone)]
pub struct Geom2dCircle { pos: GpCirc2d }

impl Geom2dCircle {
    pub fn new(c: GpCirc2d) -> Self { Self { pos: c } }
    /// Circle of `radius` centered at `center` in the standard frame
    /// (`gp_Ax22d::from_xdir(center, +X)`, i.e. what
    /// `gce_MakeCirc(P1, P2, P3)` / `GC_MakeArcOfCircle` end up with once the
    /// location is fixed). Before this the `center` argument was dropped and
    /// every such circle landed on the origin.
    pub fn from_center_radius(center: GpPnt2d, radius: f64) -> Self {
        let ax = GpAx22d::from_xdir(center, GpDir2d::default());
        Self { pos: GpCirc2d::new(ax, radius) }
    }
    pub fn circ(&self) -> &GpCirc2d { &self.pos }
}

impl Curve2d for Geom2dCircle {
    fn d0(&self, u: f64) -> GpPnt2d {
        // `Geom2d_Circle::EvalD0` (`cxx:164-167`): `ElCLib::CircleValue`.
        clib::circle2d_value(&self.pos, u)
    }
    fn d1(&self, u: f64) -> (GpPnt2d, GpVec2d) {
        // `Geom2d_Circle::EvalD1` (`cxx:171-176`): `ElCLib::CircleD1`.
        clib::circle2d_d1(&self.pos, u)
    }
    fn d2(&self, u: f64) -> (GpPnt2d, GpVec2d, GpVec2d) {
        // `Geom2d_Circle::EvalD2` (`cxx:180-185`): `ElCLib::CircleD2`.
        clib::circle2d_d2(&self.pos, u)
    }
    /// `Geom2d_Circle::EvalD3` (`cxx:189-194`): `ElCLib::CircleD3` (`cxx:809-839`).
    /// Needed by `Geom2d_OffsetCurve`'s `CalculateD2` (`D2Ndir`).
    fn d3(&self, u: f64) -> (GpPnt2d, GpVec2d, GpVec2d, GpVec2d) {
        clib::circle2d_d3(&self.pos, u)
    }
    /// `Geom2d_Circle::EvalDN` (`Geom2d_Circle.cxx:198-205`) →
    /// `ElCLib::CircleDN` 2d (`clib2d.rs:338-360`, `ElCLib.cxx:1060-1092`).
    /// `N < 1` returns a zero vector instead of the OCCT throw
    /// (`Geom2d_Curve::EvalDN` convention, see `curve.rs`).
    fn eval_dn(&self, u: f64, n: i32) -> GpVec2d {
        if n < 1 { return GpVec2d::zero(); }
        clib2d::circle_dn_ax22d(u, &self.pos.pos, self.pos.radius, n)
    }
    fn first_parameter(&self) -> f64 { 0.0 }
    fn last_parameter(&self) -> f64 { 2.0 * std::f64::consts::PI }
    fn is_periodic(&self) -> bool { true }
    fn period(&self) -> f64 { 2.0 * std::f64::consts::PI }
    /// `Geom2d_Circle::IsClosed` (`Geom2d_Circle.cxx:150-153`): always true.
    fn is_closed(&self) -> bool { true }
    fn continuity(&self) -> u8 { 6 }
    fn transform(&mut self, t: &GpTrsf2d) { self.pos.transform(t); }
    /// `Geom2d_Circle::ReversedParameter` (`Geom2d_Circle.cxx:122`): `2*pi - U`.
    fn reversed_parameter(&self, u: f64) -> f64 {
        2.0 * std::f64::consts::PI - u
    }
    fn reverse(&mut self) { let mut a = *self.pos.position(); a.y_reverse(); self.pos.set_axis(a); }
    /// `Geom2dAdaptor_Curve::Resolution`'s `GeomAbs_Circle` arm
    /// (`Geom2dAdaptor_Curve.cxx:1192-1202`).
    fn resolution(&self, ruv: f64) -> f64 {
        let r = self.pos.radius.abs();
        if r > ruv / 2.0 {
            2.0 * (ruv / (2.0 * r)).asin()
        } else {
            2.0 * std::f64::consts::PI
        }
    }
    fn clone_dyn(&self) -> Box<dyn Curve2d> { Box::new(self.clone()) }
    fn gp_circ2d(&self) -> Option<occt_core::gp::GpCirc2d> { Some(self.pos) }
    fn is_geom2d_circle(&self) -> bool { true }
}
