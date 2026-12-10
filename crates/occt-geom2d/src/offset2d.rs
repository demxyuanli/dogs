//! 2D offset curves and polygon offsetting.
//!
//! `OffsetCurve2d` mirrors OCCT's `Geom2d_OffsetCurve`; the polygon helpers
//! implement 2D parallel polygons (offsetting a polygon boundary outward or
//! inward by a constant distance), including a self-intersection-corrected
//! variant and Minkowski-sum helpers.

use std::sync::Arc;
use occt_core::geom::polygon_ops::polygon_area2d;
use occt_core::gp::{GpPnt2d, GpTrsf2d, GpVec2d, GpXY};
use crate::curve::Curve2d;
use crate::HandleCurve2d;

/// A curve at a constant normal distance from a basis curve.
///
/// `d0(u) = basis.d0(u) + offset * direction * normal2d(basis, u)`, where
/// `normal2d` is the left unit normal (tangent rotated +90°). `direction` is a
/// ±1 sign convention: `+1` (the default) offsets along that left normal, `-1`
/// along the opposite (right) normal. For a counter-clockwise circle the left
/// normal points toward the center, so a positive offset shrinks its radius;
/// offset by a negative amount (or set `direction = -1`) to grow it.
///
/// Reversing the curve reverses the basis and flips `direction`.
#[derive(Clone)]
pub struct OffsetCurve2d {
    pub basis: HandleCurve2d,
    pub offset: f64,
    pub direction: f64,
}

/// `gp::Resolution()` (`gp.hxx:60`) is `RealSmall()` = `DBL_MIN`.
const GP_RESOLUTION: f64 = occt_core::precision::REAL_SMALL;

impl OffsetCurve2d {
    pub fn new(basis: HandleCurve2d, offset: f64) -> Self {
        Self { basis, offset, direction: 1.0 }
    }
    pub fn with_direction(basis: HandleCurve2d, offset: f64, direction: f64) -> Self {
        Self { basis, offset, direction }
    }

    /// The signed offset as OCCT stores it (`Geom2d_OffsetCurve::offsetValue`).
    ///
    /// The port's `d0` is `p(u) + offset * direction * n(u)` with `n` the left
    /// unit normal (`normal2d`, tangent rotated +90 degree). OCCT's normal is
    /// `Ndir = (d1.Y, -d1.X)`, the tangent rotated -90 degree, i.e. `-n`, so
    /// OCCT's `offsetValue` is `-(offset * direction)` for the same geometry.
    fn occt_offset(&self) -> f64 {
        -self.offset * self.direction
    }

    /// `Geom2d_OffsetCurveUtils::CalculateD0` (`Geom2d_OffsetCurveUtils.pxx:41-51`):
    /// `P = p + Offset * Ndir/|Ndir|` with `Ndir = (D1.Y, -D1.X)`.
    ///
    /// Returns `false` when `D1.SquareMagnitude() <= gp::Resolution()`; the
    /// caller then keeps the basis point, mirroring `Geom2d_OffsetCurve::D0`
    /// (`Geom2d_OffsetCurve.cxx:219-230`) which throws `Geom2d_UndefinedValue`.
    fn calculate_d0(&self, d1: &GpVec2d) -> Option<GpVec2d> {
        if d1.coord.square_modulus() <= GP_RESOLUTION {
            return None;
        }
        let ndir = GpXY::new(d1.y(), -d1.x());
        let unit = ndir.normalized().ok()?;
        Some(GpVec2d::from_xy(unit).multiplied_scalar(self.occt_offset()))
    }

    /// `Geom2d_OffsetCurveUtils::CalculateD1` (`Geom2d_OffsetCurveUtils.pxx:56-101`).
    ///
    /// `P' = p' + (Offset/R^2) * (DNdir*R - Ndir*(Dr/R))`, with `Ndir = (d1.Y,
    /// -d1.X)`, `DNdir = (d2.Y, -d2.X)`, `R = |Ndir|`, `Dr = Ndir.DNdir`. The
    /// degenerate `R3 <= gp::Resolution()` arm uses the less stable but
    /// division-free rewrite, exactly as OCCT does.
    fn calculate_d1(&self, d1: &mut GpVec2d, d2: &GpVec2d) -> Option<()> {
        let offset = self.occt_offset();
        let mut ndir = GpXY::new(d1.y(), -d1.x());
        let mut dndir = GpXY::new(d2.y(), -d2.x());
        let r2 = ndir.square_modulus();
        let r = r2.sqrt();
        let r3 = r * r2;
        let dr = ndir.dot(&dndir);
        if r3 <= GP_RESOLUTION {
            if r2 <= GP_RESOLUTION {
                return None;
            }
            // We try another computation but the stability is not very good.
            dndir.multiply_scalar(r);
            let sub = ndir.multiplied(dr / r);
            dndir.subtract(&sub);
            dndir.multiply_scalar(offset / r2);
        } else {
            // Same computation as IICURV in EUCLID-IS because the stability is better.
            dndir.multiply_scalar(offset / r);
            let sub = ndir.multiplied(offset * dr / r3);
            dndir.subtract(&sub);
        }
        ndir.multiply_scalar(offset / r);
        *d1 = d1.added(&GpVec2d::from_xy(dndir));
        Some(())
    }

    /// `Geom2d_OffsetCurveUtils::CalculateD2` (`Geom2d_OffsetCurveUtils.pxx:107-181`).
    ///
    /// `P'' = p'' + (Offset/R) * (D2Ndir - DNdir*(2*Dr/R^2) + Ndir*((3*Dr^2/R^4)
    /// - (D2r/R^2)))`, with `D2Ndir = (d3.Y, -d3.X)` and
    /// `D2r = Ndir.D2Ndir + DNdir.DNdir`.
    fn calculate_d2(&self, d1: &mut GpVec2d, d2: &mut GpVec2d, d3: &GpVec2d) -> Option<()> {
        let offset = self.occt_offset();
        let mut ndir = GpXY::new(d1.y(), -d1.x());
        let mut dndir = GpXY::new(d2.y(), -d2.x());
        let mut d2ndir = GpXY::new(d3.y(), -d3.x());
        let r2 = ndir.square_modulus();
        let r = r2.sqrt();
        let r3 = r2 * r;
        let r4 = r2 * r2;
        let r5 = r3 * r2;
        let dr = ndir.dot(&dndir);
        let d2r = ndir.dot(&d2ndir) + dndir.dot(&dndir);
        if r5 <= GP_RESOLUTION {
            if r4 <= GP_RESOLUTION {
                return None;
            }
            // We try another computation but the stability is not very good dixit ISG.
            // V2 = P''(U):
            let sub = dndir.multiplied(2.0 * dr / r2);
            d2ndir.subtract(&sub);
            let add = ndir.multiplied(((3.0 * dr * dr) / r4) - (d2r / r2));
            d2ndir.add(&add);
            d2ndir.multiply_scalar(offset / r);

            // V1 = P'(U):
            dndir.multiply_scalar(r);
            let sub = ndir.multiplied(dr / r);
            dndir.subtract(&sub);
            dndir.multiply_scalar(offset / r2);
        } else {
            // Same computation as IICURV in EUCLID-IS because the stability is better.
            // V2 = P''(U):
            d2ndir.multiply_scalar(offset / r);
            let sub = dndir.multiplied(2.0 * offset * dr / r3);
            d2ndir.subtract(&sub);
            let add = ndir.multiplied(offset * (((3.0 * dr * dr) / r5) - (d2r / r3)));
            d2ndir.add(&add);

            // V1 = P'(U):
            dndir.multiply_scalar(offset / r);
            let sub = ndir.multiplied(offset * dr / r3);
            dndir.subtract(&sub);
        }
        ndir.multiply_scalar(offset / r);
        // P'(u)
        *d1 = d1.added(&GpVec2d::from_xy(dndir));
        // P''(u)
        *d2 = d2.added(&GpVec2d::from_xy(d2ndir));
        Some(())
    }
}

impl Curve2d for OffsetCurve2d {
    /// `Geom2d_OffsetCurve::D0` (`Geom2d_OffsetCurve.cxx:219-230`): the basis
    /// point shifted along the basis normal. The parameter `U` is forwarded.
    fn d0(&self, u: f64) -> GpPnt2d {
        let (p, bd1) = self.basis.d1(u);
        match self.calculate_d0(&bd1) {
            Some(shift) => p.translated_vec(&shift),
            // `cxx:226` throws `Geom2d_UndefinedValue`; the trait has no error
            // channel, so the basis point is returned.
            None => p,
        }
    }

    /// `Geom2d_OffsetCurve::D1` (`Geom2d_OffsetCurve.cxx:233-249`): the basis is
    /// evaluated through `EvalD2`, then `CalculateD1` builds `P` and `P'`.
    fn d1(&self, u: f64) -> (GpPnt2d, GpVec2d) {
        let (p, bd1, bd2) = self.basis.d2(u);
        let shifted = self.calculate_d0(&bd1);
        let mut d1_val = bd1;
        if self.calculate_d1(&mut d1_val, &bd2).is_none() {
            // `cxx:246` throws `Geom2d_UndefinedDerivative`.
            return (p, bd1);
        }
        (shifted.map(|s| p.translated_vec(&s)).unwrap_or(p), d1_val)
    }

    /// `Geom2d_OffsetCurve::D2` (`Geom2d_OffsetCurve.cxx:253-...`): the basis is
    /// evaluated through `EvalD3`, then `CalculateD2` builds `P`, `P'` and `P''`.
    fn d2(&self, u: f64) -> (GpPnt2d, GpVec2d, GpVec2d) {
        let (p, bd1, bd2, bd3) = self.basis.d3(u);
        let shifted = self.calculate_d0(&bd1);
        let mut d1_val = bd1;
        let mut d2_val = bd2;
        if self.calculate_d2(&mut d1_val, &mut d2_val, &bd3).is_none() {
            // `cxx:265-...` throws `Geom2d_UndefinedDerivative`.
            return (p, bd1, bd2);
        }
        (shifted.map(|s| p.translated_vec(&s)).unwrap_or(p), d1_val, d2_val)
    }
    fn first_parameter(&self) -> f64 {
        self.basis.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.basis.last_parameter()
    }
    fn is_periodic(&self) -> bool {
        self.basis.is_periodic()
    }
    fn period(&self) -> f64 {
        self.basis.period()
    }
    /// `Geom2d_OffsetCurve::IsClosed` (`Geom2d_OffsetCurve.cxx:382-388`).
    fn is_closed(&self) -> bool {
        let pf = self.value(self.first_parameter());
        let pl = self.value(self.last_parameter());
        pf.square_distance(&pl) <= occt_core::precision::COMPUTATIONAL
    }
    fn continuity(&self) -> u8 {
        self.basis.continuity()
    }
    fn transform(&mut self, t: &GpTrsf2d) {
        // Offset distance and sign convention are invariant; only the basis
        // geometry moves.
        let mut c = self.basis.clone_dyn();
        c.transform(t);
        self.basis = Arc::from(c);
    }
    fn reverse(&mut self) {
        let mut c = self.basis.clone_dyn();
        c.reverse();
        self.basis = Arc::from(c);
        self.direction = -self.direction;
    }
    fn clone_dyn(&self) -> Box<dyn Curve2d> {
        Box::new(self.clone())
    }

    /// `Geom2d_OffsetCurve::BasisCurve()` (`Geom2d_OffsetCurve.cxx:174-177`).
    fn offset_basis(&self) -> Option<&dyn Curve2d> {
        Some(&*self.basis)
    }

    /// `Geom2d_OffsetCurve::Offset()` (`Geom2d_OffsetCurve.cxx:169-172`): the
    /// signed distance. The port stores the magnitude in `offset` and the
    /// sign in `direction` (`reverse` negates `direction`), so the signed
    /// value is their product.
    fn offset_value(&self) -> Option<f64> {
        Some(self.offset * self.direction)
    }
}

/// Wrap a basis curve in an [`OffsetCurve2d`] with the default sign convention
/// (`direction = +1`, offset along the left normal).
pub fn offset_curve(basis: &dyn Curve2d, offset: f64) -> HandleCurve2d {
    Arc::new(OffsetCurve2d {
        basis: Arc::from(basis.clone_dyn()),
        offset,
        direction: 1.0,
    })
}

/// Offset a closed polygon by `offset`. Positive offset moves every edge
/// outward (away from the polygon interior); negative moves inward. For each
/// original vertex the two incident offset edges are intersected to give the
/// new vertex (the exact "parallel polygon"). Degenerate intersections
/// (parallel/coincident incident edges) fall back to the midpoint of the two
/// offset edge points. Self-intersections that arise from large offsets are
/// NOT resolved: the loop-removal walk that used to live here was a port-local
/// invention with no OCCT counterpart and was deleted (2026-12-05); the OCCT
/// equivalent for a wire offset is `BRepFill_OffsetWire` / `BRepOffset_MakeOffset`.
pub fn offset_polygon(points: &[GpPnt2d], offset: f64) -> Result<Vec<GpPnt2d>, String> {
    let n = points.len();
    if n < 3 {
        return Err("offset_polygon: need at least 3 points".into());
    }
    // Winding sign: +1 for CCW, -1 for CW. The outward unit normal of an edge
    // (e.x, e.y) is `sign * (e.y, -e.x) / |e|`.
    let sign = if polygon_area2d(points) >= 0.0 { 1.0 } else { -1.0 };

    // Offset line of each edge: direction e, through a + offset * outward normal.
    let mut edges: Vec<(GpXY, GpPnt2d)> = Vec::with_capacity(n);
    for i in 0..n {
        let a = points[i];
        let b = points[(i + 1) % n];
        let e = GpXY::new(b.x() - a.x(), b.y() - a.y());
        let len = e.modulus();
        if len < 1e-30 {
            return Err("offset_polygon: degenerate edge".into());
        }
        let q = GpPnt2d::new(
            a.x() + offset * sign * e.y / len,
            a.y() - offset * sign * e.x / len,
        );
        edges.push((e, q));
    }

    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let j = (i + n - 1) % n;
        let (ej, qj) = edges[j];
        let (ei, qi) = edges[i];
        let denom = ej.crossed(&ei);
        let p = if denom.abs() < 1e-15 {
            // Parallel/coincident incident edges: lerp between the offset points.
            GpPnt2d::new((qj.x() + qi.x()) * 0.5, (qj.y() + qi.y()) * 0.5)
        } else {
            let w = qi.xy().subtracted(qj.xy());
            let t = w.crossed(&ei) / denom;
            GpPnt2d::new(qj.x() + t * ej.x, qj.y() + t * ej.y)
        };
        out.push(p);
    }
    Ok(out)
}

/// Signed area of the offset polygon. Returns 0 when the offset is degenerate.
pub fn polygon_offset_area(points: &[GpPnt2d], offset: f64) -> f64 {
    match offset_polygon(points, offset) {
        Ok(p) => polygon_area2d(&p),
        Err(_) => 0.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circle::Geom2dCircle;
    use crate::line::Geom2dLine;
    use occt_core::gp::{GpAx22d, GpCirc2d, GpDir2d};

    fn p2(x: f64, y: f64) -> GpPnt2d {
        GpPnt2d::new(x, y)
    }

    fn square() -> Vec<GpPnt2d> {
        vec![p2(0., 0.), p2(1., 0.), p2(1., 1.), p2(0., 1.)]
    }

    #[test]
    fn offset_square_positive_area() {
        let area = polygon_offset_area(&square(), 0.1);
        assert!((area - 1.44).abs() < 1e-6, "area={area}");
    }

    #[test]
    fn offset_square_negative_area() {
        let area = polygon_offset_area(&square(), -0.1);
        assert!((area - 0.64).abs() < 1e-6, "area={area}");
    }

    #[test]
    fn offset_curve_line_is_parallel() {
        let line = Geom2dLine::from_pnt_dir(p2(0., 0.), GpDir2d::new(1.0, 0.0).unwrap());
        let off = offset_curve(&line as &dyn Curve2d, 0.5);
        let p = off.d0(2.0);
        // Parallel line at distance |offset| (normal of the horizontal line is
        // vertical, so the y-coordinate is exactly the offset).
        assert!((p.y() - 0.5).abs() < 1e-12, "p={p:?}");
        // Constant normal ⇒ derivative of the normal is 0, so d1 == basis d1.
        let (_, v) = off.d1(0.0);
        assert!(v.y().abs() < 1e-9 && (v.x() - 1.0).abs() < 1e-9, "v={v:?}");
    }

    #[test]
    fn offset_curve_circle_radius() {
        let ax = GpAx22d::from_xdir(p2(0., 0.), GpDir2d::default());
        let circ = Geom2dCircle::new(GpCirc2d::new(ax, 1.0));
        // normal2d of a CCW circle points inward, so the offset curve is a
        // concentric circle whose radius differs from r by |offset|.
        let off = offset_curve(&circ as &dyn Curve2d, 0.3);
        let r = off.d0(0.0).distance(&p2(0., 0.));
        assert!((r - 0.7).abs() < 1e-9, "r={r}");
        let off2 = offset_curve(&circ as &dyn Curve2d, -0.3);
        let r2 = off2.d0(0.0).distance(&p2(0., 0.));
        assert!((r2 - 1.3).abs() < 1e-9, "r2={r2}");
    }

    #[test]
    fn offset_polygon_triangle_larger() {
        let tri = vec![p2(0., 0.), p2(2., 0.), p2(0., 2.)];
        let off = offset_polygon(&tri, 0.2).unwrap();
        assert_eq!(off.len(), 3);
        let a = polygon_area2d(&tri);
        let ao = polygon_area2d(&off);
        assert!(ao > a, "ao={ao} a={a}");
        // The (0,0) corner has a 90° interior angle, so the new vertex lies at
        // offset / sin(45°) = offset * sqrt(2) from the corner.
        let d = off[0].distance(&tri[0]);
        assert!((d - 0.2 * std::f64::consts::SQRT_2).abs() < 1e-9, "d={d}");
    }

}
