//! `GeomHash_CurveHasher` + typed curve hashers (`GeomHash_CurveHasher.cxx`,
//! `GeomHash_*CurveHasher.pxx`).

use std::sync::Arc;

use occt_core::gp::{GpCirc, GpElips, GpHypr, GpLin, GpParab};
use occt_core::precision::{ANGULAR, CONFUSION};

use crate::curve::Curve;

use super::hash_utils::{occt_hash_i32, occt_hash_i64, occt_hash_words, quantized_hash};
use super::primitives::{AxisPlacementHasher, DirectionHasher, PointHasher};

/// `GeomHash_CurveHasher` (`GeomHash_CurveHasher.hxx:25-39`, `.cxx:40-185`).
#[derive(Debug, Clone, Copy)]
pub struct CurveHasher {
    pub comp_tolerance: f64,
    pub hash_tolerance: f64,
}

impl Default for CurveHasher {
    fn default() -> Self {
        // `hxx:30-31`: Angular / Confusion.
        Self::new(ANGULAR, CONFUSION)
    }
}

impl CurveHasher {
    /// `GeomHash_CurveHasher(theCompTolerance, theHashTolerance)` (`cxx:40-44`).
    pub fn new(comp_tolerance: f64, hash_tolerance: f64) -> Self {
        Self {
            comp_tolerance,
            hash_tolerance,
        }
    }

    /// `operator()(Handle(Geom_Curve))` hash (`cxx:48-104`).
    pub fn hash(&self, curve: &Arc<dyn Curve>) -> u64 {
        // Immediate `Geom_TrimmedCurve` before elementary queries that unwrap
        // through the adaptor (`cxx:91-95` DynamicType Trimmed before Line).
        if let Some((basis, first, last)) = curve.geom_trimmed_immediate() {
            return self.hash_trimmed(&basis, first, last);
        }
        if let Some((basis, offset)) = curve.offset_curve() {
            return self.hash_offset(&basis, offset, curve.offset_curve_direction());
        }
        if let Some(lin) = curve.gp_line() {
            return self.hash_line(&lin);
        }
        if let Some(circ) = curve.gp_circ() {
            return self.hash_circle(&circ);
        }
        if let Some(el) = curve.gp_ellipse() {
            return self.hash_ellipse(&el);
        }
        if let Some(hy) = curve.gp_hyperbola() {
            return self.hash_hyperbola(&hy);
        }
        if let Some(pa) = curve.gp_parabola() {
            return self.hash_parabola(&pa);
        }
        // Bezier before BSpline (`cxx:81-89`).
        if curve.as_bspline_curve().is_none() {
            if let Some(poles) = curve.bezier_poles() {
                return self.hash_bezier(poles, curve.bezier_weights(), curve.nurbs_degree());
            }
        }
        if let Some(bs) = curve.as_bspline_curve() {
            return self.hash_bspline(bs);
        }
        // UNPORTED: `Standard_CStringHasher{}(aType->Name())` (`cxx:102-103`) —
        // dyn Curve has no RTTI type name. Fail-closed: Arc pointer identity.
        arc_ptr_hash(curve)
    }

    /// `operator()(Handle, Handle)` equal (`cxx:108-185`).
    pub fn eq(&self, a: &Arc<dyn Curve>, b: &Arc<dyn Curve>) -> bool {
        if Arc::ptr_eq(a, b) {
            return true;
        }
        let kind_a = curve_kind(a.as_ref());
        let kind_b = curve_kind(b.as_ref());
        if kind_a != kind_b {
            return false;
        }
        match kind_a {
            CurveKind::Trimmed => {
                let (ba, fa, la) = a.geom_trimmed_immediate().expect("trimmed");
                let (bb, fb, lb) = b.geom_trimmed_immediate().expect("trimmed");
                self.eq_trimmed(&ba, fa, la, &bb, fb, lb)
            }
            CurveKind::Offset => {
                let (ba, oa) = a.offset_curve().expect("offset");
                let (bb, ob) = b.offset_curve().expect("offset");
                self.eq_offset(
                    &ba,
                    oa,
                    a.offset_curve_direction(),
                    &bb,
                    ob,
                    b.offset_curve_direction(),
                )
            }
            CurveKind::Line => self.eq_line(&a.gp_line().unwrap(), &b.gp_line().unwrap()),
            CurveKind::Circle => self.eq_circle(&a.gp_circ().unwrap(), &b.gp_circ().unwrap()),
            CurveKind::Ellipse => self.eq_ellipse(&a.gp_ellipse().unwrap(), &b.gp_ellipse().unwrap()),
            CurveKind::Hyperbola => {
                self.eq_hyperbola(&a.gp_hyperbola().unwrap(), &b.gp_hyperbola().unwrap())
            }
            CurveKind::Parabola => {
                self.eq_parabola(&a.gp_parabola().unwrap(), &b.gp_parabola().unwrap())
            }
            CurveKind::Bezier => {
                let pa = a.bezier_poles().unwrap();
                let pb = b.bezier_poles().unwrap();
                self.eq_bezier(pa, a.bezier_weights(), pb, b.bezier_weights())
            }
            CurveKind::BSpline => {
                self.eq_bspline(a.as_bspline_curve().unwrap(), b.as_bspline_curve().unwrap())
            }
            CurveKind::Unknown => {
                // UNPORTED type-name path (`cxx:183-184`): pointer identity.
                Arc::ptr_eq(a, b)
            }
        }
    }

    // --- typed hashers (`*.pxx`) ---

    /// `GeomHash_LineHasher` (`GeomHash_LineHasher.pxx:906-925`).
    fn hash_line(&self, lin: &GpLin) -> u64 {
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[ph.hash(&lin.location()), dh.hash(&lin.direction())])
    }

    fn eq_line(&self, a: &GpLin, b: &GpLin) -> bool {
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        ph.eq(&a.location(), &b.location()) && dh.eq(&a.direction(), &b.direction())
    }

    /// `GeomHash_CircleHasher` (`GeomHash_CircleHasher.pxx:537-556`).
    fn hash_circle(&self, c: &GpCirc) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ax.hash(&c.position()),
            quantized_hash(c.radius(), self.hash_tolerance),
        ])
    }

    fn eq_circle(&self, a: &GpCirc, b: &GpCirc) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(&a.position(), &b.position())
            && (a.radius() - b.radius()).abs() <= self.comp_tolerance
    }

    /// `GeomHash_EllipseHasher` (`GeomHash_EllipseHasher.pxx:779-800`).
    fn hash_ellipse(&self, e: &GpElips) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ax.hash(e.position()),
            quantized_hash(e.major_radius(), self.hash_tolerance),
            quantized_hash(e.minor_radius(), self.hash_tolerance),
        ])
    }

    fn eq_ellipse(&self, a: &GpElips, b: &GpElips) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(a.position(), b.position())
            && (a.major_radius() - b.major_radius()).abs() <= self.comp_tolerance
            && (a.minor_radius() - b.minor_radius()).abs() <= self.comp_tolerance
    }

    /// `GeomHash_HyperbolaHasher` (`GeomHash_HyperbolaHasher.pxx:842-864`).
    fn hash_hyperbola(&self, h: &GpHypr) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ax.hash(h.position()),
            quantized_hash(h.major_radius, self.hash_tolerance),
            quantized_hash(h.minor_radius, self.hash_tolerance),
        ])
    }

    fn eq_hyperbola(&self, a: &GpHypr, b: &GpHypr) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(a.position(), b.position())
            && (a.major_radius - b.major_radius).abs() <= self.comp_tolerance
            && (a.minor_radius - b.minor_radius).abs() <= self.comp_tolerance
    }

    /// `GeomHash_ParabolaHasher` (`GeomHash_ParabolaHasher.pxx:1094-1113`).
    fn hash_parabola(&self, p: &GpParab) -> u64 {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        occt_hash_words(&[
            ax.hash(p.position()),
            quantized_hash(p.focal, self.hash_tolerance),
        ])
    }

    fn eq_parabola(&self, a: &GpParab, b: &GpParab) -> bool {
        let ax = AxisPlacementHasher::new(self.comp_tolerance, self.hash_tolerance);
        ax.eq(a.position(), b.position()) && (a.focal - b.focal).abs() <= self.comp_tolerance
    }

    /// `GeomHash_BezierCurveHasher` (`GeomHash_BezierCurveHasher.pxx:104-152`).
    fn hash_bezier(
        &self,
        poles: &[occt_core::gp::GpPnt],
        weights: Option<&[f64]>,
        degree: Option<usize>,
    ) -> u64 {
        let deg = degree.unwrap_or(poles.len().saturating_sub(1)) as i32;
        let rational = weights.is_some() as i32;
        occt_hash_words(&[
            occt_hash_i32(deg),
            occt_hash_i32(poles.len() as i32),
            occt_hash_i32(rational),
        ])
    }

    fn eq_bezier(
        &self,
        poles_a: &[occt_core::gp::GpPnt],
        weights_a: Option<&[f64]>,
        poles_b: &[occt_core::gp::GpPnt],
        weights_b: Option<&[f64]>,
    ) -> bool {
        if poles_a.len() != poles_b.len() {
            return false;
        }
        let deg_a = poles_a.len().saturating_sub(1);
        let deg_b = poles_b.len().saturating_sub(1);
        if deg_a != deg_b {
            return false;
        }
        if weights_a.is_some() != weights_b.is_some() {
            return false;
        }
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        for (pa, pb) in poles_a.iter().zip(poles_b.iter()) {
            if !ph.eq(pa, pb) {
                return false;
            }
        }
        if let (Some(wa), Some(wb)) = (weights_a, weights_b) {
            if wa.len() != wb.len() {
                return false;
            }
            for (a, b) in wa.iter().zip(wb.iter()) {
                if (a - b).abs() > self.comp_tolerance {
                    return false;
                }
            }
        }
        true
    }

    /// `GeomHash_BSplineCurveHasher` (`GeomHash_BSplineCurveHasher.pxx:298-363`).
    fn hash_bspline(&self, c: &crate::GeomBSplineCurve) -> u64 {
        let rational = c.is_rational() as i32;
        occt_hash_words(&[
            occt_hash_i32(c.degree() as i32),
            occt_hash_i32(c.nb_poles() as i32),
            // OCCT `NbKnots()` is the distinct knot count.
            occt_hash_i32(c.distinct_knots().len() as i32),
            occt_hash_i32(rational),
        ])
    }

    fn eq_bspline(&self, a: &crate::GeomBSplineCurve, b: &crate::GeomBSplineCurve) -> bool {
        if a.degree() != b.degree() {
            return false;
        }
        let ka = a.distinct_knots();
        let kb = b.distinct_knots();
        let ma = a.multiplicities();
        let mb = b.multiplicities();
        if ka.len() != kb.len() || ma.len() != mb.len() {
            return false;
        }
        for i in 0..ka.len() {
            if (ka[i] - kb[i]).abs() > self.comp_tolerance || ma[i] != mb[i] {
                return false;
            }
        }
        if a.is_rational() != b.is_rational() {
            return false;
        }
        let ph = PointHasher::new(self.comp_tolerance, self.hash_tolerance);
        if a.nb_poles() != b.nb_poles() {
            return false;
        }
        for i in 0..a.nb_poles() {
            if !ph.eq(a.pole(i), b.pole(i)) {
                return false;
            }
        }
        if a.is_rational() {
            let wa = a.bspline_weights().unwrap_or(&[]);
            let wb = b.bspline_weights().unwrap_or(&[]);
            if wa.len() != wb.len() {
                return false;
            }
            for (x, y) in wa.iter().zip(wb.iter()) {
                if (x - y).abs() > self.comp_tolerance {
                    return false;
                }
            }
        }
        true
    }

    /// `GeomHash_TrimmedCurveHasher` (`GeomHash_TrimmedCurveHasher.pxx:1601-1622`).
    fn hash_trimmed(&self, basis: &Arc<dyn Curve>, first: f64, last: f64) -> u64 {
        occt_hash_words(&[
            self.hash(basis),
            quantized_hash(first, self.hash_tolerance),
            quantized_hash(last, self.hash_tolerance),
        ])
    }

    fn eq_trimmed(
        &self,
        ba: &Arc<dyn Curve>,
        fa: f64,
        la: f64,
        bb: &Arc<dyn Curve>,
        fb: f64,
        lb: f64,
    ) -> bool {
        self.eq(ba, bb)
            && (fa - fb).abs() <= self.comp_tolerance
            && (la - lb).abs() <= self.comp_tolerance
    }

    /// `GeomHash_OffsetCurveHasher` (`GeomHash_OffsetCurveHasher.pxx:968-991`).
    fn hash_offset(
        &self,
        basis: &Arc<dyn Curve>,
        offset: f64,
        direction: Option<occt_core::gp::GpDir>,
    ) -> u64 {
        let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
        let dir_h = match direction {
            Some(d) => dh.hash(&d),
            // UNPORTED: Direction missing on trait wrapper — zero word.
            None => 0,
        };
        occt_hash_words(&[
            self.hash(basis),
            quantized_hash(offset, self.hash_tolerance),
            dir_h,
        ])
    }

    fn eq_offset(
        &self,
        ba: &Arc<dyn Curve>,
        oa: f64,
        da: Option<occt_core::gp::GpDir>,
        bb: &Arc<dyn Curve>,
        ob: f64,
        db: Option<occt_core::gp::GpDir>,
    ) -> bool {
        if !self.eq(ba, bb) || (oa - ob).abs() > self.comp_tolerance {
            return false;
        }
        match (da, db) {
            (Some(a), Some(b)) => {
                let dh = DirectionHasher::new(self.comp_tolerance, self.hash_tolerance);
                dh.eq(&a, &b)
            }
            (None, None) => true,
            _ => false,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CurveKind {
    Line,
    Circle,
    Ellipse,
    Hyperbola,
    Parabola,
    Bezier,
    BSpline,
    Trimmed,
    Offset,
    Unknown,
}

fn curve_kind(c: &dyn Curve) -> CurveKind {
    // Match `DynamicType` order used by `GeomHash_CurveHasher.cxx:56-100`:
    // Trimmed / Offset are exact classes, checked before elementary unwraps.
    if c.geom_trimmed_immediate().is_some() {
        return CurveKind::Trimmed;
    }
    if c.offset_curve().is_some() {
        return CurveKind::Offset;
    }
    if c.gp_line().is_some() {
        return CurveKind::Line;
    }
    if c.gp_circ().is_some() {
        return CurveKind::Circle;
    }
    if c.gp_ellipse().is_some() {
        return CurveKind::Ellipse;
    }
    if c.gp_hyperbola().is_some() {
        return CurveKind::Hyperbola;
    }
    if c.gp_parabola().is_some() {
        return CurveKind::Parabola;
    }
    if c.as_bspline_curve().is_some() {
        return CurveKind::BSpline;
    }
    if c.bezier_poles().is_some() {
        return CurveKind::Bezier;
    }
    CurveKind::Unknown
}

fn arc_ptr_hash(curve: &Arc<dyn Curve>) -> u64 {
    occt_hash_i64(Arc::as_ptr(curve) as *const () as usize as i64)
}
