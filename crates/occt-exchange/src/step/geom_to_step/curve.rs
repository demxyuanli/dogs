//! `GeomToStep_MakeCurve` (`GeomToStep_MakeCurve.cxx:50-104`).

use std::sync::Arc;

use occt_core::gp::{GpCirc, GpElips, GpHypr, GpLin, GpParab};
use occt_geom::{Curve, GeomBSplineCurve, GeomBezierCurve};

use super::super::control::actor_write::helpers::StepGeomItem;
use super::super::control::write_params::StepDataFactors;
use super::axis2_placement3d::MakeAxis2Placement3d;
use super::cartesian_point::MakeCartesianPoint;
use super::vector::MakeVector;
use super::{length_scale, GeomToStepRoot};

/// `GeomToStep_MakeCurve`.
#[derive(Debug, Clone)]
pub struct MakeCurve {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeCurve {
    /// `GeomToStep_MakeCurve(C, factors)` — Line / Conic / Trimmed / Bounded.
    ///
    /// Unrecognised curves leave `done = false` (`cxx:100-103`).
    pub fn from_curve(c: &dyn Curve, factors: &StepDataFactors) -> Self {
        if let Some(l) = c.gp_line() {
            return Self::from_line(&l, factors);
        }
        if let Some(circ) = c.gp_circ() {
            return Self::from_circle(&circ, factors);
        }
        if let Some(e) = c.gp_ellipse() {
            return Self::from_ellipse(&e, factors);
        }
        if let Some(h) = c.gp_hyperbola() {
            return Self::from_hyperbola(&h, factors);
        }
        if let Some(p) = c.gp_parabola() {
            return Self::from_parabola(&p, factors);
        }
        if c.is_geom_trimmed() {
            // Basis U from `untrimmed_basis` (OCCT `T->First/LastParameter`).
            if let Some((basis, bf, bl)) = c.untrimmed_basis() {
                if let (Some(poles), Some(knots), Some(deg)) = (
                    basis.bspline_poles(),
                    basis.bspline_knots(),
                    basis.nurbs_degree(),
                ) {
                    let bs = match basis.bspline_weights() {
                        Some(w) if w.len() == poles.len() => GeomBSplineCurve::rational(
                            poles.to_vec(),
                            w.to_vec(),
                            knots.to_vec(),
                            deg,
                        ),
                        _ => GeomBSplineCurve::new(poles.to_vec(), knots.to_vec(), deg),
                    };
                    if let Ok(mut bs) = bs {
                        bs.set_periodic_flag(basis.is_periodic());
                        if bs
                            .segment(bf, bl, occt_core::precision::PCONFUSION)
                            .is_ok()
                        {
                            return Self::from_bspline(&bs, factors);
                        }
                    }
                } else if let Some(poles) = basis.bezier_poles() {
                    // `GeomToStep_MakeCurve.cxx:77-82`:
                    // `Bez = B->Copy(); Bez->Segment(U1,U2); CurveToBSplineCurve(Bez)`.
                    let mut bez = match basis.bezier_weights() {
                        Some(w) if w.len() == poles.len() => {
                            GeomBezierCurve::with_weights(poles.to_vec(), w.to_vec())
                        }
                        _ => GeomBezierCurve::new(poles.to_vec()),
                    };
                    if let Ok(ref mut bez) = bez {
                        bez.segment(bf, bl);
                        if let Ok(bs) = occt_geom::convert_bspl::curve_to_bspline_curve(
                            bez,
                            occt_core::convert::ParameterisationType::TgtThetaOver2,
                        ) {
                            return Self::from_bspline(&bs, factors);
                        }
                    }
                } else {
                    return Self::from_curve(basis.as_ref(), factors);
                }
            }
        }
        if c.bspline_poles().is_some() {
            if let Some(bs) = bounded_bspline_of_curve(c) {
                return Self::from_bspline(&bs, factors);
            }
        }
        if c.bezier_poles().is_some() {
            if let Ok(bs) = occt_geom::convert_bspl::curve_to_bspline_curve(
                c,
                occt_core::convert::ParameterisationType::TgtThetaOver2,
            ) {
                return Self::from_bspline(&bs, factors);
            }
        }
        Self {
            root: GeomToStepRoot { done: false },
            value: None,
        }
    }

    pub fn from_line(l: &GpLin, factors: &StepDataFactors) -> Self {
        let p = MakeCartesianPoint::from_point(&l.location(), length_scale(factors));
        // GeomToStep_MakeLine: VECTOR magnitude is 1 (length units).
        let dir = l.direction();
        let v = MakeVector::from_vec(
            &occt_core::gp::GpVec::from_xyz(dir.xyz()),
            factors,
        );
        let mut line = StepGeomItem::new("LINE");
        if let Some(loc) = p.value() {
            line.push_ref(loc);
        }
        if let Some(vec) = v.value() {
            line.push_ref(vec);
        }
        done(line)
    }

    pub fn from_circle(c: &GpCirc, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax2(&c.position(), factors);
        let mut item = StepGeomItem::new("CIRCLE");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        item.reals.push(c.radius() / length_scale(factors));
        done(item)
    }

    pub fn from_ellipse(e: &GpElips, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax2(e.position(), factors);
        let mut item = StepGeomItem::new("ELLIPSE");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        let s = length_scale(factors);
        item.reals.push(e.major_radius / s);
        item.reals.push(e.minor_radius / s);
        done(item)
    }

    pub fn from_hyperbola(h: &GpHypr, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax2(h.position(), factors);
        let mut item = StepGeomItem::new("HYPERBOLA");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        let s = length_scale(factors);
        item.reals.push(h.major_radius / s);
        item.reals.push(h.minor_radius / s);
        done(item)
    }

    pub fn from_parabola(p: &GpParab, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax2(p.position(), factors);
        let mut item = StepGeomItem::new("PARABOLA");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        item.reals.push(p.focal / length_scale(factors));
        done(item)
    }

    pub fn from_bspline(bs: &GeomBSplineCurve, factors: &StepDataFactors) -> Self {
        let s = length_scale(factors);
        let mut poles = Vec::with_capacity(bs.poles.len());
        for (i, p) in bs.poles.iter().enumerate() {
            let cp = MakeCartesianPoint::from_point(p, s);
            if let Some(item) = cp.value() {
                poles.push(item);
            } else {
                poles.push(Arc::new(
                    StepGeomItem::with_id("CARTESIAN_POINT", (i + 1) as i32),
                ));
            }
        }
        let mults = knot_multiplicities(&bs.knots);
        let knots = unique_knots(&bs.knots);
        let closed = if bs.is_closed() { ".T." } else { ".F." };
        let pole_list = (1..=poles.len())
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",");
        let mults_s = format!(
            "({})",
            mults
                .iter()
                .map(|m| m.to_string())
                .collect::<Vec<_>>()
                .join(",")
        );
        let knots_s = format!(
            "({})",
            knots
                .iter()
                .map(|k| format_real(*k))
                .collect::<Vec<_>>()
                .join(",")
        );
        let knot_spec = knot_spec_token(bs.knot_distribution());
        // Match OCCT / ISO: no SELF weights slot; mults before knots
        // (`data/Shape-2.step:204-205`). Rational -> complex instance.
        match &bs.weights {
            None => {
                let args = vec![
                    "''".into(),
                    bs.degree.to_string(),
                    format!("({pole_list})"),
                    ".UNSPECIFIED.".into(),
                    closed.into(),
                    ".F.".into(),
                    mults_s,
                    knots_s,
                    knot_spec.into(),
                ];
                let mut item = StepGeomItem::new("B_SPLINE_CURVE_WITH_KNOTS");
                item.refs = poles;
                item.args = args;
                done(item)
            }
            Some(w) => {
                let weights = format!(
                    "({})",
                    w.iter()
                        .map(|wi| format_real(*wi))
                        .collect::<Vec<_>>()
                        .join(",")
                );
                let body = format!(
                    "(BOUNDED_CURVE() B_SPLINE_CURVE({},({pole_list}),.UNSPECIFIED.,{closed},.F.) \
                     B_SPLINE_CURVE_WITH_KNOTS({mults_s},{knots_s},{knot_spec}) \
                     GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE({weights}) \
                     REPRESENTATION_ITEM('') CURVE())",
                    bs.degree,
                );
                let mut item = StepGeomItem::new("COMPLEX_INSTANCE");
                item.refs = poles;
                item.args = vec![body];
                done(item)
            }
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.value.clone()
    }
}

fn done(item: StepGeomItem) -> MakeCurve {
    MakeCurve {
        root: GeomToStepRoot { done: true },
        value: Some(Arc::new(item)),
    }
}

fn bounded_bspline_of_curve(c: &dyn Curve) -> Option<GeomBSplineCurve> {
    // `GeomToStep_MakeBoundedCurve.cxx:44-51`: `Copy()` then `SetNotPeriodic()`
    // when periodic. Rebuilding via non-periodic `new` / `rational` rejects the
    // periodic pole/knot counts (`check_degree`), so closed Shape edges became
    // EDGE_CURVE `$`. Build with the periodic flag first, then open.
    let poles = c.bspline_poles()?.to_vec();
    let knots = c.bspline_knots()?.to_vec();
    let degree = c.nurbs_degree()?;
    let weights = c.bspline_weights().map(|w| w.to_vec());
    let periodic = c.is_periodic();
    let mut bs = match weights {
        Some(w) if w.len() == poles.len() => {
            if periodic {
                GeomBSplineCurve::from_parts(poles, Some(w), knots, degree, true)
            } else {
                GeomBSplineCurve::rational(poles, w, knots, degree).ok()?
            }
        }
        _ => {
            if periodic {
                GeomBSplineCurve::from_parts(poles, None, knots, degree, true)
            } else {
                GeomBSplineCurve::new(poles, knots, degree).ok()?
            }
        }
    };
    if periodic {
        bs.set_not_periodic();
    }
    Some(bs)
}

fn unique_knots(knots: &[f64]) -> Vec<f64> {
    let mut out: Vec<f64> = Vec::new();
    for &k in knots {
        if out.last() != Some(&k) {
            out.push(k);
        }
    }
    out
}

fn knot_multiplicities(knots: &[f64]) -> Vec<i32> {
    let mut mults = Vec::new();
    let mut i = 0;
    while i < knots.len() {
        let mut j = i + 1;
        while j < knots.len() && knots[j] == knots[i] {
            j += 1;
        }
        mults.push((j - i) as i32);
        i = j;
    }
    mults
}

fn knot_spec_token(d: occt_core::kernel::geomabs::BSplKnotDistribution) -> &'static str {
    use occt_core::kernel::geomabs::BSplKnotDistribution as D;
    match d {
        D::NonUniform => ".UNSPECIFIED.",
        D::Uniform => ".UNIFORM_KNOTS.",
        D::QuasiUniform => ".QUASI_UNIFORM_KNOTS.",
        D::PiecewiseBezier => ".PIECEWISE_BEZIER_KNOTS.",
    }
}

fn format_real(v: f64) -> String {
    if v == 0.0 {
        return "0.".into();
    }
    let mut s = format!("{v}");
    if !s.contains('.') && !s.contains('e') && !s.contains('E') {
        s.push('.');
    }
    s
}
