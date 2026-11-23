//! `GeomToStep_MakeCurve` 2d arm (`GeomToStep_MakeCurve.cxx` Curve2d overload).

use std::sync::Arc;

use occt_core::gp::{GpAx22d, GpCirc2d, GpElips2d, GpHypr2d, GpLin2d, GpParab2d, GpPnt2d};
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_convert::{curve_to_bspline_curve_bspl, DEFAULT_PARAMETERISATION};

use super::super::control::actor_write::helpers::StepGeomItem;
use super::super::control::write_params::StepDataFactors;
use super::cartesian_point::MakeCartesianPoint;
use super::direction::MakeDirection;
use super::{length_scale, GeomToStepRoot};

/// 2d curve → STEP (`GeomToStep_MakeCurve` for `Geom2d_Curve`).
#[derive(Debug, Clone)]
pub struct MakeCurve2d {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeCurve2d {
    /// `GeomToStep_MakeCurve.cxx:110-196` — Line / Conic / Bounded / Trimmed.
    ///
    /// Unrecognised curves leave `done = false`.
    pub fn from_curve2d(c: &dyn Curve2d, factors: &StepDataFactors) -> Self {
        // Exact `Geom2d_Line` (`cxx:114-118`).
        if c.is_geom2d_line() {
            if let Some(l) = c.gp_lin2d() {
                return Self::from_line2d(&l, factors);
            }
        }
        // Exact conics (`cxx:120-178`). Trimmed wrappers recurse later.
        if c.trimmed_basis().is_none() {
            if c.is_geom2d_circle() {
                if let Some(circ) = c.gp_circ2d() {
                    return Self::from_circle2d(&circ, c, factors);
                }
            }
            if let Some(e) = c.gp_elips2d() {
                if !c.is_bspline2d() && !c.is_bezier2d() {
                    return Self::from_ellipse2d(&e, c, factors);
                }
            }
            if let Some(h) = c.gp_hypr2d() {
                if !c.is_bspline2d() && !c.is_bezier2d() {
                    return Self::from_hyperbola2d(&h, factors);
                }
            }
            if let Some(p) = c.gp_parab2d() {
                if !c.is_bspline2d() && !c.is_bezier2d() {
                    return Self::from_parabola2d(&p, factors);
                }
            }
        }
        // Exact `Geom2d_BSplineCurve` (`MakeBoundedCurve.cxx:99-120`).
        if let Some(bs) = c.bspline2d() {
            return Self::from_bspline2d(bs, factors);
        }
        // Exact `Geom2d_BezierCurve` (`MakeBoundedCurve.cxx:122-128`).
        if c.trimmed_basis().is_none() && c.is_bezier2d() {
            if let Some(bs) =
                curve_to_bspline_curve_bspl(c, DEFAULT_PARAMETERISATION)
            {
                return Self::from_bspline2d(&bs, factors);
            }
            return Self {
                root: GeomToStepRoot { done: false },
                value: None,
            };
        }
        // `Geom2d_TrimmedCurve` → basis (`cxx:186-190`).
        if let Some(basis) = c.trimmed_basis() {
            return Self::from_curve2d(basis, factors);
        }
        Self {
            root: GeomToStepRoot { done: false },
            value: None,
        }
    }

    pub fn from_line2d(l: &GpLin2d, factors: &StepDataFactors) -> Self {
        let loc = GpPnt2d::new(l.pos.loc.x(), l.pos.loc.y());
        let p = MakeCartesianPoint::from_pnt2d(&loc, length_scale(factors));
        let dir = MakeDirection::from_xy(l.pos.vdir.x, l.pos.vdir.y);
        let mut vec = StepGeomItem::new("VECTOR");
        if let Some(d) = dir.value() {
            vec.push_ref(d);
        }
        // 2d `MakeVector` forces `lFactor = 1` (`MakeVector.cxx:45-51`); Dir
        // magnitude is 1, so VECTOR.magnitude stays 1.
        vec.reals.push(1.0);
        let mut line = StepGeomItem::new("LINE");
        if let Some(loc) = p.value() {
            line.push_ref(loc);
        }
        line.push_ref(Arc::new(vec));
        done(line)
    }

    /// Circle: indirect axis → BSpline (`cxx:129-149`); else CIRCLE.
    fn from_circle2d(circ: &GpCirc2d, c: &dyn Curve2d, factors: &StepDataFactors) -> Self {
        if !circ.is_direct() {
            if let Some(bs) = curve_to_bspline_curve_bspl(c, DEFAULT_PARAMETERISATION) {
                return Self::from_bspline2d(&bs, factors);
            }
            return Self {
                root: GeomToStepRoot { done: false },
                value: None,
            };
        }
        let ax = make_axis2_placement_2d(&circ.pos, factors);
        let mut item = StepGeomItem::new("CIRCLE");
        item.push_ref(ax);
        // 2d radius stays in parameter units (`GeomToStep_MakeCircle.cxx:71-74`).
        item.reals.push(circ.radius);
        done(item)
    }

    /// Ellipse: indirect → BSpline (`cxx:151-171`); else ELLIPSE.
    fn from_ellipse2d(e: &GpElips2d, c: &dyn Curve2d, factors: &StepDataFactors) -> Self {
        let direct = e.pos.x_direction().crossed(e.pos.y_direction()) >= 0.0;
        if !direct {
            if let Some(bs) = curve_to_bspline_curve_bspl(c, DEFAULT_PARAMETERISATION) {
                return Self::from_bspline2d(&bs, factors);
            }
            return Self {
                root: GeomToStepRoot { done: false },
                value: None,
            };
        }
        let ax = make_axis2_placement_2d(&e.pos, factors);
        let mut item = StepGeomItem::new("ELLIPSE");
        item.push_ref(ax);
        item.reals.push(e.major_radius);
        item.reals.push(e.minor_radius);
        done(item)
    }

    fn from_hyperbola2d(h: &GpHypr2d, factors: &StepDataFactors) -> Self {
        let ax = make_axis2_placement_2d(&h.pos, factors);
        let mut item = StepGeomItem::new("HYPERBOLA");
        item.push_ref(ax);
        item.reals.push(h.major_radius);
        item.reals.push(h.minor_radius);
        done(item)
    }

    fn from_parabola2d(p: &GpParab2d, factors: &StepDataFactors) -> Self {
        let ax = make_axis2_placement_2d(&p.pos, factors);
        let mut item = StepGeomItem::new("PARABOLA");
        item.push_ref(ax);
        item.reals.push(p.focal);
        done(item)
    }

    /// `GeomToStep_MakeBoundedCurve` 2d BSpline / rational (`cxx:99-120`).
    pub fn from_bspline2d(bs: &Geom2dBSplineCurve, factors: &StepDataFactors) -> Self {
        let mut owned = bs.clone();
        if owned.periodic {
            owned.set_not_periodic();
        }
        let s = length_scale(factors);
        let mut poles = Vec::with_capacity(owned.xs.len());
        for i in 0..owned.xs.len() {
            let p = GpPnt2d::new(owned.xs[i], owned.ys[i]);
            let cp = MakeCartesianPoint::from_pnt2d(&p, s);
            if let Some(item) = cp.value() {
                poles.push(item);
            } else {
                poles.push(Arc::new(StepGeomItem::with_id(
                    "CARTESIAN_POINT",
                    (i + 1) as i32,
                )));
            }
        }
        let (knots, mults) = owned.distinct_knots_and_mults();
        // `MakeBSplineCurveWithKnots_gen.pxx:43-50` / `:71-87`.
        let closed = if owned.is_closed() { ".T." } else { ".F." };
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
        let knot_spec = knot_spec_token(owned.knot_distribution());
        match &owned.weights {
            None => {
                let args = vec![
                    "''".into(),
                    owned.degree.to_string(),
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
                    owned.degree,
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

fn done(item: StepGeomItem) -> MakeCurve2d {
    MakeCurve2d {
        root: GeomToStepRoot { done: true },
        value: Some(Arc::new(item)),
    }
}

/// `GeomToStep_MakeAxis2Placement2d` from `gp_Ax22d` (`cxx:59-79`).
fn make_axis2_placement_2d(ax: &GpAx22d, factors: &StepDataFactors) -> Arc<StepGeomItem> {
    let loc = MakeCartesianPoint::from_pnt2d(ax.location(), length_scale(factors));
    let dir = MakeDirection::from_xy(ax.x_direction().x, ax.x_direction().y);
    let mut item = StepGeomItem::new("AXIS2_PLACEMENT_2D");
    if let Some(p) = loc.value() {
        item.push_ref(p);
    }
    if let Some(d) = dir.value() {
        item.push_ref(d);
    }
    Arc::new(item)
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

/// `PCURVE` + `DEFINITIONAL_REPRESENTATION` + 2D geom context
/// (`MakeStepFace.cxx:420-447`).
pub fn make_pcurve(
    surface: Arc<StepGeomItem>,
    curve2d: Arc<StepGeomItem>,
) -> Arc<StepGeomItem> {
    let mut ctx = StepGeomItem::new("COMPLEX_INSTANCE");
    ctx.args = vec![
        "(GEOMETRIC_REPRESENTATION_CONTEXT(2) \
         PARAMETRIC_REPRESENTATION_CONTEXT() \
         REPRESENTATION_CONTEXT('2D SPACE',''))"
            .into(),
    ];
    let ctx = Arc::new(ctx);

    let mut dri = StepGeomItem::new("DEFINITIONAL_REPRESENTATION");
    dri.push_ref(curve2d);
    dri.push_ref(ctx);
    // name, (items), context — format via args so the item list is explicit.
    dri.args = vec!["''".into(), "(#1)".into(), "#2".into()];

    let mut pc = StepGeomItem::new("PCURVE");
    pc.push_ref(surface);
    pc.push_ref(Arc::new(dri));
    Arc::new(pc)
}
