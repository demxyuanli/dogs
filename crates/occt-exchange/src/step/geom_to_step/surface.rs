//! `GeomToStep_MakeSurface` / `MakeBoundedSurface`
//! (`GeomToStep_MakeSurface.cxx`, `GeomToStep_MakeBoundedSurface.cxx`).

use std::sync::Arc;

use occt_core::gp::{GpCone, GpCylinder, GpPln, GpSphere, GpTorus};
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::Surface;

use super::super::control::actor_write::helpers::StepGeomItem;
use super::super::control::write_params::StepDataFactors;
use super::super::write_context::bounded_bspline_surface;
use super::axis1_placement::MakeAxis1Placement;
use super::axis2_placement3d::MakeAxis2Placement3d;
use super::cartesian_point::MakeCartesianPoint;
use super::curve::MakeCurve;
use super::vector::MakeVector;
use super::{length_scale, GeomToStepRoot};

/// `GeomToStep_MakeSurface`.
#[derive(Debug, Clone)]
pub struct MakeSurface {
    root: GeomToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeSurface {
    /// `GeomToStep_MakeSurface(S, factors)`.
    ///
    /// Bounded surfaces first (`cxx:44-48`), then elementary.
    /// Unrecognised surfaces leave `done = false` (`cxx:78-84`).
    pub fn from_surface(s: &dyn Surface, factors: &StepDataFactors) -> Self {
        // `MakeBoundedSurface.cxx:83-88`: exact RTS before BSpline/Bezier peel.
        // Face writers peel RTS first (`MakeStepFace.cxx:176-184`); this arm is
        // for MakeSurface called with an RTS handle directly.
        if s.rectangular_trimmed_basis().is_some() {
            return Self::from_rectangular_trimmed(s, factors);
        }
        // GeomToStep_MakeBoundedSurface.cxx:39-80 via write_context helper.
        if let Some(bs) = bounded_bspline_surface(s) {
            return Self::from_bspline_surface(&bs, factors);
        }
        if let Some(pln) = s.gp_pln() {
            return Self::from_plane(&pln, factors);
        }
        if let Some(cyl) = s.gp_cylinder() {
            return Self::from_cylinder(&cyl, factors);
        }
        if let Some(cone) = s.gp_cone() {
            return Self::from_cone(&cone, factors);
        }
        if let Some(sph) = s.gp_sphere() {
            return Self::from_sphere(&sph, factors);
        }
        if let Some(tor) = s.gp_torus() {
            return Self::from_torus(&tor, factors);
        }
        // GeomToStep_MakeSurface.cxx swept arms.
        if s.is_surface_of_revolution() {
            if let (Some(basis), Some(axis)) =
                (s.revolution_basis_curve(), s.revolution_axis())
            {
                let mk_c = MakeCurve::from_curve(basis.as_ref(), factors);
                let mk_a = MakeAxis1Placement::from_ax1(&axis, factors);
                if let (Some(c), Some(a)) = (mk_c.value(), mk_a.value()) {
                    let mut item = StepGeomItem::new("SURFACE_OF_REVOLUTION");
                    item.push_ref(c);
                    item.push_ref(a);
                    return done(item);
                }
            }
        }
        if s.is_surface_of_linear_extrusion() {
            if let (Some(basis), Some(dir)) =
                (s.extrusion_basis_curve(), s.extrusion_direction())
            {
                // GeomToStep_MakeSurfaceOfLinearExtrusion.cxx:41-49: MakeVector.
                let mk_c = MakeCurve::from_curve(basis.as_ref(), factors);
                let mk_v = MakeVector::from_vec(
                    &occt_core::gp::GpVec::from_xyz(dir.xyz()),
                    factors,
                );
                if let (Some(c), Some(v)) = (mk_c.value(), mk_v.value()) {
                    let mut item = StepGeomItem::new("SURFACE_OF_LINEAR_EXTRUSION");
                    item.push_ref(c);
                    item.push_ref(v);
                    return done(item);
                }
            }
        }
        if let (Some(basis), Some(dist)) = (s.offset_basis_surface(), s.offset_distance()) {
            let mk_b = Self::from_surface(basis.as_ref(), factors);
            if let Some(b) = mk_b.value() {
                // GeomToStep_MakeSurface.cxx:61-74 Init: selfIntersect = LFalse.
                // RWStepGeom_RWOffsetSurface.cxx:65-83 writes 4 attrs.
                let mut item = StepGeomItem::new("OFFSET_SURFACE");
                item.push_ref(b);
                item.reals.push(dist / length_scale(factors));
                item.reals.push(0.0); // self_intersect .F.
                return done(item);
            }
        }
        Self {
            root: GeomToStepRoot { done: false },
            value: None,
        }
    }

    /// `GeomToStep_MakeBSplineSurfaceWithKnots` (+ rational complex instance).
    pub fn from_bspline_surface(bs: &GeomBSplineSurface, factors: &StepDataFactors) -> Self {
        let scale = length_scale(factors);
        let mut poles: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut pole_rows: Vec<String> = Vec::with_capacity(bs.poles.len());
        let mut idx = 1usize;
        for row in &bs.poles {
            let mut cells = Vec::with_capacity(row.len());
            for p in row {
                let cp = MakeCartesianPoint::from_point(p, scale);
                if let Some(item) = cp.value() {
                    poles.push(item);
                } else {
                    poles.push(Arc::new(StepGeomItem::with_id(
                        "CARTESIAN_POINT",
                        idx as i32,
                    )));
                }
                cells.push(format!("#{idx}"));
                idx += 1;
            }
            pole_rows.push(format!("({})", cells.join(",")));
        }
        let poles_grid = format!("({})", pole_rows.join(","));
        let (u_knots, u_mult) = bs.distinct_knots_and_mults_u();
        let (v_knots, v_mult) = bs.distinct_knots_and_mults_v();
        let real_list = |v: &[f64]| {
            v.iter()
                .map(|k| format_real(*k))
                .collect::<Vec<_>>()
                .join(",")
        };
        let int_list = |v: &[i32]| v.iter().map(|m| m.to_string()).collect::<Vec<_>>().join(",");
        let flag = |on: bool| if on { ".T." } else { ".F." };
        let closed_u = flag(bs.is_u_closed());
        let closed_v = flag(bs.is_v_closed());
        let u_mults = format!("({})", int_list(&u_mult));
        let v_mults = format!("({})", int_list(&v_mult));
        let u_knots_s = format!("({})", real_list(&u_knots));
        let v_knots_s = format!("({})", real_list(&v_knots));
        let knot_spec = {
            let (du, dv) = (bs.u_knot_distribution(), bs.v_knot_distribution());
            if du == dv {
                knot_spec_token(du)
            } else {
                ".UNSPECIFIED."
            }
        };

        match &bs.weights {
            None => {
                let args = vec![
                    "''".into(),
                    bs.deg_u().to_string(),
                    bs.deg_v().to_string(),
                    poles_grid,
                    ".UNSPECIFIED.".into(),
                    closed_u.into(),
                    closed_v.into(),
                    ".F.".into(),
                    u_mults,
                    v_mults,
                    u_knots_s,
                    v_knots_s,
                    knot_spec.into(),
                ];
                let mut item = StepGeomItem::new("B_SPLINE_SURFACE_WITH_KNOTS");
                item.refs = poles;
                item.args = args;
                done(item)
            }
            Some(w) => {
                let weights = format!(
                    "({})",
                    w.iter()
                        .map(|row| {
                            format!(
                                "({})",
                                row.iter()
                                    .map(|wi| format_real(*wi))
                                    .collect::<Vec<_>>()
                                    .join(",")
                            )
                        })
                        .collect::<Vec<_>>()
                        .join(",")
                );
                // Complex instance body (`write_bspline_surface` rational arm).
                let body = format!(
                    "(BOUNDED_SURFACE() \
                     B_SPLINE_SURFACE({},{},{},.UNSPECIFIED.,{closed_u},{closed_v},.F.) \
                     B_SPLINE_SURFACE_WITH_KNOTS({u_mults},{v_mults},{u_knots_s},{v_knots_s},{knot_spec}) \
                     GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE({weights}) \
                     REPRESENTATION_ITEM('') SURFACE())",
                    bs.deg_u(),
                    bs.deg_v(),
                    poles_grid
                );
                let mut item = StepGeomItem::new("COMPLEX_INSTANCE");
                item.refs = poles;
                item.args = vec![body];
                done(item)
            }
        }
    }

    /// `GeomToStep_MakeRectangularTrimmedSurface` (`cxx:36-99`).
    pub fn from_rectangular_trimmed(s: &dyn Surface, factors: &StepDataFactors) -> Self {
        let Some(basis) = s.rectangular_trimmed_basis() else {
            return Self {
                root: GeomToStepRoot { done: false },
                value: None,
            };
        };
        let Some((u1, u2, v1, v2, _ut, _vt)) = s.rectangular_trimmed_spec() else {
            return Self {
                root: GeomToStepRoot { done: false },
                value: None,
            };
        };
        let mk_b = Self::from_surface(basis.as_ref(), factors);
        let Some(basis_item) = mk_b.value() else {
            return Self {
                root: GeomToStepRoot { done: false },
                value: None,
            };
        };
        let (u_fact, v_fact) =
            rectangular_trimmed_uv_scale(basis.as_ref(), length_scale(factors));
        // `cxx:97`: Usense / Vsense fixed `.T.` / `.T.`.
        let mut item = StepGeomItem::new("RECTANGULAR_TRIMMED_SURFACE");
        item.push_ref(basis_item);
        item.args = vec![
            "''".into(),
            "#1".into(),
            format_surf_real(u1 * u_fact),
            format_surf_real(u2 * u_fact),
            format_surf_real(v1 * v_fact),
            format_surf_real(v2 * v_fact),
            ".T.".into(),
            ".T.".into(),
        ];
        done(item)
    }

    pub fn from_plane(pln: &GpPln, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax3(&pln.position(), factors);
        let mut item = StepGeomItem::new("PLANE");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        done(item)
    }

    pub fn from_cylinder(cyl: &GpCylinder, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax3(&cyl.position(), factors);
        let mut item = StepGeomItem::new("CYLINDRICAL_SURFACE");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        item.reals.push(cyl.radius() / length_scale(factors));
        done(item)
    }

    pub fn from_cone(cone: &GpCone, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax3(&cone.position(), factors);
        let mut item = StepGeomItem::new("CONICAL_SURFACE");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        item.reals.push(cone.radius() / length_scale(factors));
        item.reals.push(cone.semi_angle());
        done(item)
    }

    pub fn from_sphere(sph: &GpSphere, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax3(sph.position(), factors);
        let mut item = StepGeomItem::new("SPHERICAL_SURFACE");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        item.reals.push(sph.radius() / length_scale(factors));
        done(item)
    }

    pub fn from_torus(tor: &GpTorus, factors: &StepDataFactors) -> Self {
        let ax = MakeAxis2Placement3d::from_ax3(&tor.pos, factors);
        let mut item = StepGeomItem::new("TOROIDAL_SURFACE");
        if let Some(a) = ax.value() {
            item.push_ref(a);
        }
        let s = length_scale(factors);
        item.reals.push(tor.major_radius / s);
        item.reals.push(tor.minor_radius / s);
        done(item)
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.value.clone()
    }
}

fn done(item: StepGeomItem) -> MakeSurface {
    MakeSurface {
        root: GeomToStepRoot { done: true },
        value: Some(Arc::new(item)),
    }
}

/// `GeomToStep_MakeRectangularTrimmedSurface.cxx:60-90` — UV scale into STEP.
///
/// `AngleFact` is hardcoded `180/pi` (degrees), not `FactorRadianDegree`.
/// Length axes use `1 / LengthFactor`.
pub fn rectangular_trimmed_uv_scale(basis: &dyn Surface, length_factor: f64) -> (f64, f64) {
    let angle_fact = 180.0 / std::f64::consts::PI;
    let length_fact = if length_factor == 0.0 {
        1.0
    } else {
        length_factor
    };
    if basis.gp_cylinder().is_some() {
        (angle_fact, 1.0 / length_fact)
    } else if basis.is_surface_of_revolution() {
        (angle_fact, 1.0)
    } else if basis.gp_torus().is_some() || basis.gp_sphere().is_some() {
        (angle_fact, angle_fact)
    } else if let Some((_, semi)) = basis.cone_ref() {
        (angle_fact, semi.cos() / length_fact)
    } else if basis.gp_pln().is_some() {
        (1.0 / length_fact, 1.0 / length_fact)
    } else {
        (1.0, 1.0)
    }
}

fn format_surf_real(v: f64) -> String {
    if v == 0.0 {
        return "0.".into();
    }
    let mut s = format!("{v}");
    if !s.contains('.') && !s.contains('e') && !s.contains('E') {
        s.push('.');
    }
    s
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
