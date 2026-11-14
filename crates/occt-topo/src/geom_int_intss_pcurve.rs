//! `GeomInt_IntSS::BuildPCurves`, `TreatRLine`, `TrimILineOnSurfBoundaries`,
//! `AdjustUPeriodic`.
//!
//! Source: `GeomInt_IntSS_1.cxx:55-103`, `:1098-1168`, `:1172-1325`, `:1327-1448`.

use std::sync::Arc;

use occt_core::bnd::BndBox2d;
use occt_core::gp::{GpPnt2d, GpTrsf2d, GpVec2d};
use occt_core::precision::{PCONFUSION, Precision, RESOLUTION, CONFUSION};
use occt_geom::approx::curve_on_surface::ApproxCurveOnSurface;
use occt_geom::geom_api::project_point_on_surface;
use occt_geom::geom_proj_lib;
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;
use occt_geom2d::Geom2dBSplineCurve;

use crate::geom_int::geom_int_adjust_periodic;
use crate::geom_int::types::RLine;

/// `GeomInt_IntSS::BuildPCurves` with explicit UV box (`cxx:1172-1303`).
///
/// Primary path is `GeomProjLib::Curve2d` (`cxx:1191-1199`); the sampling stub
/// previously used here is not OCCT control flow.
pub fn build_pcurves_box(
    first: f64,
    last: f64,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
    tol: &mut f64,
    surface: &dyn Surface,
    curve: &dyn Curve,
) -> Option<Arc<dyn Curve2d>> {
    let _ = (vmin, vmax);
    // `cxx:1183-1186`: null curve2d / null surface leave the handle alone.
    let surf = surface_as_arc(surface)?;
    let c3 = curve_as_arc(curve)?;

    if (last - first) > 2.0e-9 {
        // `cxx:1189-1199`.
        let mut projected = geom_proj_lib::curve_2d_range(&c3, first, last, &surf, tol);
        if projected.is_none() {
            // `cxx:1200-1204`: widen tol and retry without the UV-box overload
            // (five-arg `GeomProjLib::Curve2d` uses the surface's own bounds).
            *tol += CONFUSION;
            projected = geom_proj_lib::curve_2d_with_tolerance(&c3, &surf, tol);
        }
        let mut c2d = projected?;
        // `cxx:1206-1220`: reparametrize BSpline knots onto `[first, last]`.
        if let Some(mut bs) = c2d.bspline_copy2d() {
            if bs.first_parameter() - first > PCONFUSION
                || last - bs.last_parameter() > PCONFUSION
            {
                if let Some((mut knots, _)) = c2d.bspline_distinct_knots_mults() {
                    occt_core::bspl::knots::reparametrize(first, last, &mut knots);
                    let _ = bs.set_knots(&knots);
                    c2d = Arc::new(bs);
                }
            }
        }
        // `cxx:1284-1302`: U-periodic recadre.
        if surf.is_u_periodic() {
            recadre_u_periodic_translate(first, last, umin, umax, surf.as_ref(), &mut c2d);
        }
        Some(c2d)
    } else if (last - first) > epsilon_abs(first) {
        // `cxx:1223-1281`: short-range degree-1 segment via end projections.
        short_range_segment(first, last, tol, surf.as_ref(), c3.as_ref())
    } else {
        None
    }
}

fn epsilon_abs(x: f64) -> f64 {
    x.abs() * f64::EPSILON
}

fn short_range_segment(
    first: f64,
    last: f64,
    tol: &mut f64,
    surface: &dyn Surface,
    curve: &dyn Curve,
) -> Option<Arc<dyn Curve2d>> {
    let conf = CONFUSION;
    let p1 = project_point_on_surface(surface, &curve.d0(first), conf)?;
    let p2 = project_point_on_surface(surface, &curve.d0(last), conf)?;
    let a = GpPnt2d::new(p1.u, p1.v);
    let b = GpPnt2d::new(p2.u, p2.v);
    // `cxx:1258`.
    if a.distance(&b) <= RESOLUTION {
        return None;
    }
    // `cxx:1260-1269`: knots `[first, last]`, multiplicity 2.
    let knots = vec![first, first, last, last];
    let c2d = Geom2dBSplineCurve::from_flat(
        vec![a.x(), b.x()],
        vec![a.y(), b.y()],
        None,
        knots,
        1,
        false,
    )
    .ok()?;
    // `cxx:1272-1276`.
    let pmid = curve.d0(0.5 * (first + last));
    let pmidc = GpPnt2d::new(0.5 * (a.x() + b.x()), 0.5 * (a.y() + b.y()));
    let pc = surface.d0(pmidc.x(), pmidc.y());
    *tol = tol.max(pmid.distance(&pc));
    Some(Arc::new(c2d))
}

/// Wrap a borrowed surface as `Arc` for `GeomProjLib` (`Surface::clone_dyn`).
fn surface_as_arc(s: &dyn Surface) -> Option<Arc<dyn Surface>> {
    Some(Arc::from(s.clone_dyn()))
}

fn curve_as_arc(c: &dyn Curve) -> Option<Arc<dyn Curve>> {
    Some(Arc::from(c.clone_dyn()))
}

/// `AdjustUPeriodic` (`GeomInt_IntSS_1.cxx:55-102`).
pub fn adjust_u_periodic_curve2d(s: &dyn Surface, c2d: &mut Arc<dyn Curve2d>) {
    if !s.is_u_periodic() {
        return;
    }
    let (umin, umax) = s.u_range();
    let f = c2d.first_parameter();
    let l = c2d.last_parameter();
    recadre_u_periodic_translate(f, l, umin, umax, s, c2d);
}

/// `cxx:1284-1302` / AdjustUPeriodic body: translate by `du` from
/// `GeomInt::AdjustPeriodic` so the mid-parameter U lands in `[umin, umax]`.
fn recadre_u_periodic_translate(
    first: f64,
    last: f64,
    umin: f64,
    umax: f64,
    surface: &dyn Surface,
    curve2d: &mut Arc<dyn Curve2d>,
) {
    let eps = PCONFUSION;
    let period = {
        let p = surface.u_period();
        if p.is_finite() && p > 0.0 {
            p
        } else {
            let (a, b) = surface.u_range();
            if a.is_finite() && b.is_finite() {
                (b - a).abs()
            } else {
                2.0 * std::f64::consts::PI
            }
        }
    };
    let tm = 0.5 * (first + last);
    let pm = curve2d.d0(tm);
    let u0 = pm.x();
    let (_u0x, du) = geom_int_adjust_periodic(u0, umin, umax, period, eps);
    if du.abs() > 0.0 {
        // `cxx:1300-1301`: `gp_Vec2d T1(du, 0.); theCurve2d->Translate(T1);`
        let mut t = GpTrsf2d::identity();
        t.set_translation_vec(&GpVec2d::new(du, 0.0));
        *curve2d = Arc::from(curve2d.transformed(&t));
    }
}

/// `GeomInt_IntSS::BuildPCurves(f, l, Tol, S, C, C2d)` (`cxx:1308-1325`).
pub fn build_pcurves(
    f: f64,
    l: f64,
    tol: &mut f64,
    s: &dyn Surface,
    c: &dyn Curve,
) -> Option<Arc<dyn Curve2d>> {
    let (umin, umax) = s.u_range();
    let (vmin, vmax) = s.v_range();
    build_pcurves_box(f, l, umin, umax, vmin, vmax, tol, s, c)
}

/// Arc-friendly BuildPCurves used by TreatRLine after Approx_CurveOnSurface.
pub fn build_pcurves_arcs(
    f: f64,
    l: f64,
    tol: &mut f64,
    s: &Arc<dyn Surface>,
    c: &Arc<dyn Curve>,
) -> Option<Arc<dyn Curve2d>> {
    let (umin, umax) = s.u_range();
    let (vmin, vmax) = s.v_range();
    if (l - f) > 2.0e-9 {
        let mut projected = geom_proj_lib::curve_2d_range(c, f, l, s, tol);
        if projected.is_none() {
            *tol += CONFUSION;
            projected = geom_proj_lib::curve_2d_with_tolerance(c, s, tol);
        }
        let mut c2d = projected?;
        if let Some(mut bs) = c2d.bspline_copy2d() {
            if bs.first_parameter() - f > PCONFUSION || l - bs.last_parameter() > PCONFUSION {
                if let Some((mut knots, _)) = c2d.bspline_distinct_knots_mults() {
                    occt_core::bspl::knots::reparametrize(f, l, &mut knots);
                    let _ = bs.set_knots(&knots);
                    c2d = Arc::new(bs);
                }
            }
        }
        if s.is_u_periodic() {
            recadre_u_periodic_translate(f, l, umin, umax, s.as_ref(), &mut c2d);
        }
        let _ = (vmin, vmax);
        Some(c2d)
    } else if (l - f) > epsilon_abs(f) {
        short_range_segment(f, l, tol, s.as_ref(), c.as_ref())
    } else {
        None
    }
}

/// `GeomInt_IntSS::TreatRLine` (`cxx:1098-1168`).
///
/// Uses `Approx_CurveOnSurface` for the 3D approximation (`cxx:1145-1155`),
/// then `BuildPCurves` onto the opposite surface (`cxx:1157-1167`).
pub fn treat_rline(
    rl: &RLine,
    hs1: &Arc<dyn Surface>,
    hs2: &Arc<dyn Surface>,
) -> (
    Option<Arc<dyn Curve>>,
    Option<Arc<dyn Curve2d>>,
    Option<Arc<dyn Curve2d>>,
    f64,
) {
    let Some(c_orig) = rl.c2d.clone() else {
        return (None, None, None, 0.0);
    };
    let (gahs, on_s1) = if rl.arc_on_s1 {
        (hs1.clone(), true)
    } else if rl.arc_on_s2 {
        (hs2.clone(), false)
    } else {
        return (None, None, None, 0.0);
    };
    let tf = rl.param_f.max(c_orig.first_parameter());
    let tl = rl.param_l.min(c_orig.last_parameter());
    if is_degenerated(gahs.as_ref(), c_orig.as_ref(), tf, tl) {
        return (None, None, None, 0.0);
    }
    let trimmed: Arc<dyn Curve2d> = Arc::new(Geom2dTrimmedCurve::new(c_orig.clone(), tf, tl));
    let mut c2d1 = if on_s1 { Some(trimmed.clone()) } else { None };
    let mut c2d2 = if on_s1 { None } else { Some(trimmed.clone()) };

    // `cxx:1145-1152`: Approx_CurveOnSurface(anAHC2d, aGAHS, tf, tl, Confusion).
    let mut an_app = ApproxCurveOnSurface::new(
        trimmed,
        gahs.clone(),
        tf,
        tl,
        CONFUSION,
    );
    // `cxx:1148`: Perform(aMaxSeg=1000, aMaxDeg=8, C1, only3d=true, only2d=false).
    let _ = an_app.perform(1000, 8, 1, true, false);
    if !an_app.has_result() {
        return (None, None, None, 0.0);
    }
    let Some(c3_bs) = an_app.curve3d().cloned() else {
        return (None, None, None, 0.0);
    };
    let c3d: Arc<dyn Curve> = Arc::new(c3_bs);
    let mut tol_reached = an_app.max_error3d();
    let mut a_tol = CONFUSION;
    if on_s1 {
        c2d2 = build_pcurves_arcs(tf, tl, &mut a_tol, hs2, &c3d);
    } else {
        c2d1 = build_pcurves_arcs(tf, tl, &mut a_tol, hs1, &c3d);
    }
    tol_reached = tol_reached.max(a_tol);
    (Some(c3d), c2d1, c2d2, tol_reached)
}

/// `isDegenerated` (`GeomInt_IntSS_1.cxx:149-175`).
fn is_degenerated(s: &dyn Surface, c: &dyn Curve2d, tf: f64, tl: f64) -> bool {
    let p0 = c.d0(tf);
    let p1 = c.d0(tl);
    let a = s.d0(p0.x(), p0.y());
    let b = s.d0(p1.x(), p1.y());
    if a.square_distance(&b) > occt_core::precision::SQUARE_CONFUSION {
        return false;
    }
    let pm = c.d0(0.5 * (tf + tl));
    let m = s.d0(pm.x(), pm.y());
    a.square_distance(&m) <= occt_core::precision::SQUARE_CONFUSION
}

/// `GeomInt_IntSS::TrimILineOnSurfBoundaries` (`cxx:1333-1448` core).
pub fn trim_iline_on_surf_boundaries(
    c2d1: Option<&dyn Curve2d>,
    c2d2: Option<&dyn Curve2d>,
    bound1: &BndBox2d,
    bound2: &BndBox2d,
    array: &mut Vec<f64>,
) {
    let Some((u1f, v1f, u1l, v1l)) = bound1.get() else {
        return;
    };
    let Some((u2f, v2f, u2l, v2l)) = bound2.get() else {
        return;
    };
    let an_int_tol = 10.0 * CONFUSION;
    let b1 = bounds_as_segments(u1f, v1f, u1l, v1l);
    let b2 = bounds_as_segments(u2f, v2f, u2l, v2l);
    intersect_curve_and_boundary(c2d1, &b1, an_int_tol, array);
    intersect_curve_and_boundary(c2d2, &b2, an_int_tol, array);
    array.sort_by(|a, b| a.total_cmp(b));
}

fn bounds_as_segments(uf: f64, vf: f64, ul: f64, vl: f64) -> Vec<(GpPnt2d, GpPnt2d)> {
    let mut out = Vec::new();
    let dy = vl - vf;
    let dx = ul - uf;
    if dy.abs() > f64::MIN_POSITIVE {
        if !Precision::is_infinite(uf) {
            out.push((GpPnt2d::new(uf, vf), GpPnt2d::new(uf, vl)));
        }
        if !Precision::is_infinite(ul) {
            out.push((GpPnt2d::new(ul, vf), GpPnt2d::new(ul, vl)));
        }
    }
    if dx.abs() > f64::MIN_POSITIVE {
        if !Precision::is_infinite(vf) {
            out.push((GpPnt2d::new(uf, vf), GpPnt2d::new(ul, vf)));
        }
        if !Precision::is_infinite(vl) {
            out.push((GpPnt2d::new(uf, vl), GpPnt2d::new(ul, vl)));
        }
    }
    out
}

fn intersect_curve_and_boundary(
    c: Option<&dyn Curve2d>,
    bounds: &[(GpPnt2d, GpPnt2d)],
    tol: f64,
    out: &mut Vec<f64>,
) {
    let Some(c) = c else {
        return;
    };
    let f = c.first_parameter();
    let l = c.last_parameter();
    if !f.is_finite() || !l.is_finite() {
        return;
    }
    let n = 48;
    for i in 0..n {
        let t0 = f + (l - f) * (i as f64 / n as f64);
        let t1 = f + (l - f) * ((i + 1) as f64 / n as f64);
        let p0 = c.d0(t0);
        let p1 = c.d0(t1);
        for &(q0, q1) in bounds {
            if let Some(t) = seg_seg_param(p0, p1, q0, q1, t0, t1, tol) {
                out.push(t);
            }
        }
    }
}

fn seg_seg_param(
    a0: GpPnt2d,
    a1: GpPnt2d,
    b0: GpPnt2d,
    b1: GpPnt2d,
    t0: f64,
    t1: f64,
    _tol: f64,
) -> Option<f64> {
    let dxa = a1.x() - a0.x();
    let dya = a1.y() - a0.y();
    let dxb = b1.x() - b0.x();
    let dyb = b1.y() - b0.y();
    let den = dxa * dyb - dya * dxb;
    if den.abs() < 1e-30 {
        return None;
    }
    let dx = b0.x() - a0.x();
    let dy = b0.y() - a0.y();
    let s = (dx * dyb - dy * dxb) / den;
    let u = (dx * dya - dy * dxa) / den;
    if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&u) {
        Some(t0 + s * (t1 - t0))
    } else {
        None
    }
}
