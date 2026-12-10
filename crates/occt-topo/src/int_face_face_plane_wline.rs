//! Plane arm of walking `MakeCurve` (`IntTools_FaceFace.cxx:1427-1630`).
//!
//! When one surface is a plane the approximator runs in 2d (`approx_xyz` false).
//! The 3d curve is `ElSLib::Value` of those UV poles on the plane, not the
//! multi-curve's 3d poles. `IsCurveValid` (`cxx:2308`) rejects a self-intersecting
//! pcurve and restarts approximation. The second-surface-is-plane arm also runs
//! `CheckPCurve` and, on failure, falls back to `GeomInt_IntSS::MakeBSpline`.

use std::sync::Arc;

use occt_core::elib::slib::plane_value;
use occt_core::gp::{GpPln, GpPnt, GpPnt2d};
use occt_core::intres2d::IntRes2dDomain;
use occt_geom::geom_lib_check_bspline::{Check2dBSplineCurve, CheckBSplineCurve};
use occt_geom::{Curve, GeomBSplineCurve, Surface};
use occt_geom2d::curve::Curve2d;
use occt_geom2d::geom2d_int::Geom2dIntGInter;
use occt_geom2d::Geom2dBSplineCurve;

use crate::brep_surface::SurfaceKind;
use crate::geom_int::MultiBSpCurve;
use crate::int_tools_full::IntToolsContext;
use crate::intpatch::plane_from_surface;
use crate::inttools_data::CurveKind;
use crate::shape::Face;

use super::make_curve::face_pcurve_check;
use super::{curve_range, FaceFaceCurve};

const TOL_CHECK: f64 = 1.0e-7;
const TOL_ANG_CHECK: f64 = 1.0e-6;
const TOL_INT: f64 = 1.0e-10;

pub(crate) enum PlaneWlineBuild {
    Curve(FaceFaceCurve),
    Reapprox,
    /// `typs2 == Plane` and `CheckPCurve` failed (`cxx:1595`). The caller
    /// tries the unapproximated walking spline and keeps this curve when
    /// that one is also outside the face.
    PCurvesOut(FaceFaceCurve),
}

/// `IsCurveValid` (`IntTools_FaceFace.cxx:2308-2352`).
pub(crate) fn is_curve_valid(pc: &dyn Curve2d) -> bool {
    // `cxx:2325`: `if (!thePCurve->IsClosed() && !thePCurve->IsPeriodic())` --
    // `IsClosed` is per-class (`Geom2d_Circle`/`Ellipse` answer true,
    // `Geom2d_BSplineCurve` answers `myClosed`, ...), not a BSpline-only test.
    if pc.is_closed() || pc.is_periodic() {
        return true;
    }
    let mut pf = pc.first_parameter();
    let mut pl = pc.last_parameter();
    let pntf = pc.value(pf);
    let pntl = pc.value(pl);
    // `Geom2dAdaptor_Curve` of a non-periodic curve (`cxx:2330-2339`).
    let af = pc.first_parameter();
    let al = pc.last_parameter();
    if af > pf {
        pf = af;
    }
    if al < pl {
        pl = al;
    }
    let domain = IntRes2dDomain::bounded(&pntf, pf, TOL_INT, &pntl, pl, TOL_INT);
    let mut pci = Geom2dIntGInter::new();
    pci.perform_curve(pc, &domain, TOL_INT, TOL_INT);
    if pci.is_done() && pci.nb_points() > 0 {
        return false;
    }
    true
}

pub(crate) fn build_plane_wline_curve(
    mbspc: &MultiBSpCurve,
    typs1: SurfaceKind,
    typs2: SurfaceKind,
    sa: &dyn Surface,
    sb: &dyn Surface,
    approx1: bool,
    approx2: bool,
    fa: &Face,
    fb: &Face,
    reject_surface: bool,
    re_approx: bool,
    tol_c: f64,
    ctx: &IntToolsContext,
) -> Option<PlaneWlineBuild> {
    if typs1 == SurfaceKind::Plane {
        let pl = plane_from_surface(sa)?;
        let curve = lift_on_plane(&mbspc.poles2d_s1, mbspc, &pl)?;
        let mut pcurve1 = None;
        let mut pcurve2 = None;
        if approx1 {
            let pc = pcurve_of(&mbspc.poles2d_s1, mbspc)?;
            if !reject_surface && !re_approx && !is_curve_valid(pc.as_ref()) {
                return Some(PlaneWlineBuild::Reapprox);
            }
            pcurve1 = Some(pc);
        }
        if approx2 {
            let pc = pcurve_of(&mbspc.poles2d_s2, mbspc)?;
            if !reject_surface && !re_approx && !is_curve_valid(pc.as_ref()) {
                return Some(PlaneWlineBuild::Reapprox);
            }
            pcurve2 = Some(pc);
        }
        return Some(PlaneWlineBuild::Curve(pack(curve, pcurve1, pcurve2, tol_c)));
    }
    if typs2 != SurfaceKind::Plane {
        return None;
    }
    let pl = plane_from_surface(sb)?;
    let curve = lift_on_plane(&mbspc.poles2d_s2, mbspc, &pl)?;
    let mut pcurve1 = None;
    let mut pcurve2 = None;
    let mut pcurves_ok = true;
    if approx2 {
        let pc = pcurve_of(&mbspc.poles2d_s2, mbspc)?;
        if !reject_surface && !re_approx && !is_curve_valid(pc.as_ref()) {
            return Some(PlaneWlineBuild::Reapprox);
        }
        pcurves_ok = face_pcurve_check(pc.as_ref(), fb, ctx);
        pcurve2 = Some(pc);
    }
    if approx1 {
        let pc = pcurve_of(&mbspc.poles2d_s1, mbspc)?;
        if !reject_surface && !re_approx && !is_curve_valid(pc.as_ref()) {
            return Some(PlaneWlineBuild::Reapprox);
        }
        pcurves_ok = pcurves_ok && face_pcurve_check(pc.as_ref(), fa, ctx);
        pcurve1 = Some(pc);
    }
    let built = pack(curve, pcurve1, pcurve2, tol_c);
    if pcurves_ok {
        Some(PlaneWlineBuild::Curve(built))
    } else {
        Some(PlaneWlineBuild::PCurvesOut(built))
    }
}

fn lift_on_plane(uv: &[GpPnt2d], mbspc: &MultiBSpCurve, pl: &GpPln) -> Option<GeomBSplineCurve> {
    if uv.len() < 2 || mbspc.knots.is_empty() || mbspc.mults.is_empty() {
        return None;
    }
    let poles: Vec<GpPnt> = uv.iter().map(|p| plane_value(pl, p.x(), p.y())).collect();
    let degree = mbspc.degree.max(1) as usize;
    let mut bs = GeomBSplineCurve::from_poles_knots_mults(
        poles,
        mbspc.knots.clone(),
        mbspc.mults.clone(),
        degree,
    )
    .ok()?;
    let mut chk = CheckBSplineCurve::new(&bs, TOL_CHECK, TOL_ANG_CHECK);
    chk.fix_tangent(&mut bs, true, true);
    Some(bs)
}

fn pcurve_of(pts: &[GpPnt2d], mbspc: &MultiBSpCurve) -> Option<Arc<dyn Curve2d>> {
    if pts.len() < 2 || mbspc.knots.is_empty() || mbspc.mults.is_empty() {
        return None;
    }
    let degree = mbspc.degree.max(1) as usize;
    let flat = occt_core::bspl::banded_interp::knot_sequence(&mbspc.knots, &mbspc.mults, degree as i32);
    let xs: Vec<f64> = pts.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = pts.iter().map(|p| p.y()).collect();
    let mut bs = Geom2dBSplineCurve::new(xs, ys, flat, degree).ok()?;
    let mut chk = Check2dBSplineCurve::new(&bs, TOL_CHECK, TOL_ANG_CHECK);
    chk.fix_tangent(&mut bs, true, true);
    Some(Arc::new(bs))
}

fn pack(
    curve: GeomBSplineCurve,
    pcurve1: Option<Arc<dyn Curve2d>>,
    pcurve2: Option<Arc<dyn Curve2d>>,
    tol_c: f64,
) -> FaceFaceCurve {
    let curve: Arc<dyn Curve> = Arc::new(curve);
    let range = curve_range(curve.as_ref());
    FaceFaceCurve {
        kind: CurveKind::BSpline,
        curve,
        range,
        face1_idx: 0,
        face2_idx: 1,
        pcurve1,
        pcurve2,
        tolerance: tol_c,
        tangential_tolerance: 0.0,
    }
}
