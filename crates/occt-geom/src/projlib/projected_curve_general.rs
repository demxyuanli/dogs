//! `ProjLib_ProjectedCurve::Perform`, `default:` arm — the approximation of a
//! curve on a surface outside the five elementary ones and the two patch
//! types.
//!
//! Source: `ModelingData/TKGeomBase/ProjLib/ProjLib_ProjectedCurve.cxx:539-715`
//! / `ProjLib_ProjectedCurve_v8.cxx:539-715` (OCCT 8.0.0).
//!
//! The arm has three early returns of its own: an unavailable
//! `ComputeTolU`/`ComputeTolV`, an empty `ProjLib_HCompProjectedCurve` result
//! list, and a failed `Approx_CurveOnSurface::Perform`. [`general_approx`]
//! reports them as `None`, which the caller turns into the same bare return
//! (the shared `cxx:717-886` tail is skipped, as in OCCT).
//!
//! Batch 9 Part A also ports:
//! - `cxx:546-612`: surface-of-revolution singularity trim (`AxeOfRevolution` /
//!   `BasisCurve`, `Extrema_ExtPC`, `Adaptor3d_Curve::Trim`) so `IsTrimmed`
//!   can become true.
//! - `cxx:658-712`: the `ExtendC2d` / `GeomLib::SameRange` / `RemoveKnot` tail
//!   that runs when `IsTrimmed` is set.

use std::sync::Arc;

use occt_core::elib::clib::line_parameter;
use occt_core::gp::GpLin;
use occt_core::precision;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;

use crate::approx::curve_on_surface::ApproxCurveOnSurface;
use crate::curve::Curve;
use crate::extrema_pc::extrema_ext_pc_range_done;
use crate::projlib::comp_projected_curve::{CompProjectedCurve, ProjectedCurve2d};
use crate::projlib::projected_curve::{
    compute_tol_u, compute_tol_v, extend_c2d, same_range_to_bspline, Constraint,
};
use crate::surface::Surface;
use crate::trimmed::GeomTrimmedCurveBasis;

/// `ProjLib_ProjectedCurve::Perform`'s `default:` arm (`cxx:539-715`): the
/// 2D B-spline of the normal projection plus the tolerance it implies.
///
/// `curve` may be replaced by a trimmed view when a revolution singularity is
/// detected (`cxx:546-612`). `first_par` / `last_par` are the caller's
/// original curve bounds before that trim (`FirstPar` / `LastPar`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn general_approx(
    surface: &Arc<dyn Surface>,
    curve: &mut Arc<dyn Curve>,
    first_par: f64,
    last_par: f64,
    tolerance: f64,
    max_dist: f64,
    deg_max: i32,
    max_segments: i32,
    bnd_pnt: Constraint,
) -> Option<(Arc<Geom2dBSplineCurve>, f64)> {
    // `cxx:541-612`: revolution singularity trim.
    let mut is_trimmed = [false, false];
    let mut vsingular = [0.0f64, 0.0];
    let mut f = 0.0f64;
    let mut l = 0.0f64;
    let mut dt = 0.0f64;
    const EPS: f64 = 0.01;

    if surface.is_surface_of_revolution() {
        if let (Some(ax), Some(basis)) = (
            surface.revolution_axis(),
            surface.revolution_basis_curve(),
        ) {
            let axis_lin = GpLin::new(ax);
            f = curve.first_parameter();
            l = curve.last_parameter();
            dt = (l - f) * EPS;

            let p = curve.d0(f);
            if axis_lin.distance(&p) < precision::CONFUSION {
                is_trimmed[0] = true;
                f += dt;
                *curve = Arc::new(GeomTrimmedCurveBasis::new(curve.clone(), f, l));
                // `Extrema_ExtPC(P, *BasisCurve, myTolerance)` (`cxx:566-582`).
                let (sols, done) = extrema_ext_pc_range_done(
                    basis.as_ref(),
                    &p,
                    basis.first_parameter(),
                    basis.last_parameter(),
                );
                if done {
                    let mut a_min_dist = f64::MAX;
                    for s in sols {
                        if s.is_min && s.sq_dist < a_min_dist {
                            a_min_dist = s.sq_dist;
                            vsingular[0] = s.u;
                        }
                    }
                } else {
                    vsingular[0] = line_parameter(&axis_lin, &p);
                }
            }

            let p = curve.d0(l);
            if axis_lin.distance(&p) < precision::CONFUSION {
                is_trimmed[1] = true;
                l -= dt;
                *curve = Arc::new(GeomTrimmedCurveBasis::new(curve.clone(), f, l));
                let (sols, done) = extrema_ext_pc_range_done(
                    basis.as_ref(),
                    &p,
                    basis.first_parameter(),
                    basis.last_parameter(),
                );
                if done {
                    let mut a_min_dist = f64::MAX;
                    for s in sols {
                        if s.is_min && s.sq_dist < a_min_dist {
                            a_min_dist = s.sq_dist;
                            vsingular[1] = s.u;
                        }
                    }
                } else {
                    vsingular[1] = line_parameter(&axis_lin, &p);
                }
            }
        }
    }

    // `cxx:614-624`: the 2D tolerances and their diagonal.
    let tol_u = compute_tol_u(surface.as_ref(), tolerance);
    let tol_v = compute_tol_v(surface.as_ref(), tolerance);
    let a_tol_u = tol_u.max(precision::CONFUSION);
    let a_tol_v = tol_v.max(precision::CONFUSION);
    let a_tol2d = (a_tol_u * a_tol_u + a_tol_v * a_tol_v).sqrt();

    // `cxx:618-624`: `ProjLib_HCompProjectedCurve(mySurface, myCurve, aTolU,
    // aTolV, aMaxDist)`.
    let mut a_max_dist = 100.0 * tolerance;
    if max_dist > 0.0 {
        a_max_dist = max_dist;
    }
    let hprojector = CompProjectedCurve::with_tolerances_and_max_dist(
        surface.clone(),
        curve.clone(),
        a_tol_u,
        a_tol_v,
        a_max_dist,
    );

    // `cxx:630-638`: within `ProjLib` the projection must be one single
    // curve, so part 1 is what gets approximated.
    if hprojector.nb_curves() <= 0 {
        return None;
    }
    let (udeb, ufin) = hprojector.bounds(1)?;

    // `cxx:640-656`: `Only3d = false`, `Only2d = true`, `C1` (`C0` for
    // `AppParCurves_PassPoint`), degree 14 and 16 segments unless overridden.
    let continuity_c0 = bnd_pnt == Constraint::PassPoint;
    let continuity = if continuity_c0 { 0 } else { 2 };
    let max_degree = if deg_max > 0 { deg_max } else { 14 };
    let max_seg = if max_segments > 0 { max_segments } else { 16 };

    // `cxx:658-659`: `Approx_CurveOnSurface(HProjector, mySurface, Udeb, Ufin,
    // myTolerance)` — note the *untrimmed* surface, the widened window lives
    // inside the projection adaptor.
    let hpc = Arc::new(ProjectedCurve2d::new(hprojector));
    let mut appr = ApproxCurveOnSurface::new(hpc, surface.clone(), udeb, ufin, tolerance);
    if appr
        .perform(max_seg, max_degree, continuity, false, true)
        .is_err()
    {
        // `Approx_CurveOnSurface::Perform` raises
        // `Standard_ConstructionError` for `Only3d && Only2d` (`cxx:367-370`)
        // and lets the `AdvApprox` exceptions through; OCCT then leaves
        // `myResult` undone.
        return None;
    }

    // `cxx:661-668`: `myTolerance *= sqrt(errU^2 + errV^2) / aTol2d`.
    let a_res_ref = appr.curve2d()?;
    let err_u = appr.max_error2du();
    let err_v = appr.max_error2dv();
    let a_new_tol2d = (err_u * err_u + err_v * err_v).sqrt();
    let new_tolerance = tolerance * a_new_tol2d / a_tol2d;
    let mut a_res = a_res_ref.clone();

    // `cxx:669-708`: ExtendC2d / SameRange / RemoveKnot for revolution trim.
    if is_trimmed[0] || is_trimmed[1] {
        let (u1, u2) = surface.u_range();
        let (v1, v2) = surface.v_range();

        if is_trimmed[0] {
            extend_c2d(&mut a_res, f, -dt, u1, u2, vsingular[0], v2, 0, 3);
        }
        if is_trimmed[1] {
            extend_c2d(&mut a_res, l, dt, u1, u2, v1, vsingular[1], 1, 4);
        }
        a_res = same_range_to_bspline(a_res, first_par, last_par);
        if continuity_c0 {
            // `cxx:697-707`: try to smooth C0 to C1 via RemoveKnot.
            let a_deg = a_res.degree() as i32;
            let a_smooth_tol = precision::CONFUSION.max(a_new_tol2d);
            let mut ok = true;
            let mut ij = 2i32;
            while (ij as usize) < a_res.nb_knots() {
                let removed = a_res
                    .remove_knot(ij, a_deg - 1, a_smooth_tol)
                    .unwrap_or(false);
                ok = ok && removed;
                ij += 1;
            }
            let _ = ok;
        }
    }

    Some((Arc::new(a_res), new_tolerance))
}
