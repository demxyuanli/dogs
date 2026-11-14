//! `ProjectUsingInitialCurve2d` + `Concat`
//! (`ProjLib_ComputeApproxOnPolarSurface.cxx:626-702`, `:1800-2298`).
//!
//! Bilinear 2x2 degree-1 pole shortcut: `cxx:1881-2138`.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::elib::slib;
use occt_core::gp::{GpPnt, GpPnt2d, GpVec};
use occt_core::kernel::geomabs::{CurveType, SurfaceType};
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::curve::Curve2d;

use crate::app_par_curves::constraint::Constraint;
use crate::approx::fit_and_divide::FitAndDivide2d;
use crate::approx_same_parameter::{u_resolution, v_resolution};
use crate::curve::Curve;
use crate::extrema_surf::GenLocateExtPs;
use crate::projlib::projected_curve::{curve_type, surface_type, Constraint as ProjConstraint};
use crate::surface::Surface;
use crate::GeomBezierSurface;

use super::bspline2d::{elevate_bezier_poles, from_poles_knots_mults};
use super::function::PolarFunction;
use super::periodicity::compute_periodicity;
use super::ComputeApproxOnPolarSurface;

/// Corners of a degree-1 2x2 BSpline (`cxx:1881-1889`) or Bezier
/// (`cxx:2009-2017`) surface. Bezier uses `Geom_BezierSurface::MaxDegree()`
/// which is the static library max (25), matching OCCT's dead check.
fn bilinear_2x2_corners(
    surf: &dyn Surface,
    s_type: SurfaceType,
) -> Option<(GpPnt, GpPnt, GpPnt, GpPnt)> {
    match s_type {
        SurfaceType::BSplineSurface => {
            // `BSS->MaxDegree() == 1` is `max(UDegree, VDegree)` (`cxx:1884`).
            if surf.u_degree().max(surf.v_degree()) != 1 {
                return None;
            }
            if surf.nb_u_poles() != 2 || surf.nb_v_poles() != 2 {
                return None;
            }
            let poles = surf.bspline_surface_poles()?;
            if poles.len() < 2 || poles[0].len() < 2 || poles[1].len() < 2 {
                return None;
            }
            Some((poles[0][0], poles[0][1], poles[1][0], poles[1][1]))
        }
        SurfaceType::BezierSurface => {
            // `BS->MaxDegree() == 1` (`cxx:2012`): static max degree, not U/V.
            if GeomBezierSurface::max_degree() != 1 {
                return None;
            }
            if surf.nb_u_poles() != 2 || surf.nb_v_poles() != 2 {
                return None;
            }
            let (poles, n_u, n_v) = surf.bezier_control_grid()?;
            if n_u != 2 || n_v != 2 || poles.len() < 4 {
                return None;
            }
            Some((poles[0], poles[1], poles[2], poles[3]))
        }
        _ => None,
    }
}

/// `Concat` (`cxx:626-702`).
pub(super) fn concat(
    c1: &Geom2dBSplineCurve,
    c2: &Geom2dBSplineCurve,
    u_jump: f64,
    v_jump: f64,
) -> Option<Geom2dBSplineCurve> {
    let mut a = c1.clone();
    let mut b = c2.clone();
    let deg1 = a.degree();
    let deg2 = b.degree();
    let deg = deg1.max(deg2);
    if deg1 < deg2 {
        a.increase_degree(deg2).ok()?;
    } else if deg2 < deg1 {
        b.increase_degree(deg1).ok()?;
    }
    let (k1, m1) = a.distinct_knots_and_mults();
    let (k2, m2) = b.distinct_knots_and_mults();
    let np1 = a.nb_poles();
    let np2 = b.nb_poles();
    let nk = k1.len() + k2.len() - 1;
    let np = np1 + np2 - 1;
    let mut knots = Vec::with_capacity(nk);
    let mut mults = Vec::with_capacity(nk);
    for i in 0..k1.len() {
        knots.push(k1[i]);
        mults.push(m1[i]);
    }
    *mults.last_mut()? = deg as i32;
    for i in 1..k2.len() {
        knots.push(k2[i]);
        mults.push(m2[i]);
    }
    let mut poles = Vec::with_capacity(np);
    for i in 1..=np1 {
        poles.push(a.pole(i)?);
    }
    for i in 2..=np2 {
        let p = b.pole(i)?;
        poles.push(GpPnt2d::new(p.x() + u_jump, p.y() + v_jump));
    }
    from_poles_knots_mults(&poles, None, &knots, &mults, deg, false)
}

impl ComputeApproxOnPolarSurface {
    /// `ProjectUsingInitialCurve2d` (`cxx:1800-2298`).
    pub fn project_using_initial_curve2d(
        &mut self,
        curve: &dyn Curve,
        surf: &dyn Surface,
        init: &dyn Curve2d,
    ) -> Option<Arc<Geom2dBSplineCurve>> {
        let tol3d = self.tolerance;
        let mut dist_tol3d = 100.0 * tol3d;
        if self.max_dist > 0.0 {
            dist_tol3d = self.max_dist;
        }
        let dist_tol3d2 = dist_tol3d * dist_tol3d;
        let tol_u = u_resolution(surf, tol3d);
        let tol_v = v_resolution(surf, tol3d);
        let tol2d = (tol_u * tol_u + tol_v * tol_v)
            .sqrt()
            .max(PCONFUSION);

        let s_type = surface_type(surf);
        let c_type = curve_type(curve);

        if s_type == SurfaceType::Plane {
            if let Some(res) = self.project_on_plane(curve, surf, c_type) {
                return Some(res);
            }
        }
        // Bilinear 2x2 degree-1 BSpline/Bezier shortcut (`cxx:1881-2138`).
        // On miss, control falls through to FitAndDivide2d below.
        if let Some(res) = self.project_bilinear_poles(
            curve,
            surf,
            s_type,
            c_type,
            tol3d,
            dist_tol3d2,
            tol_u,
            tol_v,
        ) {
            return Some(res);
        }

        let f = PolarFunction::new(curve, surf, init, tol3d);
        let mut deg1 = 2;
        let mut deg2 = 8;
        if self.deg_min > 0 {
            deg1 = self.deg_min;
        }
        if self.deg_max > 0 {
            deg2 = self.deg_max;
        }
        let mut a_max_segments = 1000;
        if self.max_segments > 0 {
            a_max_segments = self.max_segments;
        }
        let mut a_first_c = Constraint::TangencyPoint;
        let mut a_last_c = Constraint::TangencyPoint;
        if self.bnd_pnt != ProjConstraint::TangencyPoint {
            let mapped = match self.bnd_pnt {
                ProjConstraint::NoConstraint => Constraint::NoConstraint,
                ProjConstraint::PassPoint => Constraint::PassPoint,
                ProjConstraint::TangencyPoint => Constraint::TangencyPoint,
            };
            a_first_c = mapped;
            a_last_c = mapped;
        }
        if self.dist > 10.0 * tol3d {
            a_first_c = Constraint::PassPoint;
            a_last_c = Constraint::PassPoint;
        }

        let mut fit = FitAndDivide2d::from_settings(
            deg1,
            deg2,
            tol3d,
            tol2d,
            true,
            a_first_c,
            a_last_c,
        );
        fit.set_max_segments(a_max_segments);
        if init.is_line() {
            fit.set_inv_order(false);
        }
        fit.perform(&f);

        let an_old_tol2d = tol2d;
        let mut a_new_tol2d = 0.0f64;
        if !fit.is_all_approximated() {
            return None;
        }
        let nb_curves = fit.nb_multi_curves() as i32;
        let mut max_deg = 0usize;
        for j in 1..=nb_curves {
            let deg = fit.value(j).degree();
            max_deg = max_deg.max(deg);
            let (_, t2) = fit.error(j);
            a_new_tol2d = a_new_tol2d.max(t2);
        }
        self.tol_reached = self
            .tol_reached
            .max(self.tolerance * (a_new_tol2d / an_old_tol2d));

        let nb_poles = max_deg * nb_curves as usize + 1;
        let mut poles = vec![GpPnt2d::new(0.0, 0.0); nb_poles];
        let mut knots = vec![0.0f64; (nb_curves + 1) as usize];
        let mut compt = 0usize;
        for i in 1..=nb_curves {
            let (k0, k1) = fit.parameters(i);
            knots[(i - 1) as usize] = k0;
            knots[i as usize] = k1;
            let mc = fit.value(i);
            let poles2d = mc.curve2d(1);
            let elevated = if max_deg > mc.degree() {
                elevate_bezier_poles(&poles2d, max_deg)
            } else {
                poles2d
            };
            for p in &elevated {
                poles[compt] = *p;
                compt += 1;
            }
            compt -= 1;
        }
        let nb_knots = (nb_curves + 1) as usize;
        let mut mults = vec![max_deg as i32; nb_knots];
        mults[0] = max_deg as i32 + 1;
        mults[nb_knots - 1] = max_deg as i32 + 1;
        self.proj_is_done = true;
        let mut dummy = from_poles_knots_mults(&poles, None, &knots, &mults, max_deg, false)?;

        let mut a_smooth_tol = CONFUSION.max(a_new_tol2d);
        if self.bnd_pnt == ProjConstraint::PassPoint {
            a_smooth_tol *= 10.0;
        }
        let mut ok = true;
        for ij in 2..nb_knots as i32 {
            ok = ok && dummy.remove_knot(ij, max_deg as i32 - 1, a_smooth_tol).unwrap_or(false);
        }
        let _ = ok;
        Some(Arc::new(dummy))
    }

    /// Degree-1 / 2x2 BSpline or Bezier surface pole-projection shortcut
    /// (`cxx:1881-2138`). Uses `GenLocateExtPS` per curve pole; returns
    /// `None` so the caller falls through to `FitAndDivide2d` when the
    /// patch is not bilinear or a pole fails the distance gate.
    fn project_bilinear_poles(
        &mut self,
        curve: &dyn Curve,
        surf: &dyn Surface,
        s_type: SurfaceType,
        c_type: CurveType,
        tol3d: f64,
        dist_tol3d2: f64,
        tol_u: f64,
        tol_v: f64,
    ) -> Option<Arc<Geom2dBSplineCurve>> {
        let (p11, p12, p21, p22) = bilinear_2x2_corners(surf, s_type)?;
        let v1 = GpVec::from_pnts(&p11, &p12);
        let v2 = GpVec::from_pnts(&p21, &p22);
        let ang_tol = tol3d / (p11.distance(&p12) * 180.0 / PI);
        if !v1.is_equal_tol(&v2, tol3d, ang_tol) {
            return None;
        }

        if c_type == CurveType::BSplineCurve {
            return self.project_bspline_poles_on_bilinear(
                curve,
                surf,
                &p11,
                &p22,
                tol3d,
                dist_tol3d2,
                tol_u,
                tol_v,
            );
        }
        if c_type == CurveType::BezierCurve {
            // `cxx:1948-2004` / `:2078-2134`: OCCT clears `myProjIsDone` after
            // every successful pole, so the final `if (myProjIsDone)` never
            // returns here; fall through to FitAndDivide2d.
            return self.project_bezier_poles_on_bilinear(
                curve,
                surf,
                tol3d,
                dist_tol3d2,
                tol_u,
                tol_v,
            );
        }
        None
    }

    /// BSpline curve poles onto a bilinear patch (`cxx:1896-1946`, `:2026-2076`).
    fn project_bspline_poles_on_bilinear(
        &mut self,
        curve: &dyn Curve,
        surf: &dyn Surface,
        p11: &GpPnt,
        p22: &GpPnt,
        tol3d: f64,
        dist_tol3d2: f64,
        tol_u: f64,
        tol_v: f64,
    ) -> Option<Arc<Geom2dBSplineCurve>> {
        self.tol_reached = tol3d;
        let bs = curve.as_bspline_curve()?;
        let mut poles2d = vec![GpPnt2d::new(0.0, 0.0); bs.nb_poles()];
        // Seed is the XYZ midpoint of opposite corners used as (U0,V0)
        // (`cxx:1907`, `:2037`) — same for BSpline and Bezier surface arms.
        let u0 = (p11.x() + p22.x()) / 2.0;
        let v0 = (p11.y() + p22.y()) / 2.0;
        for (i, pole) in bs.poles.iter().enumerate() {
            self.proj_is_done = false;
            let mut extrloc = GenLocateExtPs::new(surf, tol_u, tol_v);
            extrloc.perform_default(pole, u0, v0);
            if !extrloc.is_done() {
                break;
            }
            let sq = extrloc.square_distance().unwrap_or(f64::MAX);
            if sq < dist_tol3d2 {
                let (u, v) = extrloc.point()?.parameter();
                poles2d[i] = GpPnt2d::new(u, v);
                self.proj_is_done = true;
            } else {
                break;
            }
            if !self.proj_is_done {
                break;
            }
        }
        if !self.proj_is_done {
            return None;
        }
        let (knots, mults) = bs.distinct_knots_and_mults();
        from_poles_knots_mults(
            &poles2d,
            bs.weights.clone(),
            &knots,
            &mults,
            bs.degree,
            bs.periodic(),
        )
        .map(Arc::new)
    }

    /// Bezier curve poles onto a bilinear patch (`cxx:1948-2004`, `:2078-2134`).
    ///
    /// Mirrors OCCT's post-success `myProjIsDone = false` flip so this arm
    /// never returns a curve; the caller falls through to FitAndDivide2d.
    fn project_bezier_poles_on_bilinear(
        &mut self,
        curve: &dyn Curve,
        surf: &dyn Surface,
        tol3d: f64,
        dist_tol3d2: f64,
        tol_u: f64,
        tol_v: f64,
    ) -> Option<Arc<Geom2dBSplineCurve>> {
        self.tol_reached = tol3d;
        let poles3d = curve.bezier_poles()?;
        let mut poles2d = vec![GpPnt2d::new(0.0, 0.0); poles3d.len()];
        for (i, pole) in poles3d.iter().enumerate() {
            let mut extrloc = GenLocateExtPs::new(surf, tol_u, tol_v);
            extrloc.perform_default(pole, 0.5, 0.5);
            if !extrloc.is_done() {
                break;
            }
            let sq = extrloc.square_distance().unwrap_or(f64::MAX);
            if sq < dist_tol3d2 {
                let (u, v) = extrloc.point()?.parameter();
                poles2d[i] = GpPnt2d::new(u, v);
                self.proj_is_done = true;
            } else {
                break;
            }
            // `cxx:1978-1985` / `:2108-2115`.
            if self.proj_is_done {
                self.proj_is_done = false;
            } else {
                break;
            }
        }
        if !self.proj_is_done {
            return None;
        }
        // Unreachable under the OCCT flip above; kept for cxx structure.
        let deg = poles2d.len() - 1;
        let knots = [0.0, 1.0];
        let mults = [poles2d.len() as i32, poles2d.len() as i32];
        from_poles_knots_mults(
            &poles2d,
            curve.bezier_weights().map(|w| w.to_vec()),
            &knots,
            &mults,
            deg,
            false,
        )
        .map(Arc::new)
    }

    fn project_on_plane(
        &mut self,
        curve: &dyn Curve,
        surf: &dyn Surface,
        c_type: CurveType,
    ) -> Option<Arc<Geom2dBSplineCurve>> {
        let pln = surf.gp_pln()?;
        if c_type == CurveType::BSplineCurve {
            self.tol_reached = CONFUSION;
            let bs = curve.as_bspline_curve()?;
            let poles2d: Vec<GpPnt2d> = bs
                .poles
                .iter()
                .map(|p| {
                    let (s, t) = slib::plane_parameters(&pln.pos, p);
                    GpPnt2d::new(s, t)
                })
                .collect();
            let (knots, mults) = bs.distinct_knots_and_mults();
            return from_poles_knots_mults(
                &poles2d,
                bs.weights.clone(),
                &knots,
                &mults,
                bs.degree,
                bs.periodic(),
            )
            .map(Arc::new);
        }
        if c_type == CurveType::BezierCurve {
            self.tol_reached = CONFUSION;
            let poles3d = curve.bezier_poles()?;
            let poles2d: Vec<GpPnt2d> = poles3d
                .iter()
                .map(|p| {
                    let (s, t) = slib::plane_parameters(&pln.pos, p);
                    GpPnt2d::new(s, t)
                })
                .collect();
            let deg = poles2d.len() - 1;
            let knots = [0.0, 1.0];
            let mults = [poles2d.len() as i32, poles2d.len() as i32];
            return from_poles_knots_mults(
                &poles2d,
                curve.bezier_weights().map(|w| w.to_vec()),
                &knots,
                &mults,
                deg,
                false,
            )
            .map(Arc::new);
        }
        None
    }

    /// Concatenate C0 sections after period-jump correction (`cxx:920-950`).
    pub(super) fn concat_sections(
        &self,
        sections: Vec<Arc<Geom2dBSplineCurve>>,
        surf: &dyn Surface,
    ) -> Option<Arc<Geom2dBSplineCurve>> {
        let (an_u_period, an_v_period) = compute_periodicity(surf);
        let mut cur = (**sections.first()?).clone();
        for bs in sections.into_iter().skip(1) {
            let a_c1_end = cur.pole(cur.nb_poles())?;
            let a_c2_beg = bs.pole(1)?;
            let mut an_u_jump = 0.0;
            let mut an_v_jump = 0.0;
            if an_u_period > 0.0 && (a_c1_end.x() - a_c2_beg.x()).abs() > an_u_period / 2.01 {
                let mult = if a_c2_beg.x() < a_c1_end.x() {
                    1.0
                } else {
                    -1.0
                };
                an_u_jump = an_u_period * mult;
            }
            if an_v_period.abs() > PCONFUSION
                && (a_c1_end.y() - a_c2_beg.y()).abs() > an_v_period / 2.01
            {
                let mult = if a_c2_beg.y() < a_c1_end.y() {
                    1.0
                } else {
                    -1.0
                };
                an_v_jump = an_v_period * mult;
            }
            cur = concat(&cur, bs.as_ref(), an_u_jump, an_v_jump)?;
        }
        Some(Arc::new(cur))
    }
}

