//! `BuildInitialCurve2d` (`ProjLib_ComputeApproxOnPolarSurface.cxx:966-1792`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::elib::slib;
use occt_core::gp::{GpDir2d, GpPnt, GpPnt2d, GpTrsf2d, GpVec2d};
use occt_core::kernel::geomabs::SurfaceType;
use occt_core::precision::{PCONFUSION, REAL_SMALL};
use occt_geom2d::curve::Curve2d;

use crate::approx_same_parameter::{u_resolution, v_resolution};
use crate::curve::Curve;
use crate::extrema_surf::{ExtPs, GenLocateExtPs};
use crate::gcpnts::quasi_uniform_abscissa;
use crate::projlib::projected_curve::surface_type;
use crate::surface::Surface;

use super::bspline2d::from_poles_knots_mults;
use super::periodicity::compute_periodicity;
use super::ComputeApproxOnPolarSurface;

impl ComputeApproxOnPolarSurface {
    /// `BuildInitialCurve2d` (`cxx:966-1792`).
    pub fn build_initial_curve2d(
        &mut self,
        curve: &dyn Curve,
        surf: &dyn Surface,
    ) -> Option<Arc<dyn Curve2d>> {
        self.proj_is_done = false;
        let tol3d = self.tolerance;
        let mut tol_u = u_resolution(surf, tol3d);
        let mut tol_v = v_resolution(surf, tol3d);
        let mut dist_tol3d = 100.0 * tol3d;
        if self.max_dist > 0.0 {
            dist_tol3d = self.max_dist;
        }
        let dist_tol3d2 = dist_tol3d * dist_tol3d;
        let (uperiod, vperiod) = compute_periodicity(surf);

        let mut nb = 61usize;
        let params = quasi_uniform_abscissa(curve, nb).ok()?;
        nb = params.len();
        if nb < 2 {
            return None;
        }
        let pts: Vec<GpPnt> = params.iter().map(|&u| curve.d0(u)).collect();
        let mut pts2d = vec![GpPnt2d::new(0.0, 0.0); nb];
        let mut mult = vec![1i32; nb];
        mult[0] = 2;
        mult[nb - 1] = 2;

        let (uinf, usup) = surf.u_range();
        let (vinf, vsup) = surf.v_range();
        let s_type = surface_type(surf);

        if !matches!(
            s_type,
            SurfaceType::BSplineSurface | SurfaceType::BezierSurface | SurfaceType::OffsetSurface
        ) {
            self.build_initial_analytic(s_type, surf, &pts, &mut pts2d)?;
        } else {
            self.build_initial_extrema(
                surf,
                &pts,
                &mut pts2d,
                &mut tol_u,
                &mut tol_v,
                dist_tol3d2,
                uperiod,
                vperiod,
                uinf,
                usup,
                vinf,
                vsup,
            )?;
        }

        if !self.proj_is_done {
            return None;
        }

        let mut bs = from_poles_knots_mults(&pts2d, None, &params, &mult, 1, false)?;
        // Put the curve into parametric range (`cxx:1720-1755`).
        let mid = bs.d0(0.5 * (bs.first_parameter() + bs.last_parameter()));
        let mut test_u = mid.x();
        let mut test_v = mid.y();
        let mut sense = 0.0;
        if uperiod.abs() > PCONFUSION {
            if test_u < uinf - tol_u {
                sense = 1.0;
            } else if test_u > usup + tol_u {
                sense = -1.0;
            }
            while test_u < uinf - tol_u || test_u > usup + tol_u {
                test_u += sense * uperiod;
            }
        }
        if vperiod.abs() > PCONFUSION {
            sense = 0.0;
            if test_v < vinf - tol_v {
                sense = 1.0;
            } else if test_v > vsup + tol_v {
                sense = -1.0;
            }
            while test_v < vinf - tol_v || test_v > vsup + tol_v {
                test_v += sense * vperiod;
            }
        }
        let ox = test_u - mid.x();
        let oy = test_v - mid.y();
        if ox.abs() > REAL_SMALL || oy.abs() > REAL_SMALL {
            let mut trsf = GpTrsf2d::identity();
            trsf.set_translation_vec(&GpVec2d::new(ox, oy));
            bs.transform(&trsf);
        }
        self.bspline = Some(Arc::new(bs.clone()));
        let out: Arc<dyn Curve2d> = Arc::new(bs);
        Some(out)
    }

    fn build_initial_analytic(
        &mut self,
        s_type: SurfaceType,
        surf: &dyn Surface,
        pts: &[GpPnt],
        pts2d: &mut [GpPnt2d],
    ) -> Option<()> {
        let nb = pts.len();
        match s_type {
            SurfaceType::Cylinder => {
                let cy = surf.gp_cylinder()?;
                let (mut s, t) = slib::cylinder_parameters(&cy.pos, &pts[0]);
                pts2d[0] = GpPnt2d::new(s, t);
                let mut usens = 0i32;
                for i in 1..nb {
                    let sloc = s;
                    let (ns, nt) = slib::cylinder_parameters(&cy.pos, &pts[i]);
                    s = ns;
                    if (sloc - s).abs() > PI {
                        if sloc > s {
                            usens += 1;
                        } else {
                            usens -= 1;
                        }
                    }
                    pts2d[i] = GpPnt2d::new(s + usens as f64 * 2.0 * PI, nt);
                }
                self.proj_is_done = true;
                Some(())
            }
            SurfaceType::Cone => {
                let co = surf.gp_cone()?;
                let (mut s, t) = slib::cone_parameters(&co.pos, co.radius, co.semi_angle, &pts[0]);
                pts2d[0] = GpPnt2d::new(s, t);
                let mut usens = 0i32;
                for i in 1..nb {
                    let sloc = s;
                    let (ns, nt) =
                        slib::cone_parameters(&co.pos, co.radius, co.semi_angle, &pts[i]);
                    s = ns;
                    if (sloc - s).abs() > PI {
                        if sloc > s {
                            usens += 1;
                        } else {
                            usens -= 1;
                        }
                    }
                    pts2d[i] = GpPnt2d::new(s + usens as f64 * 2.0 * PI, nt);
                }
                self.proj_is_done = true;
                Some(())
            }
            SurfaceType::Sphere => {
                let sp = surf.gp_sphere()?;
                let (vinf, vsup) = surf.v_range();
                let (mut s, mut t) = slib::sphere_parameters(&sp.pos, &pts[0]);
                pts2d[0] = GpPnt2d::new(s, t);
                let mut usens = 0i32;
                let mut vsens = 0i32;
                let mut vparit = false;
                for i in 1..nb {
                    let (sloc, tloc) = (s, t);
                    let (ns, nt) = slib::sphere_parameters(&sp.pos, &pts[i]);
                    s = ns;
                    t = nt;
                    if 1.6 * PI < (sloc - s).abs() {
                        if sloc > s {
                            usens += 2;
                        } else {
                            usens -= 2;
                        }
                    }
                    if 1.6 * PI > (sloc - s).abs() && (sloc - s).abs() > 0.4 * PI {
                        vparit = !vparit;
                        if sloc > s {
                            usens += 1;
                        } else {
                            usens -= 1;
                        }
                        if (tloc - vsup).abs() < (vsup - vinf) / 5.0 {
                            vsens += 1;
                        } else {
                            vsens -= 1;
                        }
                    }
                    if vparit {
                        pts2d[i] =
                            GpPnt2d::new(s + usens as f64 * PI, (PI - t) * (vsens as f64 - 1.0));
                    } else {
                        pts2d[i] =
                            GpPnt2d::new(s + usens as f64 * PI, t + vsens as f64 * PI);
                    }
                }
                self.proj_is_done = true;
                Some(())
            }
            SurfaceType::Torus => {
                let to = surf.gp_torus()?;
                let (mut s, mut t) =
                    slib::torus_parameters(&to.pos, to.major_radius, to.minor_radius, &pts[0]);
                pts2d[0] = GpPnt2d::new(s, t);
                let mut usens = 0i32;
                let mut vsens = 0i32;
                for i in 1..nb {
                    let (sloc, tloc) = (s, t);
                    let (ns, nt) =
                        slib::torus_parameters(&to.pos, to.major_radius, to.minor_radius, &pts[i]);
                    s = ns;
                    t = nt;
                    if (sloc - s).abs() > PI {
                        if sloc > s {
                            usens += 1;
                        } else {
                            usens -= 1;
                        }
                    }
                    if (tloc - t).abs() > PI {
                        if tloc > t {
                            vsens += 1;
                        } else {
                            vsens -= 1;
                        }
                    }
                    pts2d[i] = GpPnt2d::new(
                        s + usens as f64 * 2.0 * PI,
                        t + vsens as f64 * 2.0 * PI,
                    );
                }
                self.proj_is_done = true;
                Some(())
            }
            _ => panic!(
                "Standard_NoSuchObject: ProjLib_ComputeApproxOnPolarSurface::BuildInitialCurve2d"
            ),
        }
    }

    fn build_initial_extrema(
        &mut self,
        surf: &dyn Surface,
        pts: &[GpPnt],
        pts2d: &mut [GpPnt2d],
        tol_u: &mut f64,
        tol_v: &mut f64,
        dist_tol3d2: f64,
        uperiod: f64,
        vperiod: f64,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
    ) -> Option<()> {
        self.proj_is_done = false;
        let mut dist2_min = 1.0e200;
        self.dist = 0.0;
        let nb = pts.len();
        let pntproj = pts[0];
        let mut a_ext = ExtPs::with_surface(&pntproj, surf, *tol_u, *tol_v);
        let mut a_min_sq = f64::MAX;
        if a_ext.is_done() {
            for i in 1..=a_ext.nb_ext() {
                a_min_sq = a_min_sq.min(a_ext.square_distance(i));
            }
        }
        if a_min_sq > dist_tol3d2 {
            *tol_u = (*tol_u).min(PCONFUSION);
            *tol_v = (*tol_v).min(PCONFUSION);
            let (uf, ul) = surf.u_range();
            let (vf, vl) = surf.v_range();
            a_ext.initialize(surf, uf, ul, vf, vl, *tol_u, *tol_v);
            a_ext.perform(&pntproj);
        }

        if !(a_ext.is_done() && a_ext.nb_ext() >= 1) {
            return Some(());
        }

        let mut sols: Vec<GpPnt2d> = Vec::new();
        let mut good = 1usize;
        let mut are_many_zeros = false;
        for i in 1..=a_ext.nb_ext() {
            let sq = a_ext.square_distance(i);
            if sq < dist_tol3d2 {
                if sq <= 1.0e-18 {
                    let (u, v, _) = a_ext.point(i);
                    let p2d = GpPnt2d::new(u, v);
                    if !sols.iter().any(|s| p2d.square_distance(s) <= 1.0e-18) {
                        sols.push(p2d);
                    }
                }
                if dist2_min > sq {
                    dist2_min = sq;
                    good = i;
                }
            }
        }
        if sols.len() > 1 {
            are_many_zeros = true;
        }

        let mut u = 0.0;
        let mut v = 0.0;
        if dist2_min <= dist_tol3d2 {
            if !are_many_zeros {
                let (uu, vv, _) = a_ext.point(good);
                u = uu;
                v = vv;
                pts2d[0] = GpPnt2d::new(u, v);
                self.proj_is_done = true;
            } else {
                // Many near-zero extrema (`cxx:1268-1396`): pick by forward direction.
                self.pick_among_zeros(
                    surf, pts, pts2d, &a_ext, &sols, good, dist_tol3d2, *tol_u, *tol_v, &mut u,
                    &mut v,
                );
            }
        }

        if !self.proj_is_done {
            return Some(());
        }

        // Walk remaining samples with GenLocateExtPS (`cxx:1398-1715`).
        let mut usens = 0i32;
        let mut vsens = 0i32;
        let mut u0 = u;
        let mut v0 = v;
        self.dist = dist2_min;
        for i in 1..nb {
            if !self.proj_is_done {
                break;
            }
            self.proj_is_done = false;
            let pntproj = pts[i];
            let mut locate = GenLocateExtPs::new(surf, *tol_u, *tol_v);
            locate.perform_default(&pntproj, u0, v0);
            if locate.is_done() {
                if let Some(sq) = locate.square_distance() {
                    if sq < dist_tol3d2 {
                        if sq > self.dist {
                            self.dist = sq;
                        }
                        if let Some(pt) = locate.point() {
                            let (uu, vv) = pt.parameter();
                            u0 = uu;
                            v0 = vv;
                            let u1 = u0 + usens as f64 * uperiod;
                            let v1 = v0 + vsens as f64 * vperiod;
                            pts2d[i] = GpPnt2d::new(u1, v1);
                            self.proj_is_done = true;
                            if i == 1 && (uperiod.abs() > PCONFUSION || vperiod.abs() > PCONFUSION)
                            {
                                let a_p = pts2d[i];
                                refine_first_periodic(&a_p, &mut pts2d[0], uperiod, vperiod);
                            }
                            continue;
                        }
                    } else {
                        // Global ExtPS fallback inside locate-fail distance branch.
                        if self.try_global_period_jump(
                            surf, &pntproj, &mut u0, &mut v0, &mut usens, &mut vsens, uperiod,
                            vperiod, dist_tol3d2, *tol_u, *tol_v, i, pts2d,
                        ) {
                            continue;
                        }
                    }
                }
            }
            // Period-shift / global ExtPS retries (`cxx:1488-1715`).
            if !self.proj_is_done
                && self.retry_period_and_global(
                    surf,
                    &pntproj,
                    &mut u0,
                    &mut v0,
                    &mut usens,
                    &mut vsens,
                    uperiod,
                    vperiod,
                    uinf,
                    usup,
                    vinf,
                    vsup,
                    dist_tol3d2,
                    *tol_u,
                    *tol_v,
                    i,
                    pts2d,
                )
            {
                continue;
            }
            if !self.proj_is_done {
                break;
            }
        }
        Some(())
    }

    fn pick_among_zeros(
        &mut self,
        surf: &dyn Surface,
        pts: &[GpPnt],
        pts2d: &mut [GpPnt2d],
        a_ext: &ExtPs<'_>,
        sols: &[GpPnt2d],
        good: usize,
        dist_tol3d2: f64,
        tol_u: f64,
        tol_v: f64,
        u: &mut f64,
        v: &mut f64,
    ) {
        let nb_sols = sols.len();
        let mut dist2_max: f64 = -1.0e200;
        for i in 0..nb_sols {
            for j in (i + 1)..nb_sols {
                dist2_max = dist2_max.max(sols[i].square_distance(&sols[j]));
            }
        }
        let a_max_t2 = tol_u.max(tol_v).powi(2);
        if dist2_max > a_max_t2 {
            let nb = pts.len();
            let mut t_pp = 0usize;
            let mut uu = 0.0;
            let mut vv = 0.0;
            for i in 1..=5 {
                let i_t = 1 + (nb - 1) / 5 * i;
                if i_t >= nb {
                    break;
                }
                let pntproj = pts[i_t];
                let tps = ExtPs::with_surface(&pntproj, surf, tol_u, tol_v);
                let mut dmin = 1.0e200;
                let mut nb_ok = 0;
                let mut ind = 0usize;
                if tps.is_done() && tps.nb_ext() >= 1 {
                    for j in 1..=tps.nb_ext() {
                        let sq = tps.square_distance(j);
                        if sq < dist_tol3d2 {
                            nb_ok += 1;
                            if sq < dmin {
                                dmin = sq;
                                ind = j;
                            }
                        }
                    }
                }
                if nb_ok == 1 {
                    t_pp = i_t;
                    let (a, b, _) = tps.point(ind);
                    uu = a;
                    vv = b;
                    break;
                }
            }
            if t_pp != 0 && t_pp != nb - 1 {
                let a_pp = GpPnt2d::new(uu, vv);
                let mut found = false;
                let mut a_pn = GpPnt2d::new(0.0, 0.0);
                for j in (t_pp + 1)..nb {
                    let tps = ExtPs::with_surface(&pts[j], surf, tol_u, tol_v);
                    let mut dmin = f64::MAX;
                    let mut ind = 0usize;
                    if tps.is_done() && tps.nb_ext() >= 1 {
                        for i in 1..=tps.nb_ext() {
                            let sq = tps.square_distance(i);
                            if sq < dist_tol3d2 && sq < dmin {
                                dmin = sq;
                                ind = i;
                            }
                        }
                        if ind > 0 {
                            let (a, b, _) = tps.point(ind);
                            a_pn = GpPnt2d::new(a, b);
                            found = true;
                            break;
                        }
                    }
                }
                if found {
                    match GpDir2d::from_vec2d(&GpVec2d::new(
                        a_pn.x() - a_pp.x(),
                        a_pn.y() - a_pp.y(),
                    )) {
                        Ok(at_v) => {
                            let mut chosen = false;
                            for sol in sols {
                                if let Ok(as_v) = GpDir2d::from_vec2d(&GpVec2d::new(
                                    a_pp.x() - sol.x(),
                                    a_pp.y() - sol.y(),
                                )) {
                                    if as_v.x() * at_v.x() + as_v.y() * at_v.y() > 0.0 {
                                        *u = sol.x();
                                        *v = sol.y();
                                        pts2d[0] = GpPnt2d::new(*u, *v);
                                        self.proj_is_done = true;
                                        chosen = true;
                                        break;
                                    }
                                }
                            }
                            if !chosen {
                                let (a, b, _) = a_ext.point(good);
                                *u = a;
                                *v = b;
                                pts2d[0] = GpPnt2d::new(*u, *v);
                                self.proj_is_done = true;
                            }
                        }
                        Err(_) => {
                            let (a, b, _) = a_ext.point(good);
                            *u = a;
                            *v = b;
                            pts2d[0] = GpPnt2d::new(*u, *v);
                            self.proj_is_done = true;
                        }
                    }
                } else {
                    let (a, b, _) = a_ext.point(good);
                    *u = a;
                    *v = b;
                    pts2d[0] = GpPnt2d::new(*u, *v);
                    self.proj_is_done = true;
                }
            } else {
                let (a, b, _) = a_ext.point(good);
                *u = a;
                *v = b;
                pts2d[0] = GpPnt2d::new(*u, *v);
                self.proj_is_done = true;
            }
        } else {
            let (a, b, _) = a_ext.point(good);
            *u = a;
            *v = b;
            pts2d[0] = GpPnt2d::new(*u, *v);
            self.proj_is_done = true;
        }
    }

    fn try_global_period_jump(
        &mut self,
        surf: &dyn Surface,
        pntproj: &GpPnt,
        u0: &mut f64,
        v0: &mut f64,
        usens: &mut i32,
        vsens: &mut i32,
        uperiod: f64,
        vperiod: f64,
        dist_tol3d2: f64,
        tol_u: f64,
        tol_v: f64,
        i: usize,
        pts2d: &mut [GpPnt2d],
    ) -> bool {
        let global = ExtPs::with_surface(pntproj, surf, tol_u, tol_v);
        if !global.is_done() || global.nb_ext() == 0 {
            return false;
        }
        let mut local_min = f64::MAX;
        let mut imin = 0usize;
        for isol in 1..=global.nb_ext() {
            let sq = global.square_distance(isol);
            if sq < local_min {
                local_min = sq;
                imin = isol;
            }
        }
        if local_min >= dist_tol3d2 {
            return false;
        }
        if local_min > self.dist {
            self.dist = local_min;
        }
        let (local_u, local_v, _) = global.point(imin);
        if uperiod > 0.0 && (*u0 - local_u).abs() >= uperiod / 2.0 {
            *usens = if local_u > *u0 { -1 } else { 1 };
        }
        if vperiod > 0.0 && (*v0 - local_v).abs() >= vperiod / 2.0 {
            *vsens = if local_v > *v0 { -1 } else { 1 };
        }
        *u0 = local_u;
        *v0 = local_v;
        pts2d[i] = GpPnt2d::new(
            *u0 + *usens as f64 * uperiod,
            *v0 + *vsens as f64 * vperiod,
        );
        self.proj_is_done = true;
        if i == 1 && (uperiod.abs() > PCONFUSION || vperiod.abs() > PCONFUSION) {
            let a_p = pts2d[i];
            refine_first_periodic(&a_p, &mut pts2d[0], uperiod, vperiod);
        }
        true
    }

    fn retry_period_and_global(
        &mut self,
        surf: &dyn Surface,
        pntproj: &GpPnt,
        u0: &mut f64,
        v0: &mut f64,
        usens: &mut i32,
        vsens: &mut i32,
        uperiod: f64,
        vperiod: f64,
        uinf: f64,
        usup: f64,
        vinf: f64,
        vsup: f64,
        dist_tol3d2: f64,
        tol_u: f64,
        tol_v: f64,
        i: usize,
        pts2d: &mut [GpPnt2d],
    ) -> bool {
        if !self.proj_is_done && uperiod.abs() > PCONFUSION {
            let uaux = if (usup - *u0) > (*u0 - uinf) {
                2.0 * uinf - *u0 + uperiod
            } else {
                2.0 * usup - *u0 - uperiod
            };
            let mut loc = GenLocateExtPs::new(surf, tol_u, tol_v);
            loc.perform_default(pntproj, uaux, *v0);
            if loc.is_done() {
                if let Some(sq) = loc.square_distance() {
                    if sq < dist_tol3d2 {
                        if sq > self.dist {
                            self.dist = sq;
                        }
                        if let Some(pt) = loc.point() {
                            let (uu, vv) = pt.parameter();
                            if (usup - *u0) > (*u0 - uinf) {
                                *usens -= 1;
                            } else {
                                *usens += 1;
                            }
                            *u0 = uu;
                            *v0 = vv;
                            pts2d[i] = GpPnt2d::new(
                                *u0 + *usens as f64 * uperiod,
                                *v0 + *vsens as f64 * vperiod,
                            );
                            self.proj_is_done = true;
                            return true;
                        }
                    }
                }
            }
        }
        if !self.proj_is_done && vperiod.abs() > PCONFUSION {
            let vaux = if (vsup - *v0) > (*v0 - vinf) {
                2.0 * vinf - *v0 + vperiod
            } else {
                2.0 * vsup - *v0 - vperiod
            };
            let mut loc = GenLocateExtPs::new(surf, tol_u, tol_v);
            loc.perform_default(pntproj, *u0, vaux);
            if loc.is_done() {
                if let Some(sq) = loc.square_distance() {
                    if sq < dist_tol3d2 {
                        if sq > self.dist {
                            self.dist = sq;
                        }
                        if let Some(pt) = loc.point() {
                            let (uu, vv) = pt.parameter();
                            if (vsup - *v0) > (*v0 - vinf) {
                                *vsens -= 1;
                            } else {
                                *vsens += 1;
                            }
                            *u0 = uu;
                            *v0 = vv;
                            pts2d[i] = GpPnt2d::new(
                                *u0 + *usens as f64 * uperiod,
                                *v0 + *vsens as f64 * vperiod,
                            );
                            self.proj_is_done = true;
                            return true;
                        }
                    }
                }
            }
        }
        if !self.proj_is_done && uperiod.abs() > PCONFUSION && vperiod.abs() > PCONFUSION {
            let uaux = if (usup - *u0) > (*u0 - uinf) {
                2.0 * uinf - *u0 + uperiod
            } else {
                2.0 * usup - *u0 - uperiod
            };
            let vaux = if (vsup - *v0) > (*v0 - vinf) {
                2.0 * vinf - *v0 + vperiod
            } else {
                2.0 * vsup - *v0 - vperiod
            };
            let mut loc = GenLocateExtPs::new(surf, tol_u, tol_v);
            loc.perform_default(pntproj, uaux, vaux);
            if loc.is_done() {
                if let Some(sq) = loc.square_distance() {
                    if sq < dist_tol3d2 {
                        if sq > self.dist {
                            self.dist = sq;
                        }
                        if let Some(pt) = loc.point() {
                            let (uu, vv) = pt.parameter();
                            if (usup - *u0) > (*u0 - uinf) {
                                *usens -= 1;
                            } else {
                                *usens += 1;
                            }
                            if (vsup - *v0) > (*v0 - vinf) {
                                *vsens -= 1;
                            } else {
                                *vsens += 1;
                            }
                            *u0 = uu;
                            *v0 = vv;
                            pts2d[i] = GpPnt2d::new(
                                *u0 + *usens as f64 * uperiod,
                                *v0 + *vsens as f64 * vperiod,
                            );
                            self.proj_is_done = true;
                            return true;
                        }
                    }
                }
            }
        }
        if !self.proj_is_done {
            let ext = ExtPs::with_surface(pntproj, surf, tol_u, tol_v);
            if ext.is_done() && ext.nb_ext() >= 1 {
                let mut dmin = ext.square_distance(1);
                let mut good = 1usize;
                for j in 2..=ext.nb_ext() {
                    let sq = ext.square_distance(j);
                    if dmin > sq {
                        dmin = sq;
                        good = j;
                    }
                }
                if dmin < dist_tol3d2 {
                    if dmin > self.dist {
                        self.dist = dmin;
                    }
                    let (uu, vv, _) = ext.point(good);
                    if uperiod.abs() > PCONFUSION {
                        if (*u0 - uu) > (2.0 * uperiod / 3.0) {
                            *usens += 1;
                        } else if (uu - *u0) > (2.0 * uperiod / 3.0) {
                            *usens -= 1;
                        }
                    }
                    if vperiod.abs() > PCONFUSION {
                        if (*v0 - vv) > (vperiod / 2.0) {
                            *vsens += 1;
                        } else if (vv - *v0) > (vperiod / 2.0) {
                            *vsens -= 1;
                        }
                    }
                    *u0 = uu;
                    *v0 = vv;
                    pts2d[i] = GpPnt2d::new(
                        *u0 + *usens as f64 * uperiod,
                        *v0 + *vsens as f64 * vperiod,
                    );
                    self.proj_is_done = true;
                    return true;
                }
            }
        }
        false
    }
}

fn refine_first_periodic(a_p: &GpPnt2d, first: &mut GpPnt2d, uperiod: f64, vperiod: f64) {
    let (u1, v1) = (first.x(), first.y());
    let a_upar = [u1 - uperiod, u1, u1 + uperiod];
    let a_vpar = [v1 - vperiod, v1, v1 + vperiod];
    let size_u = if uperiod.abs() <= PCONFUSION { 1 } else { 3 };
    let size_v = if vperiod.abs() <= PCONFUSION { 1 } else { 3 };
    let mut best_u = 1usize;
    let mut best_v = 1usize;
    let mut best = f64::MAX;
    for ui in 0..size_u {
        for vi in 0..size_v {
            let d = a_p.square_distance(&GpPnt2d::new(a_upar[ui], a_vpar[vi]));
            if d < best {
                best = d;
                best_u = ui;
                best_v = vi;
            }
        }
    }
    *first = GpPnt2d::new(a_upar[best_u], a_vpar[best_v]);
}
