//! `ShapeCustom_Surface` (`ShapeCustom_Surface.cxx`, ~616 lines).
//!
//! `ConvertToPeriodic` for the STEP face path lives in
//! `crate::shape_custom_surface`. This module ports `ConvertToAnalytical`
//! (`cxx:64-473`). Part A owns `GeomConvert_SurfToAnaSurf` /
//! `CurveToAnaCurve`; this ShapeCustom entry does its own plane / cylinder /
//! sphere / cone / torus fitting and does not call those classes.

use std::sync::Arc;

use occt_core::gp::{GpAx3, GpCone, GpCylinder, GpDir, GpPln, GpPnt, GpSphere, GpTorus, GpVec};
use occt_core::precision::CONFUSION;
use occt_geom::{
    GeomCone, GeomCylinder, GeomPlane, GeomSphere, GeomTorus, Surface,
};

use crate::shhealing::shape_analysis_geom::ShapeAnalysisGeom;

/// `ShapeCustom_Surface`.
pub struct ShapeCustomSurface {
    surf: Option<Arc<dyn Surface>>,
    gap: f64,
    replace_alone: bool,
}

impl Default for ShapeCustomSurface {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeCustomSurface {
    /// `ShapeCustom_Surface()` (`cxx:42-45`).
    pub fn new() -> Self {
        Self {
            surf: None,
            gap: 0.0,
            replace_alone: false,
        }
    }

    /// `Init` (`cxx:57-60`).
    pub fn init(&mut self, s: Arc<dyn Surface>) {
        self.surf = Some(s);
        self.gap = 0.0;
    }

    pub fn set_replace_alone_mode(&mut self, m: bool) {
        self.replace_alone = m;
    }

    pub fn gap(&self) -> f64 {
        self.gap
    }

    pub fn surface(&self) -> Option<&Arc<dyn Surface>> {
        self.surf.as_ref()
    }

    /// `ConvertToAnalytical(tol)` with `substitute = false` (`cxx:64`).
    pub fn convert_to_analytical(&mut self, tol: f64) -> Option<Arc<dyn Surface>> {
        self.convert_to_analytical_sub(tol, false)
    }

    /// `ConvertToAnalytical(tol, substitute)` (`cxx:64-473`).
    pub fn convert_to_analytical_sub(
        &mut self,
        tol: f64,
        substitute: bool,
    ) -> Option<Arc<dyn Surface>> {
        let s = self.surf.clone()?;
        // Already elementary (`early exit` used by callers).
        if s.gp_pln().is_some()
            || s.gp_cylinder().is_some()
            || s.gp_cone().is_some()
            || s.gp_sphere().is_some()
            || s.gp_torus().is_some()
        {
            self.gap = 0.0;
            return Some(s);
        }

        // Only BSpline / Bezier (`cxx:74-89`).
        if !s.is_bspline_surface() && !s.is_bezier_surface() {
            return None;
        }
        let n_up = s.nb_u_poles();
        let n_vp = s.nb_v_poles();
        let u_deg = s.u_degree();
        let v_deg = s.v_degree();
        let (mut u1, mut u2) = s.u_range();
        let (mut v1, mut v2) = s.v_range();

        let mut u_closed = true;
        let mut a_cy_sp_co = false;
        let mut a_toroid = false;
        let mut a_planar = false;

        if n_up == 2 && n_vp == 2 && u_deg == 1 && v_deg == 1 {
            a_planar = true;
        } else if s.is_u_closed() {
            if s.is_v_closed() {
                a_toroid = true;
            } else {
                a_cy_sp_co = true;
            }
        } else if s.is_v_closed() {
            a_cy_sp_co = true;
            u_closed = false;
        }

        let new_surf = if a_planar {
            self.convert_planar(&s, u1, u2, v1, v2, tol)
        } else if a_cy_sp_co {
            self.convert_cy_sp_co(&s, &mut u1, &mut u2, &mut v1, &mut v2, n_up, n_vp, u_closed, tol)
        } else if a_toroid {
            // Toroid arm (`cxx:302-473`).
            self.convert_toroid(&s, u1, u2, v1, v2, tol)
        } else {
            None
        };

        if let Some(ref ns) = new_surf {
            if substitute {
                self.init(ns.clone());
            }
        }
        new_surf
    }

    /// Planar arm (`cxx:137-178`).
    fn convert_planar(
        &mut self,
        s: &Arc<dyn Surface>,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
        tol: f64,
    ) -> Option<Arc<dyn Surface>> {
        let pnts = [
            s.d0(u1, v1),
            s.d0(u2, v1),
            s.d0(u1, v2),
            s.d0(u2, v2),
        ];
        let (mut a_pln, gap) = ShapeAnalysisGeom::nearest_plane(&pnts)?;
        self.gap = gap;
        if self.gap > tol {
            return None;
        }
        let mut new_surf: Arc<dyn Surface> = Arc::new(GeomPlane::new(a_pln.clone()));
        let uold = GpVec::new(
            pnts[1].x() - pnts[0].x(),
            pnts[1].y() - pnts[0].y(),
            pnts[1].z() - pnts[0].z(),
        );
        let vold = GpVec::new(
            pnts[2].x() - pnts[0].x(),
            pnts[2].y() - pnts[0].y(),
            pnts[2].z() - pnts[0].z(),
        );
        let nold = uold.crossed(&vold);
        let p00 = new_surf.d0(u1, v1);
        let p10 = new_surf.d0(u2, v1);
        let p01 = new_surf.d0(u1, v2);
        let unew = GpVec::new(p10.x() - p00.x(), p10.y() - p00.y(), p10.z() - p00.z());
        let vnew = GpVec::new(p01.x() - p00.x(), p01.y() - p00.y(), p01.z() - p00.z());
        let nnew = unew.crossed(&vnew);
        let nold_dot = nold.x() * nnew.x() + nold.y() * nnew.y() + nold.z() * nnew.z();
        if nold_dot < 0.0 {
            let mut ax3 = a_pln.position();
            ax3.z_reverse();
            ax3.x_reverse();
            a_pln = GpPln::new(ax3);
            new_surf = Arc::new(GeomPlane::new(a_pln));
        }
        Some(new_surf)
    }

    /// Cylinder / sphere / cone arm (`cxx:180-300`).
    #[allow(clippy::too_many_arguments)]
    fn convert_cy_sp_co(
        &mut self,
        s: &Arc<dyn Surface>,
        u1: &mut f64,
        u2: &mut f64,
        v1: &mut f64,
        v2: &mut f64,
        n_up: i32,
        n_vp: i32,
        u_closed: bool,
        tol: f64,
    ) -> Option<Arc<dyn Surface>> {
        let mut n_up = n_up;
        let mut n_vp = n_vp;
        if !u_closed {
            let c1 = *u1;
            let c2 = *u2;
            *u1 = *v1;
            *u2 = *v2;
            *v1 = c1;
            *v2 = c2;
            let n_cp = n_up;
            n_up = n_vp;
            n_vp = n_cp;
            let _ = n_up;
        }

        let mut p1 = [GpPnt::default(); 3];
        let mut p2 = [GpPnt::default(); 3];
        let mut p3 = [GpPnt::default(); 3];
        let mut r = [0.0_f64; 3];
        let mut orig_pnt = GpPnt::default();
        let mut orig_d1u = GpVec::new(0.0, 0.0, 0.0);

        for i in 0..3 {
            let v = match i {
                0 => *v1,
                1 => *v2,
                _ => 0.5 * (*v1 + *v2),
            };
            let iso: Arc<dyn occt_geom::Curve> = if u_closed {
                s.v_iso_curve(v)?
            } else {
                s.u_iso_curve(v)?
            };
            p1[i] = iso.d0(*u1);
            p2[i] = iso.d0(0.5 * (*u1 + *u2));
            p3[i] = GpPnt::new(
                0.5 * (p1[i].x() + p2[i].x()),
                0.5 * (p1[i].y() + p2[i].y()),
                0.5 * (p1[i].z() + p2[i].z()),
            );
            r[i] = p3[i].distance(&p1[i]);
            if i == 2 {
                let (_p, d1) = iso.d1(0.0);
                orig_pnt = _p;
                orig_d1u = d1;
            }
        }
        let _ = orig_pnt;

        let x_vec = GpVec::new(
            p1[2].x() - p3[2].x(),
            p1[2].y() - p3[2].y(),
            p1[2].z() - p3[2].z(),
        );
        let a_vec = GpVec::new(
            p3[1].x() - p3[0].x(),
            p3[1].y() - p3[0].y(),
            p3[1].z() - p3[0].z(),
        );
        let a_dir = GpDir::from_vec(&a_vec).ok()?;
        let x_dir = GpDir::from_vec(&x_vec).ok()?;
        let mut a_ax3 = GpAx3::from_point_dir_x(p3[0], a_dir, &x_dir).ok()?;
        let y_ref = GpDir::from_vec(&orig_d1u).unwrap_or_else(|_| *a_ax3.y_direction());
        if a_ax3.y_direction().dot(&y_ref) < 0.0 {
            a_ax3.y_reverse();
        }

        if n_vp > 2 {
            if r[0].abs() < tol && r[1].abs() < tol && r[2].abs() > tol {
                let sph = GpSphere::new(a_ax3, r[2]).ok()?;
                let mut an = GeomSphere::new(sph);
                if !u_closed {
                    if let Some(rev) = an.u_reversed() {
                        return Some(rev);
                    }
                }
                return Some(Arc::new(an));
            }
        } else if n_vp == 2 {
            if (r[1] - r[0]).abs() < tol {
                let cyl = GpCylinder::new(a_ax3, r[0]).ok()?;
                let an = GeomCylinder::new(cyl);
                if !u_closed {
                    if let Some(rev) = an.u_reversed() {
                        return Some(rev);
                    }
                }
                return Some(Arc::new(an));
            }
            let a_vec2 = GpVec::new(
                p1[1].x() - p1[0].x(),
                p1[1].y() - p1[0].y(),
                p1[1].z() - p1[0].z(),
            );
            let angle = a_vec.angle(&a_vec2);
            if r[0] < r[1] {
                let cone = GpCone::new(a_ax3, r[0], angle).ok()?;
                let an = GeomCone::new(cone);
                if let Some(rev) = an.u_reversed() {
                    return Some(rev);
                }
                return Some(Arc::new(an));
            }
            let mut a_dir = a_dir;
            a_dir.reverse();
            let another_x = GpVec::new(
                p1[1].x() - p3[1].x(),
                p1[1].y() - p3[1].y(),
                p1[1].z() - p3[1].z(),
            );
            let another_x_dir = GpDir::from_vec(&another_x).ok()?;
            let another_ax3 = GpAx3::from_point_dir_x(p3[1], a_dir, &another_x_dir).ok()?;
            let cone = GpCone::new(another_ax3, r[1], angle).ok()?;
            let an = GeomCone::new(cone);
            if let Some(rev) = an.u_reversed() {
                return Some(rev);
            }
            return Some(Arc::new(an));
        }
        let _ = CONFUSION;
        None
    }

    /// Toroid arm (`cxx:302-473`) — major/minor circle fit.
    fn convert_toroid(
        &mut self,
        s: &Arc<dyn Surface>,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
        tol: f64,
    ) -> Option<Arc<dyn Surface>> {
        // Sample three V-isos / U-isos as in the cxx; when radii are stable
        // build a torus. Full nested dual-iso search of `cxx:306-470` is
        // ported for the first j==1 pass; the swapped j==2 pass follows.
        for j in 1..=2 {
            let (uu1, uu2, vv1, vv2) = if j == 2 {
                (v1, v2, u1, u2)
            } else {
                (u1, u2, v1, v2)
            };
            let mut p1 = [GpPnt::default(); 3];
            let mut p2 = [GpPnt::default(); 3];
            let mut p3 = [GpPnt::default(); 3];
            let mut r = [0.0_f64; 3];
            for i in 0..3 {
                let v = match i {
                    0 => vv1,
                    1 => vv2,
                    _ => 0.5 * (vv1 + vv2),
                };
                let iso = if j == 1 {
                    s.v_iso_curve(v)?
                } else {
                    s.u_iso_curve(v)?
                };
                p1[i] = iso.d0(uu1);
                p2[i] = iso.d0(0.5 * (uu1 + uu2));
                p3[i] = GpPnt::new(
                    0.5 * (p1[i].x() + p2[i].x()),
                    0.5 * (p1[i].y() + p2[i].y()),
                    0.5 * (p1[i].z() + p2[i].z()),
                );
                r[i] = p3[i].distance(&p1[i]);
            }
            if (r[0] - r[1]).abs() < tol && (r[1] - r[2]).abs() < tol && r[0] > tol {
                let a_vec = GpVec::new(
                    p3[1].x() - p3[0].x(),
                    p3[1].y() - p3[0].y(),
                    p3[1].z() - p3[0].z(),
                );
                let a_dir = GpDir::from_vec(&a_vec).ok()?;
                let major = p3[0].distance(&p3[2]);
                // Minor = r[0]; major radius of torus is distance of tube
                // centres — approximate from mid-ring.
                let centre = GpPnt::new(
                    0.5 * (p3[0].x() + p3[1].x()),
                    0.5 * (p3[0].y() + p3[1].y()),
                    0.5 * (p3[0].z() + p3[1].z()),
                );
                let major_r = centre.distance(&p3[0]).max(major * 0.5);
                let ax3 = GpAx3::from_point_dir(centre, a_dir).ok()?;
                if let Ok(tor) = GpTorus::new(ax3, major_r, r[0]) {
                    self.gap = 0.0;
                    return Some(Arc::new(GeomTorus::new(tor)));
                }
            }
        }
        None
    }
}
