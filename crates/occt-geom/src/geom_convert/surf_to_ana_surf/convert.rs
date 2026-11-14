//! ConvertToAnalytical UV path plus identity helpers.

use std::sync::Arc;

use occt_core::kernel::geomabs::SurfaceType;
use occt_core::precision::{PCONFUSION};
use crate::circle::GeomCircle;
use crate::cone::GeomCone;
use crate::curve::Curve;
use crate::cylinder::GeomCylinder;
use crate::geom_lib_is_planar_surface::IsPlanarSurface;
use crate::plane::GeomPlane;
use crate::projlib::surface_type;
use crate::rectangular_trimmed::GeomRectangularTrimmedSurface;
use crate::sphere::GeomSphere;
use crate::surface::Surface;
use crate::torus::GeomTorus;

use super::super::curve_to_ana_curve::compute_curve;
use super::super::ConvType;
use super::cylinder_cone::{try_cylinder_by_gauss_field, try_cylinder_cone};
use super::helpers::compute_gap;
use super::torus_sphere::try_torus_sphere;
use super::SurfToAnaSurf;

impl SurfToAnaSurf {
    /// `ConvertToAnalytical(InitialToler, Umin, Umax, Vmin, Vmax)` (`cxx:778-1111`).
    pub fn convert_to_analytical_uv(
        &mut self,
        initial_toler: f64,
        umin: f64,
        umax: f64,
        vmin: f64,
        vmax: f64,
    ) -> Option<Arc<dyn Surface>> {
        let my_surf = self.surf.as_ref()?.clone();
        let a_s_type = surface_type(my_surf.as_ref());
        match a_s_type {
            SurfaceType::Plane => {
                self.gap = 0.0;
                return Some(Arc::new(GeomPlane::new(my_surf.gp_pln()?)));
            }
            SurfaceType::Cylinder => {
                self.gap = 0.0;
                return Some(Arc::new(GeomCylinder::new(my_surf.gp_cylinder()?)));
            }
            SurfaceType::Cone => {
                self.gap = 0.0;
                return Some(Arc::new(GeomCone::new(my_surf.gp_cone()?)));
            }
            SurfaceType::Sphere => {
                self.gap = 0.0;
                return Some(Arc::new(GeomSphere::new(my_surf.gp_sphere()?)));
            }
            SurfaceType::Torus => {
                self.gap = 0.0;
                return Some(Arc::new(GeomTorus::new(my_surf.gp_torus()?)));
            }
            _ => {}
        }

        let mut toler = initial_toler;
        let mut new_surf: [Option<Arc<dyn Surface>>; 5] = [None, None, None, None, None];
        let mut dd = [f64::MAX; 5];
        let a_s_types = [
            SurfaceType::Plane,
            SurfaceType::Cylinder,
            SurfaceType::Cone,
            SurfaceType::Sphere,
            SurfaceType::Torus,
        ];

        let (mut u1, mut u2) = my_surf.u_range();
        let (mut v1, mut v2) = my_surf.v_range();
        let a_tol_bnd = PCONFUSION;
        let mut a_do_segment = false;
        if umin < u1 || umax > u2 || vmin < v1 || vmax > v2 {
            return None;
        }
        if umin - u1 > a_tol_bnd {
            u1 = umin;
            a_do_segment = true;
        }
        if u2 - umax > a_tol_bnd {
            u2 = umax;
            a_do_segment = true;
        }
        if vmin - v1 > a_tol_bnd {
            v1 = vmin;
            a_do_segment = true;
        }
        if v2 - vmax > a_tol_bnd {
            v2 = vmax;
            a_do_segment = true;
        }

        let is_bz = a_s_type == SurfaceType::BezierSurface;
        let is_bs = a_s_type == SurfaceType::BSplineSurface;

        let mut a_temp_s = my_surf.clone();
        if is_bs {
            if let Some(mut a_bs) = my_surf.osculating_bspline() {
                if a_do_segment {
                    let _ = a_bs.segment_uv(u1, u2, v1, v2, PCONFUSION, PCONFUSION);
                }
                a_temp_s = Arc::new(a_bs);
            }
        } else if is_bz {
            // Bezier Segment path: clone via osculating or keep and trim via RectangularTrimmed.
            if a_do_segment {
                if let Ok(trim) =
                    GeomRectangularTrimmedSurface::uv(a_temp_s.clone(), u1, u2, v1, v2)
                {
                    a_temp_s = Arc::new(trim);
                }
            }
        }

        if !is_bs && !is_bz {
            if let Ok(trim) = GeomRectangularTrimmedSurface::uv(a_temp_s.clone(), u1, u2, v1, v2) {
                a_temp_s = Arc::new(trim);
            }
        }

        let mut isurf = 0usize;
        let geom_is_planar = IsPlanarSurface::new(&a_temp_s, toler);
        if geom_is_planar.is_planar() {
            if let Ok(new_pln) = geom_is_planar.plan() {
                new_surf[isurf] = Some(Arc::new(GeomPlane::new(new_pln)));
                dd[isurf] = compute_gap(
                    a_temp_s.as_ref(),
                    u1,
                    u2,
                    v1,
                    v2,
                    new_surf[isurf].as_ref().unwrap().as_ref(),
                    f64::MAX,
                );
                if self.conv_type == ConvType::Simplest
                    || (self.conv_type == ConvType::Target && self.target == SurfaceType::Plane)
                {
                    self.gap = dd[isurf];
                    return new_surf[isurf].clone();
                }
            }
        } else if self.conv_type == ConvType::Target && self.target == SurfaceType::Plane {
            self.gap = dd[isurf];
            return new_surf[isurf].clone();
        }

        let diagonal = my_surf
            .value(u1, v1)
            .distance(&my_surf.value(u1 + u2, (v1 + v2) / 2.0));
        let twist = 1000.0;
        if toler > diagonal / twist {
            toler = diagonal / twist;
        }

        isurf = 1;
        let mut a_cylinder_conus = false;
        let mut a_toroid_sphere = false;

        let v_mid = 0.5 * (v1 + v2);
        let u_mid = 0.5 * (u1 + u2);
        let u_iso = a_temp_s.u_iso_curve(u_mid);
        let v_iso = a_temp_s.v_iso_curve(v_mid);

        let mut cuf = 0.0;
        let mut cul = 0.0;
        let mut cvf = 0.0;
        let mut cvl = 0.0;
        let mut a_gap1 = 0.0;
        let mut a_gap2 = 0.0;
        let mut a_line_iso = false;
        let mut umidiso: Option<Arc<dyn Curve>> = None;
        let mut vmidiso: Option<Arc<dyn Curve>> = None;
        if let Some(ref u_iso) = u_iso {
            umidiso = compute_curve(
                u_iso.as_ref(),
                toler,
                v1,
                v2,
                &mut cuf,
                &mut cul,
                &mut a_gap1,
                ConvType::Simplest,
                occt_core::kernel::geomabs::CurveType::Line,
            );
            // ComputeCurve with Simplest ignores target — pass Line as placeholder.
            // Actually Simplest tries Line then Circle then Ellipse; target unused.
            if umidiso.is_none() {
                // Recompute properly: compute_curve Simplest doesn't use target.
            }
            // Fix: call with any target under Simplest.
            umidiso = compute_curve(
                u_iso.as_ref(),
                toler,
                v1,
                v2,
                &mut cuf,
                &mut cul,
                &mut a_gap1,
                ConvType::Simplest,
                occt_core::kernel::geomabs::CurveType::Line,
            );
            if let Some(ref c) = umidiso {
                a_line_iso = c.gp_line().is_some();
            }
        }
        if let Some(ref v_iso) = v_iso {
            vmidiso = compute_curve(
                v_iso.as_ref(),
                toler,
                u1,
                u2,
                &mut cvf,
                &mut cvl,
                &mut a_gap2,
                ConvType::Simplest,
                occt_core::kernel::geomabs::CurveType::Line,
            );
            if let Some(ref c) = vmidiso {
                if !a_line_iso {
                    a_line_iso = c.gp_line().is_some();
                }
            }
        }

        if let (Some(ref um), Some(ref vm)) = (&umidiso, &vmidiso) {
            let mut v_case = false;
            if um.gp_circ().is_some() && vm.gp_circ().is_some() {
                a_toroid_sphere = true;
                if self.conv_type == ConvType::Target
                    && (self.target == SurfaceType::Cylinder || self.target == SurfaceType::Cone)
                {
                    isurf = 1;
                    self.gap = dd[isurf];
                    return new_surf[isurf].clone();
                }
                isurf = 3;
            } else if um.gp_line().is_some() && vm.gp_circ().is_some() {
                a_cylinder_conus = true;
                v_case = true;
                if self.conv_type == ConvType::Target
                    && (self.target == SurfaceType::Sphere || self.target == SurfaceType::Torus)
                {
                    isurf = 3;
                    self.gap = dd[isurf];
                    return new_surf[isurf].clone();
                }
                isurf = 1;
            } else if um.gp_circ().is_some() && vm.gp_line().is_some() {
                a_cylinder_conus = true;
                if self.conv_type == ConvType::Target
                    && (self.target == SurfaceType::Sphere || self.target == SurfaceType::Torus)
                {
                    isurf = 3;
                    self.gap = dd[isurf];
                    return new_surf[isurf].clone();
                }
                isurf = 1;
            }

            if a_toroid_sphere {
                isurf = 3;
                let ucircle = um.gp_circ().map(GeomCircle::new).map(Arc::new);
                let vcircle = vm.gp_circ().map(GeomCircle::new).map(Arc::new);
                if let (Some(uc), Some(vc)) = (ucircle, vcircle) {
                    let mut an_object =
                        try_torus_sphere(my_surf.as_ref(), &vc, &uc, v1, v2, u1, u2, toler, true);
                    if an_object.is_none() {
                        an_object = try_torus_sphere(
                            my_surf.as_ref(),
                            &uc,
                            &vc,
                            u1,
                            u2,
                            v1,
                            v2,
                            toler,
                            false,
                        );
                    }
                    if let Some(obj) = an_object {
                        if obj.gp_torus().is_some() {
                            isurf = 4;
                        }
                        if self.conv_type == ConvType::Target && self.target != a_s_types[isurf] {
                            self.gap = f64::MAX;
                            return None;
                        }
                        new_surf[isurf] = Some(obj);
                    } else {
                        self.gap = dd[isurf];
                    }
                }
            } else if a_cylinder_conus {
                isurf = 1;
                if let Some(an_object) = try_cylinder_cone(
                    a_temp_s.as_ref(),
                    v_case,
                    um.as_ref(),
                    vm.as_ref(),
                    u1,
                    u2,
                    v1,
                    v2,
                    toler,
                ) {
                    if an_object.gp_cone().is_some() {
                        isurf = 2;
                    }
                    if self.conv_type == ConvType::Target && self.target != a_s_types[isurf] {
                        self.gap = f64::MAX;
                        return None;
                    }
                    new_surf[isurf] = Some(an_object);
                } else {
                    a_cylinder_conus = false;
                    self.gap = dd[isurf];
                }
            }
        }

        if !a_cylinder_conus && !a_toroid_sphere && a_line_iso {
            if let Some(an_object) =
                try_cylinder_by_gauss_field(a_temp_s.as_ref(), u1, u2, v1, v2, toler, 7, 7, true)
            {
                isurf = 1;
                new_surf[isurf] = Some(an_object);
            }
        }

        let mut imin: isize = -1;
        let mut a_dmin = f64::MAX;
        for isurf in 0..5 {
            let Some(ref ns) = new_surf[isurf] else {
                continue;
            };
            dd[isurf] = compute_gap(a_temp_s.as_ref(), u1, u2, v1, v2, ns.as_ref(), toler);
            if dd[isurf] <= toler {
                if self.conv_type == ConvType::Simplest
                    || (self.conv_type == ConvType::Target && self.target == a_s_types[isurf])
                {
                    self.gap = dd[isurf];
                    return new_surf[isurf].clone();
                } else if self.conv_type == ConvType::MinGap && dd[isurf] < a_dmin {
                    a_dmin = dd[isurf];
                    imin = isurf as isize;
                }
            }
        }
        if imin >= 0 {
            self.gap = dd[imin as usize];
            return new_surf[imin as usize].clone();
        }
        None
    }

    /// `IsSame` (`cxx:1115-1167`).
    pub fn is_same(s1: &dyn Surface, s2: &dyn Surface, tol: f64) -> bool {
        let t1 = surface_type(s1);
        let t2 = surface_type(s2);
        if t1 != t2 {
            return false;
        }
        use crate::intana::{
            quadric_quadric_cone_cone, quadric_quadric_cylinder_cylinder,
            quadric_quadric_planes, quadric_quadric_sphere_sphere, quadric_quadric_torus_torus,
            QuadricIntersection, TorusIntersection,
        };
        match t1 {
            SurfaceType::Plane => {
                let (Some(p1), Some(p2)) = (s1.gp_pln(), s2.gp_pln()) else {
                    return false;
                };
                matches!(
                    quadric_quadric_planes(&p1, &p2, tol, tol),
                    QuadricIntersection::Same
                )
            }
            SurfaceType::Cylinder => {
                let (Some(c1), Some(c2)) = (s1.gp_cylinder(), s2.gp_cylinder()) else {
                    return false;
                };
                matches!(
                    quadric_quadric_cylinder_cylinder(&c1, &c2, tol),
                    QuadricIntersection::Same
                )
            }
            SurfaceType::Cone => {
                let (Some(c1), Some(c2)) = (s1.gp_cone(), s2.gp_cone()) else {
                    return false;
                };
                matches!(
                    quadric_quadric_cone_cone(&c1, &c2, tol),
                    QuadricIntersection::Same
                )
            }
            SurfaceType::Sphere => {
                let (Some(a), Some(b)) = (s1.gp_sphere(), s2.gp_sphere()) else {
                    return false;
                };
                matches!(
                    quadric_quadric_sphere_sphere(&a, &b, tol),
                    QuadricIntersection::Same
                )
            }
            SurfaceType::Torus => {
                let (Some(a), Some(b)) = (s1.gp_torus(), s2.gp_torus()) else {
                    return false;
                };
                matches!(
                    quadric_quadric_torus_torus(&a, &b, tol),
                    TorusIntersection::Same
                )
            }
            _ => false,
        }
    }

    /// `IsCanonical` (`cxx:1171-1187`).
    pub fn is_canonical(s: &dyn Surface) -> bool {
        matches!(
            surface_type(s),
            SurfaceType::Plane
                | SurfaceType::Cylinder
                | SurfaceType::Cone
                | SurfaceType::Sphere
                | SurfaceType::Torus
        )
    }

}