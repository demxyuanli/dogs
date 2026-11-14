//! `GeomConvert_SurfToAnaSurf` (`GeomConvert_SurfToAnaSurf.cxx`, ~1187 lines).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::elib::slib;
use occt_core::gp::{
    GpAx1, GpAx3, GpCirc, GpCone, GpCylinder, GpDir, GpLin, GpPnt, GpSphere, GpTorus, GpVec, GpXyz,
};
use occt_core::kernel::geomabs::SurfaceType;
use occt_core::precision::{Precision, CONFUSION, PCONFUSION};
use occt_math::MathVector;

use crate::circle::GeomCircle;
use crate::cone::GeomCone;
use crate::curve::Curve;
use crate::cylinder::GeomCylinder;
use crate::extrema_el_c::ExtremaExtElC;
use crate::geom_lib_is_planar_surface::IsPlanarSurface;
use crate::geom_lprop::SlProps;
use crate::plane::GeomPlane;
use crate::projlib::surface_type;
use crate::rectangular_trimmed::GeomRectangularTrimmedSurface;
use crate::sphere::GeomSphere;
use crate::surface::Surface;
use crate::surface_of_revolution::GeomSurfaceOfRevolution;
use crate::torus::GeomTorus;

use super::curve_to_ana_curve::{compute_curve, get_circle};
use super::func_ls_dist::FuncCylinderLSDist;
use super::pso_powell_ls::pso_powell_perform;
use super::ConvType;

/// `GeomConvert_SurfToAnaSurf` (`hxx:39-141`).
pub struct SurfToAnaSurf {
    surf: Option<Arc<dyn Surface>>,
    gap: f64,
    conv_type: ConvType,
    target: SurfaceType,
}

impl SurfToAnaSurf {
    /// Default (`cxx:727-732`).
    pub fn new() -> Self {
        Self {
            surf: None,
            gap: -1.0,
            conv_type: ConvType::Simplest,
            target: SurfaceType::Plane,
        }
    }

    /// `SurfToAnaSurf(S)` (`cxx:736-742`).
    pub fn with_surface(s: Arc<dyn Surface>) -> Self {
        let mut this = Self::new();
        this.init(s);
        this
    }

    /// `Init` (`cxx:746-749`).
    pub fn init(&mut self, s: Arc<dyn Surface>) {
        self.surf = Some(s);
    }

    pub fn set_conv_type(&mut self, t: ConvType) {
        self.conv_type = t;
    }

    pub fn set_target(&mut self, t: SurfaceType) {
        self.target = t;
    }

    pub fn gap(&self) -> f64 {
        self.gap
    }

    /// `ConvertToAnalytical(InitialToler)` (`cxx:753-774`).
    pub fn convert_to_analytical(&mut self, initial_toler: f64) -> Option<Arc<dyn Surface>> {
        let surf = self.surf.as_ref()?;
        let (mut u1, mut u2) = surf.u_range();
        let (mut v1, mut v2) = surf.v_range();
        if Precision::is_infinite(u1) && Precision::is_infinite(u2) {
            u1 = -1.0;
            u2 = 1.0;
        }
        if Precision::is_infinite(v1) && Precision::is_infinite(v2) {
            v1 = -1.0;
            v2 = 1.0;
            if let (Some(bc), Some(ax)) = (surf.revolution_basis_curve(), surf.revolution_axis()) {
                let rev = GeomSurfaceOfRevolution::new(bc, ax);
                check_v_trim_for_rev_surf(&rev, &mut v1, &mut v2);
            }
        }
        self.convert_to_analytical_uv(initial_toler, u1, u2, v1, v2)
    }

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

impl Default for SurfToAnaSurf {
    fn default() -> Self {
        Self::new()
    }
}

/// `CheckVTrimForRevSurf` (`cxx:57-113`).
fn check_v_trim_for_rev_surf(a_rev: &GeomSurfaceOfRevolution, v1: &mut f64, v2: &mut f64) {
    let a_bc = a_rev.generatrix();
    let Some(a_line) = a_bc.gp_line() else {
        return;
    };
    let an_axis = a_rev.axis();
    let an_a_lin = GpLin::new(an_axis);
    let an_ext = ExtremaExtElC::lines(&a_line, &an_a_lin);
    if !an_ext.is_done() {
        return;
    }
    if an_ext.is_parallel().unwrap_or(true) {
        return;
    }
    let nb = an_ext.nb_ext().unwrap_or(0);
    if nb == 0 {
        return;
    }
    let mut imin = 0usize;
    for i in 1..=nb {
        if an_ext.square_distance(i).unwrap_or(f64::MAX) < CONFUSION * CONFUSION {
            imin = i;
            break;
        }
    }
    if imin == 0 {
        return;
    }
    let Ok((a_p1, _a_p2)) = an_ext.points(imin) else {
        return;
    };
    let a_v_ext = a_p1.parameter();
    if a_v_ext <= *v1 || a_v_ext >= *v2 {
        return;
    }
    if a_v_ext - *v1 > *v2 - a_v_ext {
        *v2 = a_v_ext;
    } else {
        *v1 = a_v_ext;
    }
}

/// `TryCylinerCone` (`cxx:116-228`).
fn try_cylinder_cone(
    the_surf: &dyn Surface,
    the_v_case: bool,
    the_u_midiso: &dyn Curve,
    the_v_midiso: &dyn Curve,
    the_u1: f64,
    the_u2: f64,
    the_v1: f64,
    the_v2: f64,
    the_toler: f64,
) -> Option<Arc<dyn Surface>> {
    let (param1, param2, firstiso, lastiso, midisocirc, isoline) = if the_v_case {
        let mid = the_v_midiso.gp_circ()?;
        let isoline = the_u_midiso.gp_line()?.direction();
        (
            the_u1,
            the_u2,
            the_surf.v_iso_curve(the_v1)?,
            the_surf.v_iso_curve(the_v2)?,
            mid,
            isoline,
        )
    } else {
        let mid = the_u_midiso.gp_circ()?;
        let isoline = the_v_midiso.gp_line()?.direction();
        (
            the_v1,
            the_v2,
            the_surf.u_iso_curve(the_u1)?,
            the_surf.u_iso_curve(the_u2)?,
            mid,
            isoline,
        )
    };
    let mut cf1 = 0.0;
    let mut cl1 = 0.0;
    let mut cf2 = 0.0;
    let mut cl2 = 0.0;
    let mut a_gap1 = 0.0;
    let mut a_gap2 = 0.0;
    let firstisocirc = compute_curve(
        firstiso.as_ref(),
        the_toler,
        param1,
        param2,
        &mut cf1,
        &mut cl1,
        &mut a_gap1,
        ConvType::Target,
        occt_core::kernel::geomabs::CurveType::Circle,
    )
    .and_then(|c| c.gp_circ().map(GeomCircle::new));
    let lastisocirc = compute_curve(
        lastiso.as_ref(),
        the_toler,
        param1,
        param2,
        &mut cf2,
        &mut cl2,
        &mut a_gap2,
        ConvType::Target,
        occt_core::kernel::geomabs::CurveType::Circle,
    )
    .and_then(|c| c.gp_circ().map(GeomCircle::new));
    if firstisocirc.is_none() && lastisocirc.is_none() {
        return None;
    }
    let (r1, p1) = if let Some(ref c) = firstisocirc {
        (c.circ().radius(), c.circ().location())
    } else {
        let (f, l) = (firstiso.first_parameter(), firstiso.last_parameter());
        (0.0, firstiso.d0((l - f) / 2.0))
    };
    let r2 = midisocirc.radius();
    let _p2 = midisocirc.location();
    let (r3, p3) = if let Some(ref c) = lastisocirc {
        (c.circ().radius(), c.circ().location())
    } else {
        let (f, l) = (lastiso.first_parameter(), lastiso.last_parameter());
        (0.0, lastiso.d0((l - f) / 2.0))
    };
    if ((r2 - r1).abs() < the_toler)
        && ((r3 - r1).abs() < the_toler)
        && ((r3 - r2).abs() < the_toler)
    {
        let Ok(dir) = GpDir::from_vec(&GpVec::from_pnts(&p1, &p3)) else {
            return None;
        };
        let Ok(axes) = GpAx3::from_point_dir(p1, dir) else {
            return None;
        };
        let Ok(cyl) = GpCylinder::new(axes, r1) else {
            return None;
        };
        return Some(Arc::new(GeomCylinder::new(cyl)));
    }
    if ((r1.abs() > r2.abs()) && (r2.abs() > r3.abs()))
        || ((r3.abs() > r2.abs()) && (r2.abs() > r1.abs()))
    {
        let mut semiangle = GpVec::from_xyz(isoline.xyz())
            .angle(&GpVec::from_pnts(&p3, &p1));
        if semiangle > PI / 2.0 {
            semiangle = PI - semiangle;
        }
        let (radius, axes) = if r1 > r3 {
            let Ok(dir) = GpDir::from_vec(&GpVec::from_pnts(&p3, &p1)) else {
                return None;
            };
            let Ok(axes) = GpAx3::from_point_dir(p3, dir) else {
                return None;
            };
            (r3, axes)
        } else {
            let Ok(dir) = GpDir::from_vec(&GpVec::from_pnts(&p1, &p3)) else {
                return None;
            };
            let Ok(axes) = GpAx3::from_point_dir(p1, dir) else {
                return None;
            };
            (r1, axes)
        };
        let Ok(cone) = GpCone::new(axes, radius, semiangle) else {
            return None;
        };
        return Some(Arc::new(GeomCone::new(cone)));
    }
    None
}

fn get_ls_gap_cyl(points: &[GpXyz], the_pos: &GpAx3, the_r: f64, the_gap: &mut f64) {
    *the_gap = 0.0;
    let a_loc = the_pos.location().coord;
    let a_dir = the_pos.direction();
    for p in points {
        let a_d = GpVec::from_xyz(&p.subtracted(&a_loc));
        let crossed = a_d.crossed(&GpVec::from_xyz(a_dir.xyz()));
        *the_gap = the_gap.max((crossed.magnitude() - the_r).abs());
    }
}

/// `GetCylByLS` (`cxx:250-362`).
fn get_cyl_by_ls(
    points: &[GpXyz],
    the_tol: f64,
    the_pos: &mut GpAx3,
    the_r: &mut f64,
    the_gap: &mut f64,
) -> bool {
    get_ls_gap_cyl(points, the_pos, *the_r, the_gap);
    if *the_gap <= CONFUSION {
        return true;
    }
    let a_rel_dev = 0.2;
    let mut start = MathVector::new(1, 4);
    let mut f_bnd = MathVector::new(1, 4);
    let mut l_bnd = MathVector::new(1, 4);
    start.set_value(1, the_pos.location().x());
    start.set_value(2, the_pos.location().y());
    start.set_value(3, the_pos.location().z());
    start.set_value(4, *the_r);
    let a_dr = a_rel_dev * *the_r;
    for i in 1..=3 {
        f_bnd.set_value(i, start.value(i) - a_dr);
        l_bnd.set_value(i, start.value(i) + a_dr);
    }
    f_bnd.set_value(4, start.value(4) - a_dr);
    l_bnd.set_value(4, start.value(4) + a_dr);

    let func = FuncCylinderLSDist::new(points, the_pos.direction());
    let loc = the_pos.location();
    let dir = the_pos.direction();
    pso_powell_perform(&func, &mut start, &f_bnd, &l_bnd, Some((loc, dir)));

    the_pos.set_location(GpPnt::new(start.value(1), start.value(2), start.value(3)));
    *the_r = start.value(4);
    get_ls_gap_cyl(points, the_pos, *the_r, the_gap);
    if *the_gap <= CONFUSION {
        return true;
    }
    // Powell already ran inside pso_powell_perform; gap was updated from start.
    // Re-evaluate after Powell location (already in start).
    get_ls_gap_cyl(points, the_pos, *the_r, the_gap);
    *the_gap <= the_tol
}

/// `TryCylinderByGaussField` (`cxx:366-507`).
fn try_cylinder_by_gauss_field(
    the_surf: &dyn Surface,
    the_u1: f64,
    the_u2: f64,
    the_v1: f64,
    the_v2: f64,
    the_toler: f64,
    the_nb_u: i32,
    the_nb_v: i32,
    the_least_square: bool,
) -> Option<Arc<dyn Surface>> {
    let du = (the_u2 - the_u1) / the_nb_u as f64;
    let dv = (the_v2 - the_v1) / the_nb_v as f64;
    let a_tol = 1.0e3 * the_toler;
    let mut an_rs = vec![0.0; (the_nb_u * the_nb_v) as usize];
    let mut a_points: Vec<GpXyz> = Vec::new();
    let mut props = match SlProps::with_surface(the_surf, 2, CONFUSION) {
        Ok(p) => p,
        Err(_) => return None,
    };
    let mut an_av_max_curv = 0.0;
    let mut an_av_min_curv = 0.0;
    let mut an_av_r = 0.0;
    let mut a_sign = 1.0;
    let mut an_av_dir = GpXyz::zero();
    let mut n = 0usize;
    let mut an_u = the_u1 + du / 2.0;
    for _i in 1..=the_nb_u {
        let mut a_v = the_v1 + dv / 2.0;
        for _j in 1..=the_nb_v {
            props.set_parameters(the_surf, an_u, a_v);
            if !props.is_curvature_defined(the_surf) {
                return None;
            }
            if props.is_umbilic(the_surf).unwrap_or(true) {
                return None;
            }
            n += 1;
            let mut a_min_curv = props.min_curvature(the_surf).ok()?;
            let mut a_max_curv = props.max_curvature(the_surf).ok()?;
            let a_gauss = props.gaussian_curvature(the_surf).ok()?.abs();
            let a_k1 = a_gauss.sqrt();
            if a_k1 > the_toler {
                return None;
            }
            let (mut a_max_d, mut a_min_d) = props.curvature_directions(the_surf).ok()?;
            a_min_curv = a_min_curv.abs();
            a_max_curv = a_max_curv.abs();
            if a_min_curv > a_max_curv {
                a_sign = -1.0;
                std::mem::swap(&mut a_min_curv, &mut a_max_curv);
                std::mem::swap(&mut a_max_d, &mut a_min_d);
            }
            let an_r = 1.0 / a_max_curv;
            let an_r2 = an_r * an_r;
            an_rs[n - 1] = an_r;
            if n > 1 {
                if (a_max_curv - an_av_max_curv / (n as f64 - 1.0)).abs() > a_tol / an_r2 {
                    return None;
                }
                if (a_min_curv - an_av_min_curv / (n as f64 - 1.0)).abs() > a_tol {
                    return None;
                }
            }
            an_av_r += an_r;
            an_av_dir = an_av_dir.added(a_min_d.xyz());
            an_av_max_curv += a_max_curv;
            an_av_min_curv += a_min_curv;
            if the_least_square {
                a_points.push(props.value().coord);
            }
            a_v += dv;
        }
        an_u += du;
    }
    an_av_max_curv /= n as f64;
    an_av_min_curv /= n as f64;
    an_av_r /= n as f64;
    an_av_dir = an_av_dir.divided(n as f64);
    let _ = an_av_max_curv;
    if an_av_min_curv.abs() > the_toler {
        return None;
    }
    let mut a_sigma_r = 0.0;
    for i in 0..n {
        let d = an_rs[i] - an_av_r;
        a_sigma_r += d * d;
    }
    a_sigma_r = (a_sigma_r / n as f64).sqrt();
    a_sigma_r = 3.0 * a_sigma_r / (n as f64).sqrt();
    if a_sigma_r > a_tol {
        return None;
    }
    props.set_parameters(the_surf, the_u1, the_v1);
    if !props.is_curvature_defined(the_surf) {
        return None;
    }
    let a_norm = props.normal(the_surf).ok()?;
    let mut a_loc = props.value();
    let Ok(an_ax_d) = GpDir::from_xyz(&an_av_dir) else {
        return None;
    };
    let a_t = GpVec::from_xyz(&a_norm.xyz().multiplied(a_sign * an_av_r));
    a_loc.translate_vec(&a_t);
    let an_ax1 = GpAx1::new(a_loc, an_ax_d);
    let Ok(mut pos) = GpAx3::from_point_dir(*an_ax1.location(), *an_ax1.direction()) else {
        return None;
    };
    let mut an_r = an_av_r;
    if the_least_square {
        let mut a_gap = 0.0;
        if get_cyl_by_ls(&a_points, the_toler, &mut pos, &mut an_r, &mut a_gap) {
            // keep refined pos/r
        }
    }
    let Ok(cyl) = GpCylinder::new(pos, an_r) else {
        return None;
    };
    Some(Arc::new(GeomCylinder::new(cyl)))
}

/// `TryTorusSphere` (`cxx:511-613`).
fn try_torus_sphere(
    the_surf: &dyn Surface,
    circle: &GeomCircle,
    other_circle: &GeomCircle,
    param1: f64,
    param2: f64,
    a_param1_to_crv: f64,
    a_param2_to_crv: f64,
    toler: f64,
    is_try_u_major: bool,
) -> Option<Arc<dyn Surface>> {
    let r = circle.gp_circ()?.radius();
    let (iso1, iso2) = if is_try_u_major {
        (
            the_surf.v_iso_curve(param1 + (param2 - param1) / 3.0)?,
            the_surf.v_iso_curve(param1 + (param2 - param1) * 2.0 / 3.0)?,
        )
    } else {
        (
            the_surf.u_iso_curve(param1 + (param2 - param1) / 3.0)?,
            the_surf.u_iso_curve(param1 + (param2 - param1) * 2.0 / 3.0)?,
        )
    };
    let mut cf = 0.0;
    let mut cl = 0.0;
    let mut a_gap1 = 0.0;
    let mut a_gap2 = 0.0;
    let crv1 = compute_curve(
        iso1.as_ref(),
        toler,
        a_param1_to_crv,
        a_param2_to_crv,
        &mut cf,
        &mut cl,
        &mut a_gap1,
        ConvType::Target,
        occt_core::kernel::geomabs::CurveType::Circle,
    )?;
    let crv2 = compute_curve(
        iso2.as_ref(),
        toler,
        a_param1_to_crv,
        a_param2_to_crv,
        &mut cf,
        &mut cl,
        &mut a_gap2,
        ConvType::Target,
        occt_core::kernel::geomabs::CurveType::Circle,
    )?;
    let a_circle1 = crv1.gp_circ()?;
    let a_circle2 = crv2.gp_circ()?;
    let r1 = a_circle1.radius();
    let r2 = a_circle2.radius();
    if (r - r1).abs() > toler || (r - r2).abs() > toler {
        return None;
    }
    let a_pnt1 = circle.gp_circ()?.location();
    let a_pnt2 = a_circle1.location();
    let a_pnt3 = a_circle2.location();
    let d0 = a_pnt1.distance(&a_pnt2);
    let d1 = a_pnt1.distance(&a_pnt3);
    if d0 < toler || d1 < toler {
        let main_dir = other_circle.gp_circ()?.position().direction();
        let Ok(axes) = GpAx3::from_point_dir(circle.gp_circ()?.location(), main_dir) else {
            return None;
        };
        let Ok(sph) = GpSphere::new(axes, r) else {
            return None;
        };
        return Some(Arc::new(GeomSphere::new(sph)));
    }
    let mut circ = GpCirc::default();
    if !get_circle(&mut circ, &a_pnt1, &a_pnt2, &a_pnt3) {
        return None;
    }
    let a_major_r = circ.radius();
    let a_center = circ.location();
    let Ok(a_dir) = GpDir::from_xyz(
        &a_pnt1
            .coord
            .subtracted(&a_center.coord)
            .crossed(&a_pnt3.coord.subtracted(&a_center.coord)),
    ) else {
        return None;
    };
    let Ok(an_ax3) = GpAx3::from_point_dir(a_center, a_dir) else {
        return None;
    };
    let Ok(tor) = GpTorus::new(an_ax3, a_major_r, r) else {
        return None;
    };
    Some(Arc::new(GeomTorus::new(tor)))
}

/// `ComputeGap` (`cxx:617-723`).
fn compute_gap(
    the_surf: &dyn Surface,
    the_u1: f64,
    the_u2: f64,
    the_v1: f64,
    the_v2: f64,
    the_new_surf: &dyn Surface,
    the_tol: f64,
) -> f64 {
    let a_s_type = surface_type(the_new_surf);
    let a_pln = the_new_surf.gp_pln();
    let a_cyl = the_new_surf.gp_cylinder();
    let a_con = the_new_surf.gp_cone();
    let a_sphere = the_new_surf.gp_sphere();
    let a_tor = the_new_surf.gp_torus();
    match a_s_type {
        SurfaceType::Plane
        | SurfaceType::Cylinder
        | SurfaceType::Cone
        | SurfaceType::Sphere
        | SurfaceType::Torus => {}
        _ => return f64::INFINITY,
    }
    let mut a_gap = 0.0;
    let np = 21;
    let du = (the_u2 - the_u1) / (np - 1) as f64;
    let dv = (the_v2 - the_v1) / (np - 1) as f64;
    let du2 = du / 2.0;
    let dv2 = dv / 2.0;
    'outer: for j in 1..np {
        let v = the_v1 + dv * (j - 1) as f64 + dv2;
        for i in 1..np {
            let u = the_u1 + du * (i - 1) as f64 + du2;
            let p3d = the_surf.d0(u, v);
            let p3d2 = match a_s_type {
                SurfaceType::Plane => {
                    let pln = a_pln.as_ref().unwrap();
                    let (s, t) = slib::plane_parameters(&pln.position(), &p3d);
                    slib::plane_value(pln, s, t)
                }
                SurfaceType::Cylinder => {
                    let cyl = a_cyl.as_ref().unwrap();
                    let (s, t) = slib::cylinder_parameters(&cyl.position(), &p3d);
                    slib::cylinder_value(cyl, s, t)
                }
                SurfaceType::Cone => {
                    let con = a_con.as_ref().unwrap();
                    let (s, t) =
                        slib::cone_parameters(&con.position(), con.radius(), con.semi_angle, &p3d);
                    slib::cone_value(con, s, t)
                }
                SurfaceType::Sphere => {
                    let sph = a_sphere.as_ref().unwrap();
                    let (s, t) = slib::sphere_parameters(&sph.position(), &p3d);
                    slib::sphere_value(sph, s, t)
                }
                SurfaceType::Torus => {
                    let tor = a_tor.as_ref().unwrap();
                    let (s, t) = slib::torus_parameters(
                        &tor.position(),
                        tor.major_radius(),
                        tor.minor_radius(),
                        &p3d,
                    );
                    slib::torus_value(tor, s, t)
                }
                _ => the_new_surf.d0(0.0, 0.0),
            };
            let dis = p3d.distance(&p3d2);
            if dis > a_gap {
                a_gap = dis;
            }
            if a_gap > the_tol {
                break 'outer;
            }
        }
    }
    a_gap
}
