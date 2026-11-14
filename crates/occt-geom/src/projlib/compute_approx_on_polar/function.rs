//! `Function_Value` / `ProjLib_PolarFunction`
//! (`ProjLib_ComputeApproxOnPolarSurface.cxx:144-520`).

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::elib::slib;
use occt_core::gp::{GpPnt, GpPnt2d, GpVec, GpVec2d};
use occt_core::kernel::geomabs::SurfaceType;
use occt_core::precision::{PCONFUSION, SQUARE_CONFUSION};
use occt_geom2d::curve::Curve2d;

use crate::app_cont::function::Function;
use crate::approx_same_parameter::{u_resolution, v_resolution};
use crate::curve::Curve;
use crate::extrema_surf::{ExtPs, GenLocateExtPs};
use crate::projlib::projected_curve::surface_type;
use crate::rectangular_trimmed::GeomRectangularTrimmedSurface;
use crate::surface::Surface;

use super::periodicity::compute_periodicity;

/// Working data for `Function_Value` (`cxx:aFuncStruct`).
pub(super) struct FuncStruct<'a> {
    pub surf: &'a dyn Surface,
    pub curve: &'a dyn Curve,
    pub init_curve2d: &'a dyn Curve2d,
    pub sq_proj_ort_tol: f64,
    pub tol_u: f64,
    pub tol_v: f64,
    pub period: [f64; 2],
}

/// `anOrthogSqValue` (`cxx:144-172`).
pub(super) fn an_orthog_sq_value(base: &GpPnt, surf: &dyn Surface, u: f64, v: f64) -> f64 {
    let (proj, mut su, mut sv) = {
        let (p, du, dv) = surf.d1(u, v);
        (p, du, dv)
    };
    let base_vec = GpVec::new(
        proj.x() - base.x(),
        proj.y() - base.y(),
        proj.z() - base.z(),
    );
    if su.square_magnitude() > SQUARE_CONFUSION {
        su.normalize();
    }
    if sv.square_magnitude() > SQUARE_CONFUSION {
        sv.normalize();
    }
    let a = su.dot(&base_vec);
    let b = sv.dot(&base_vec);
    a * a + b * b
}

/// `Function_Value` (`cxx:175-466`).
pub(super) fn function_value(the_u: f64, data: &FuncStruct<'_>) -> GpPnt2d {
    let mut p2d = data.init_curve2d.d0(the_u);
    let p = data.curve.d0(the_u);
    let a_surf_pnt = data.surf.d0(p2d.x(), p2d.y());
    let a_surf_pnt_dist = a_surf_pnt.square_distance(&p);

    let (uinf, usup) = data.surf.u_range();
    let (vinf, vsup) = data.surf.v_range();

    if (p2d.x() - uinf).abs() < PCONFUSION || (p2d.x() - usup).abs() < PCONFUSION {
        let a_pnt = data.surf.d0(p2d.x(), the_u);
        if a_pnt.square_distance(&p) < a_surf_pnt_dist {
            p2d = GpPnt2d::new(p2d.x(), the_u);
        }
    }
    if (p2d.y() - vinf).abs() < PCONFUSION || (p2d.y() - vsup).abs() < PCONFUSION {
        let a_pnt = data.surf.d0(the_u, p2d.y());
        if a_pnt.square_distance(&p) < a_surf_pnt_dist {
            p2d = GpPnt2d::new(the_u, p2d.y());
        }
    }

    let mut decal_u = 0i32;
    let mut decal_v = 0i32;
    let u0 = p2d.x();
    let v0 = p2d.y();
    let s_type = surface_type(data.surf);

    if !matches!(
        s_type,
        SurfaceType::BSplineSurface | SurfaceType::BezierSurface | SurfaceType::OffsetSurface
    ) {
        let (mut s, mut t);
        match s_type {
            SurfaceType::Cylinder => {
                let cy = data.surf.gp_cylinder().expect("GeomAbs_Cylinder");
                let (su, tv) = slib::cylinder_parameters(&cy.pos, &p);
                s = su;
                t = tv;
                if u0 < uinf {
                    decal_u = -(((uinf - u0) / (2.0 * PI)) as i32) - 1;
                }
                if u0 > usup {
                    decal_u = (((u0 - usup) / (2.0 * PI)) as i32) + 1;
                }
                s += decal_u as f64 * 2.0 * PI;
            }
            SurfaceType::Cone => {
                let co = data.surf.gp_cone().expect("GeomAbs_Cone");
                let (su, tv) = slib::cone_parameters(&co.pos, co.radius, co.semi_angle, &p);
                s = su;
                t = tv;
                if u0 < uinf {
                    decal_u = -(((uinf - u0) / (2.0 * PI)) as i32) - 1;
                }
                if u0 > usup {
                    decal_u = (((u0 - usup) / (2.0 * PI)) as i32) + 1;
                }
                s += decal_u as f64 * 2.0 * PI;
            }
            SurfaceType::Sphere => {
                let sp = data.surf.gp_sphere().expect("GeomAbs_Sphere");
                let (su, tv) = slib::sphere_parameters(&sp.pos, &p);
                s = su;
                t = tv;
                if u0 < uinf {
                    decal_u = -(((uinf - u0) / (2.0 * PI)) as i32) - 1;
                }
                if u0 > usup {
                    decal_u = (((u0 - usup) / (2.0 * PI)) as i32) + 1;
                }
                s += decal_u as f64 * 2.0 * PI;
                if v0 < vinf {
                    decal_v = -(((vinf - v0) / (2.0 * PI)) as i32) - 1;
                }
                if v0 > (vsup + (vsup - vinf)) {
                    decal_v = (((v0 - vsup + (vsup - vinf)) / (2.0 * PI)) as i32) + 1;
                }
                t += decal_v as f64 * 2.0 * PI;
                if 0.4 * PI < (u0 - s).abs() && (u0 - s).abs() < 1.6 * PI {
                    t = PI - t;
                    if u0 < s {
                        s -= PI;
                    } else {
                        s += PI;
                    }
                }
            }
            SurfaceType::Torus => {
                let to = data.surf.gp_torus().expect("GeomAbs_Torus");
                let (su, tv) = slib::torus_parameters(&to.pos, to.major_radius, to.minor_radius, &p);
                s = su;
                t = tv;
                if u0 < uinf {
                    decal_u = -(((uinf - u0) / (2.0 * PI)) as i32) - 1;
                }
                if u0 > usup {
                    decal_u = (((u0 - usup) / (2.0 * PI)) as i32) + 1;
                }
                if v0 < vinf {
                    decal_v = -(((vinf - v0) / (2.0 * PI)) as i32) - 1;
                }
                if v0 > vsup {
                    decal_v = (((v0 - vsup) / (2.0 * PI)) as i32) + 1;
                }
                s += decal_u as f64 * 2.0 * PI;
                t += decal_v as f64 * 2.0 * PI;
            }
            _ => panic!("Standard_NoSuchObject: ProjLib_ComputeApproxOnPolarSurface::Value"),
        }
        return GpPnt2d::new(s, t);
    }

    // Non-analytical (`cxx:327-465`).
    let uperiod = data.period[0];
    let vperiod = data.period[1];
    let mut u0 = u0;
    let mut v0 = v0;

    if u0 < uinf {
        if uperiod == 0.0 {
            u0 = uinf;
        } else {
            decal_u = ((uinf - u0) / uperiod) as i32 + 1;
            u0 += decal_u as f64 * uperiod;
        }
    }
    if u0 > usup {
        if uperiod == 0.0 {
            u0 = usup;
        } else {
            decal_u = -(((u0 - usup) / uperiod) as i32 + 1);
            u0 += decal_u as f64 * uperiod;
        }
    }
    if v0 < vinf {
        if vperiod == 0.0 {
            v0 = vinf;
        } else {
            decal_v = ((vinf - v0) / vperiod) as i32 + 1;
            v0 += decal_v as f64 * vperiod;
        }
    }
    if v0 > vsup {
        if vperiod == 0.0 {
            v0 = vsup;
        } else {
            decal_v = -(((v0 - vsup) / vperiod) as i32) - 1;
            v0 += decal_v as f64 * vperiod;
        }
    }

    let u_little = (usup - uinf) / 10.0;
    let v_little = (vsup - vinf) / 10.0;
    let u_inf_li = if (u0 - uinf) > u_little {
        u0 - u_little
    } else {
        uinf
    };
    let v_inf_li = if (v0 - vinf) > v_little {
        v0 - v_little
    } else {
        vinf
    };
    let u_sup_li = if (usup - u0) > u_little {
        u0 + u_little
    } else {
        usup
    };
    let v_sup_li = if (vsup - v0) > v_little {
        v0 + v_little
    } else {
        vsup
    };

    let basis: Arc<dyn Surface> = match s_type {
        SurfaceType::BSplineSurface | SurfaceType::BezierSurface => {
            // Load the underlying patch into a UV window (`cxx:403-414`).
            if let Some(b) = data.surf.rectangular_trimmed_basis() {
                b
            } else {
                // The adaptor itself is the patch.
                // SAFETY: we only need a temporary Arc for the window; clone via
                // `window` which copies the untrimmed basis pointer from an Arc
                // we build by wrapping evaluation on `data.surf` through a
                // windowed rectangular trim of a surface Arc.
                // Callers pass Arc surfaces into Perform; here we only have &dyn.
                // Use window on a thin Arc wrapper is not available; evaluate
                // extrema on `data.surf` with a windowed ExtPs instead when
                // Arc is unavailable.
                return function_value_local_on_ref(
                    data, &p, a_surf_pnt_dist, u0, v0, u_inf_li, u_sup_li, v_inf_li, v_sup_li,
                    decal_u, decal_v, uperiod, vperiod, p2d,
                );
            }
        }
        SurfaceType::OffsetSurface => {
            if let Some(b) = data.surf.offset_basis_surface() {
                b
            } else {
                return p2d;
            }
        }
        _ => {
            panic!(
                "ProjLib_ComputeApproxOnPolarSurface::ProjectUsingInitialCurve2d() - unknown surface type"
            );
        }
    };

    let Ok(surf_little) =
        GeomRectangularTrimmedSurface::window(basis, u_inf_li, u_sup_li, v_inf_li, v_sup_li)
    else {
        return p2d;
    };

    let mut locext = GenLocateExtPs::new(&surf_little, data.tol_u, data.tol_v);
    locext.perform_default(&p, u0, v0);
    if locext.is_done() {
        if let Some(pt) = locext.point() {
            let (u, v) = pt.parameter();
            let dist2 = an_orthog_sq_value(&p, data.surf, u, v);
            let sq = locext.square_distance().unwrap_or(f64::MAX);
            if dist2 < data.sq_proj_ort_tol && sq < a_surf_pnt_dist + SQUARE_CONFUSION {
                return GpPnt2d::new(
                    u - decal_u as f64 * uperiod,
                    v - decal_v as f64 * vperiod,
                );
            }
        }
    }

    let ext = ExtPs::with_window(
        &p,
        &surf_little,
        u_inf_li,
        u_sup_li,
        v_inf_li,
        v_sup_li,
        data.tol_u,
        data.tol_v,
    );
    if ext.is_done() && ext.nb_ext() >= 1 {
        let mut dist2_min = ext.square_distance(1);
        let mut good = 1usize;
        for i in 2..=ext.nb_ext() {
            let d = ext.square_distance(i);
            if dist2_min > d {
                dist2_min = d;
                good = i;
            }
        }
        let (u, v, _) = ext.point(good);
        let dist2 = an_orthog_sq_value(&p, data.surf, u, v);
        if dist2 < data.sq_proj_ort_tol
            && ext.square_distance(good) < a_surf_pnt_dist + SQUARE_CONFUSION
        {
            return GpPnt2d::new(
                u - decal_u as f64 * uperiod,
                v - decal_v as f64 * vperiod,
            );
        }
    }

    let _ = GpVec2d::new(0.0, 0.0);
    p2d
}

/// Local extrema walk when only `&dyn Surface` is available (no Arc basis).
fn function_value_local_on_ref(
    data: &FuncStruct<'_>,
    p: &GpPnt,
    a_surf_pnt_dist: f64,
    u0: f64,
    v0: f64,
    u_inf_li: f64,
    u_sup_li: f64,
    v_inf_li: f64,
    v_sup_li: f64,
    decal_u: i32,
    decal_v: i32,
    uperiod: f64,
    vperiod: f64,
    p2d: GpPnt2d,
) -> GpPnt2d {
    let mut locext = GenLocateExtPs::new(data.surf, data.tol_u, data.tol_v);
    locext.perform_default(p, u0, v0);
    if locext.is_done() {
        if let Some(pt) = locext.point() {
            let (u, v) = pt.parameter();
            let dist2 = an_orthog_sq_value(p, data.surf, u, v);
            let sq = locext.square_distance().unwrap_or(f64::MAX);
            if dist2 < data.sq_proj_ort_tol && sq < a_surf_pnt_dist + SQUARE_CONFUSION {
                return GpPnt2d::new(
                    u - decal_u as f64 * uperiod,
                    v - decal_v as f64 * vperiod,
                );
            }
        }
    }
    let ext = ExtPs::with_window(
        p,
        data.surf,
        u_inf_li,
        u_sup_li,
        v_inf_li,
        v_sup_li,
        data.tol_u,
        data.tol_v,
    );
    if ext.is_done() && ext.nb_ext() >= 1 {
        let mut dist2_min = ext.square_distance(1);
        let mut good = 1usize;
        for i in 2..=ext.nb_ext() {
            let d = ext.square_distance(i);
            if dist2_min > d {
                dist2_min = d;
                good = i;
            }
        }
        let (u, v, _) = ext.point(good);
        let dist2 = an_orthog_sq_value(p, data.surf, u, v);
        if dist2 < data.sq_proj_ort_tol
            && ext.square_distance(good) < a_surf_pnt_dist + SQUARE_CONFUSION
        {
            return GpPnt2d::new(
                u - decal_u as f64 * uperiod,
                v - decal_v as f64 * vperiod,
            );
        }
    }
    p2d
}

/// `ProjLib_PolarFunction` (`cxx:475-520`).
pub(super) struct PolarFunction<'a> {
    data: FuncStruct<'a>,
}

impl<'a> PolarFunction<'a> {
    pub fn new(
        curve: &'a dyn Curve,
        surf: &'a dyn Surface,
        init: &'a dyn Curve2d,
        tol3d: f64,
    ) -> Self {
        let (pu, pv) = compute_periodicity(surf);
        Self {
            data: FuncStruct {
                surf,
                curve,
                init_curve2d: init,
                sq_proj_ort_tol: 10000.0 * tol3d * tol3d,
                tol_u: u_resolution(surf, tol3d),
                tol_v: v_resolution(surf, tol3d),
                period: [pu, pv],
            },
        }
    }
}

impl Function for PolarFunction<'_> {
    fn get_number_of_points(&self) -> (i32, i32) {
        (0, 1)
    }

    fn first_parameter(&self) -> f64 {
        self.data.curve.first_parameter()
    }

    fn last_parameter(&self) -> f64 {
        self.data.curve.last_parameter()
    }

    fn value(&self, the_u: f64, the_pnt2d: &mut [GpPnt2d], _the_pnt: &mut [GpPnt]) -> bool {
        if !the_pnt2d.is_empty() {
            the_pnt2d[0] = function_value(the_u, &self.data);
        }
        true
    }

    fn d1(&self, _the_u: f64, _the_vec2d: &mut [GpVec2d], _the_vec: &mut [GpVec]) -> bool {
        false
    }
}
