//! Shared helpers for GeomConvert_SurfToAnaSurf.

use occt_core::gp::GpLin;
use occt_core::kernel::geomabs::SurfaceType;
use occt_core::precision::CONFUSION;
use occt_core::elib::slib;

use crate::extrema_el_c::ExtremaExtElC;
use crate::projlib::surface_type;
use crate::surface::Surface;
use crate::surface_of_revolution::GeomSurfaceOfRevolution;

/// `CheckVTrimForRevSurf` (`cxx:57-113`).
pub(super) fn check_v_trim_for_rev_surf(a_rev: &GeomSurfaceOfRevolution, v1: &mut f64, v2: &mut f64) {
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

pub(super) fn compute_gap(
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
