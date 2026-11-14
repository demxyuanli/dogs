//! Cylinder / cone conversion arms of GeomConvert_SurfToAnaSurf.

use std::f64::consts::PI;
use std::sync::Arc;

use occt_core::gp::{GpAx1, GpAx3, GpCone, GpCylinder, GpDir, GpPnt, GpVec, GpXyz};
use occt_core::precision::CONFUSION;
use occt_math::MathVector;

use crate::circle::GeomCircle;
use crate::cone::GeomCone;
use crate::curve::Curve;
use crate::cylinder::GeomCylinder;
use crate::surface::Surface;

use crate::geom_lprop::SlProps;

use super::super::curve_to_ana_curve::compute_curve;
use super::super::ConvType;
use super::super::func_ls_dist::FuncCylinderLSDist;
use super::super::pso_powell_ls::pso_powell_perform;

pub(super) fn try_cylinder_cone(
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
pub(super) fn try_cylinder_by_gauss_field(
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
