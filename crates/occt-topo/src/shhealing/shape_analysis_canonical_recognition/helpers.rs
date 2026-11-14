//! Static helpers of `ShapeAnalysis_CanonicalRecognition.cxx` (`cxx:987-1446`).

use occt_core::elib::slib;
use occt_core::gp::{GpAx1, GpAx2, GpAx3, GpCone, GpCylinder, GpDir, GpLin, GpPln, GpPnt, GpSphere, GpVec, GpXyz};
use occt_core::kernel::geomabs::{CurveType, SurfaceType};
use occt_core::precision::{CONFUSION, INFINITE};
use occt_geom::{Curve, Surface};

/// `GetNbPars(GeomAbs_CurveType)` (`cxx:990-1010`).
pub(crate) fn get_nb_pars_curve(target: CurveType) -> usize {
    match target {
        CurveType::Line => 0,
        CurveType::Circle => 1,
        CurveType::Ellipse => 2,
        _ => 0,
    }
}

/// `GetNbPars(GeomAbs_SurfaceType)` (`cxx:1014-1035`).
pub(crate) fn get_nb_pars_surf(target: SurfaceType) -> usize {
    match target {
        SurfaceType::Plane => 0,
        SurfaceType::Cylinder | SurfaceType::Sphere => 1,
        SurfaceType::Cone => 2,
        _ => 0,
    }
}

/// Curve target match for `SetConicParameters` / `GetCurve` type checks.
pub(crate) fn curve_matches_target(c: &dyn Curve, target: CurveType) -> bool {
    match target {
        CurveType::Line => c.gp_line().is_some(),
        CurveType::Circle => c.gp_circ().is_some(),
        CurveType::Ellipse => c.gp_ellipse().is_some(),
        _ => false,
    }
}

/// Surface target match for `SetSurfParams` / analytic convert type checks.
pub(crate) fn surf_matches_target(s: &dyn Surface, target: SurfaceType) -> bool {
    match target {
        SurfaceType::Plane => s.gp_pln().is_some(),
        SurfaceType::Cylinder => s.gp_cylinder().is_some(),
        SurfaceType::Cone => s.gp_cone().is_some(),
        SurfaceType::Sphere => s.gp_sphere().is_some(),
        _ => false,
    }
}

/// `SetConicParameters` (`cxx:1039-1077`).
pub(crate) fn set_conic_parameters(
    target: CurveType,
    conic: &dyn Curve,
    pos: &mut GpAx2,
    params: &mut [f64],
) -> bool {
    if !curve_matches_target(conic, target) {
        return false;
    }
    match target {
        CurveType::Line => {
            let Some(lin) = conic.gp_line() else {
                return false;
            };
            let ax1 = lin.position();
            *pos = GpAx2::from_axis(*ax1.location(), *ax1.direction());
            true
        }
        CurveType::Circle => {
            let Some(circ) = conic.gp_circ() else {
                return false;
            };
            *pos = circ.position().clone();
            if !params.is_empty() {
                params[0] = circ.radius();
            }
            true
        }
        CurveType::Ellipse => {
            let Some(elips) = conic.gp_ellipse() else {
                return false;
            };
            *pos = elips.position().clone();
            if params.len() >= 2 {
                params[0] = elips.major_radius();
                params[1] = elips.minor_radius();
            }
            true
        }
        _ => false,
    }
}

/// `CompareConicParams` (`cxx:1081-1110`).
pub(crate) fn compare_conic_params(
    target: CurveType,
    tol: f64,
    ref_pos: &GpAx2,
    ref_params: &[f64],
    pos: &GpAx2,
    params: &[f64],
) -> bool {
    let nb = get_nb_pars_curve(target);
    for i in 0..nb {
        if (ref_params[i] - params[i]).abs() > tol {
            return false;
        }
    }
    let ang_tol = tol / (2.0 * std::f64::consts::PI);
    let mut lin_tol = tol;
    if target == CurveType::Line {
        lin_tol = INFINITE;
    }
    let a_ref = ref_pos.axis();
    let an_ax1 = pos.axis();
    let an_ax1_rev = an_ax1.reversed();
    a_ref.is_coaxial_tol(&an_ax1, ang_tol, lin_tol)
        || a_ref.is_coaxial_tol(&an_ax1_rev, ang_tol, lin_tol)
}

/// `SetSurfParams` (`cxx:1114-1165`).
pub(crate) fn set_surf_params(
    target: SurfaceType,
    elem: &dyn Surface,
    pos: &mut GpAx3,
    params: &mut [f64],
) -> bool {
    if !surf_matches_target(elem, target) {
        return false;
    }
    let nb = get_nb_pars_surf(target);
    if params.len() < nb {
        return false;
    }
    match target {
        SurfaceType::Plane => {
            let Some(pln) = elem.gp_pln() else {
                return false;
            };
            *pos = pln.position().clone();
            true
        }
        SurfaceType::Cylinder => {
            let Some(cyl) = elem.gp_cylinder() else {
                return false;
            };
            *pos = cyl.position().clone();
            params[0] = cyl.radius();
            true
        }
        SurfaceType::Cone => {
            let Some(con) = elem.gp_cone() else {
                return false;
            };
            *pos = con.position().clone();
            params[0] = con.semi_angle();
            params[1] = con.radius();
            true
        }
        SurfaceType::Sphere => {
            let Some(sph) = elem.gp_sphere() else {
                return false;
            };
            *pos = sph.position().clone();
            params[0] = sph.radius();
            true
        }
        _ => false,
    }
}

/// `CompareSurfParams` (`cxx:1169-1215`).
pub(crate) fn compare_surf_params(
    target: SurfaceType,
    tol: f64,
    ref_pos: &GpAx3,
    ref_params: &[f64],
    pos: &GpAx3,
    params: &[f64],
) -> bool {
    if target != SurfaceType::Plane {
        if (ref_params[0] - params[0]).abs() > tol {
            return false;
        }
    }
    if target == SurfaceType::Sphere {
        let a_ref_loc = ref_pos.location();
        let a_loc = pos.location();
        return a_ref_loc.square_distance(&a_loc) <= tol * tol;
    }
    let ang_tol = tol / (2.0 * std::f64::consts::PI);
    let mut lin_tol = tol;
    if target == SurfaceType::Cylinder || target == SurfaceType::Cone {
        lin_tol = INFINITE;
    }
    let a_ref = ref_pos.axis();
    let an_ax1 = pos.axis();
    let an_ax1_rev = an_ax1.reversed();
    if !(a_ref.is_coaxial_tol(&an_ax1, ang_tol, lin_tol)
        || a_ref.is_coaxial_tol(&an_ax1_rev, ang_tol, lin_tol))
    {
        return false;
    }
    if target == SurfaceType::Cone {
        // Rust `GpCone::new(pos, radius, semi_angle)`; OCCT params are
        // (1)=SemiAngle, (2)=RefRadius.
        let Ok(a_ref_cone) = GpCone::new(ref_pos.clone(), ref_params[1], ref_params[0]) else {
            return false;
        };
        let Ok(a_cone) = GpCone::new(pos.clone(), params[1], params[0]) else {
            return false;
        };
        let a_ref_apex = a_ref_cone.apex();
        let an_apex = a_cone.apex();
        return a_ref_apex.square_distance(&an_apex) <= tol * tol;
    }
    true
}

/// `DeviationSurfParams` (`cxx:1219-1245`).
pub(crate) fn deviation_surf_params(
    target: SurfaceType,
    ref_pos: &GpAx3,
    ref_params: &[f64],
    pos: &GpAx3,
    params: &[f64],
) -> f64 {
    let mut a_dev = 0.0;
    if target != SurfaceType::Plane {
        a_dev = (ref_params[0] - params[0]).abs();
    }
    if target == SurfaceType::Sphere {
        let a_ref_loc = ref_pos.location();
        let a_loc = pos.location();
        a_dev += a_ref_loc.distance(&a_loc);
    } else {
        let a_ref_dir = ref_pos.direction();
        let a_dir = pos.direction();
        let an_ang_dev = 1.0 - a_ref_dir.xyz().dot(a_dir.xyz()).abs();
        a_dev += an_ang_dev;
    }
    a_dev
}

/// `GetLSGap` (`cxx:1317-1364`).
pub(crate) fn get_ls_gap(
    points: &[GpXyz],
    target: SurfaceType,
    pos: &GpAx3,
    params: &[f64],
) -> f64 {
    let mut a_gap = 0.0;
    let a_loc = pos.location().coord;
    let a_dir = GpVec::from_xyz(pos.direction().xyz());
    if target == SurfaceType::Sphere {
        let an_r = params[0];
        for p in points {
            let a_d = GpXyz::new(p.x() - a_loc.x(), p.y() - a_loc.y(), p.z() - a_loc.z());
            a_gap = f64::max(a_gap, (a_d.modulus() - an_r).abs());
        }
    } else if target == SurfaceType::Cylinder {
        let an_r = params[0];
        for p in points {
            let a_d = GpVec::new(p.x() - a_loc.x(), p.y() - a_loc.y(), p.z() - a_loc.z());
            let crossed = a_d.crossed(&a_dir);
            a_gap = f64::max(a_gap, (crossed.magnitude() - an_r).abs());
        }
    } else if target == SurfaceType::Cone {
        let an_ang = params[0];
        let an_r = params[1];
        for p in points {
            let a_pi = GpPnt::new(p.x(), p.y(), p.z());
            let (u, v) = slib::cone_parameters(pos, an_r, an_ang, &a_pi);
            let Ok(a_cone) = GpCone::new(pos.clone(), an_r, an_ang) else {
                continue;
            };
            let a_pp = slib::cone_value(&a_cone, u, v);
            a_gap = f64::max(a_gap, a_pi.square_distance(&a_pp));
        }
        a_gap = f64::sqrt(a_gap);
    }
    a_gap
}

/// `FillSolverData` (`cxx:1368-1426`).
pub(crate) fn fill_solver_data(
    target: SurfaceType,
    pos: &GpAx3,
    params: &[f64],
    start: &mut [f64],
    f_bnd: &mut [f64],
    l_bnd: &mut [f64],
    rel_dev: f64,
) {
    if target == SurfaceType::Sphere || target == SurfaceType::Cylinder {
        start[0] = pos.location().x();
        start[1] = pos.location().y();
        start[2] = pos.location().z();
        start[3] = params[0];
        let a_dr = rel_dev * params[0];
        let a_dxyz = a_dr;
        for i in 0..3 {
            f_bnd[i] = start[i] - a_dxyz;
            l_bnd[i] = start[i] + a_dxyz;
        }
        f_bnd[3] = start[3] - a_dr;
        l_bnd[3] = start[3] + a_dr;
    }
    if target == SurfaceType::Cone {
        start[0] = pos.location().x();
        start[1] = pos.location().y();
        start[2] = pos.location().z();
        start[3] = params[0];
        start[4] = params[1];
        let mut a_dr = rel_dev * params[1];
        if a_dr < CONFUSION {
            a_dr = 0.1;
        }
        let a_dxyz = a_dr;
        let a_dang = rel_dev * params[0].abs();
        for i in 0..3 {
            f_bnd[i] = start[i] - a_dxyz;
            l_bnd[i] = start[i] + a_dxyz;
        }
        if params[0] >= 0.0 {
            f_bnd[3] = start[3] - a_dang;
            l_bnd[3] = (std::f64::consts::FRAC_PI_2).min(start[3] + a_dr);
        } else {
            f_bnd[3] = (-std::f64::consts::FRAC_PI_2).max(start[3] - a_dang);
            l_bnd[3] = start[3] + a_dang;
        }
        f_bnd[4] = start[4] - a_dr;
        l_bnd[4] = start[4] + a_dr;
    }
}

/// `SetCanonicParameters` (`cxx:1430-1446`).
pub(crate) fn set_canonic_parameters(
    target: SurfaceType,
    sol: &[f64],
    pos: &mut GpAx3,
    params: &mut [f64],
) {
    let a_loc = GpPnt::new(sol[0], sol[1], sol[2]);
    pos.set_location(a_loc);
    if target == SurfaceType::Sphere || target == SurfaceType::Cylinder {
        params[0] = sol[3];
    } else if target == SurfaceType::Cone {
        params[0] = sol[3];
        params[1] = sol[4];
    }
}

/// Plane wrapper helper for IsPlane result packing.
pub(crate) fn pln_from_ax3(pos: GpAx3) -> GpPln {
    GpPln::new(pos)
}

/// Cylinder wrapper helper.
pub(crate) fn cyl_from_params(pos: GpAx3, radius: f64) -> Option<GpCylinder> {
    GpCylinder::new(pos, radius).ok()
}

/// Cone wrapper helper (`radius`, then `semi_angle` for the Rust ctor).
pub(crate) fn cone_from_params(pos: GpAx3, ang: f64, radius: f64) -> Option<GpCone> {
    GpCone::new(pos, radius, ang).ok()
}

/// Sphere wrapper helper.
pub(crate) fn sph_from_params(pos: GpAx3, radius: f64) -> Option<GpSphere> {
    GpSphere::new(pos, radius).ok()
}

/// Line from Ax2 axis (`IsLine` result).
pub(crate) fn lin_from_ax2(pos: &GpAx2) -> GpLin {
    GpLin::new(pos.axis().clone())
}
