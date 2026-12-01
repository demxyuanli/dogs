//! Elementary Surfaces Library. Source: `ElSLib.hxx`
use std::f64::consts::PI;

use crate::gp::{
    GpAx2, GpAx3, GpCirc, GpCone, GpCylinder, GpDir, GpLin, GpPln, GpPnt, GpSphere, GpTorus, GpTrsf,
    GpVec, GpXyz,
};
use occt_foundation::precision::{COMPUTATIONAL, REAL_SMALL};

fn pt_add2(o: &crate::gp::GpXyz, a: &crate::gp::GpXyz, sa: f64, b: &crate::gp::GpXyz, sb: f64) -> GpPnt {
    GpPnt::from_xyz(&o.added(&a.multiplied(sa)).added(&b.multiplied(sb)))
}
fn pt_add3(
    o: &crate::gp::GpXyz,
    a: &crate::gp::GpXyz,
    sa: f64,
    b: &crate::gp::GpXyz,
    sb: f64,
    c: &crate::gp::GpXyz,
    sc: f64,
) -> GpPnt {
    // `ElSLib::SphereD0` (`ElSLib.cxx:623-625`) sums the three basis products
    // first and adds the location last: `A1*X + A2*Y + A3*Z + PLoc`. Adding the
    // origin first is algebraically equal but rounds differently.
    GpPnt::from_xyz(
        &a.multiplied(sa)
            .added(&b.multiplied(sb))
            .added(&c.multiplied(sc))
            .added(o),
    )
}

/// `ElSLib.cxx:37-57` `normalizeAngle`.
///
/// `NEGATIVE_RESOLUTION` is `-Precision::Computational()` = `-DBL_EPSILON`
/// (`Precision.hxx:192`), **not** `Precision::Resolution()`: a projected `y/x`
/// of `-1.3e-14` (a point on a periodic surface's seam meridian, where `atan2`
/// sees a few-ULP-negative `y`) is wrapped to `~2*PI` by OCCT but left negative
/// and clipped to `0.` by a `1e-12` threshold. That clips the four `getLine`
/// probes of a seam edge onto one meridian and turns the pcurve into a
/// `Geom2d_Line` (IGES 110) where OCCT writes a `Geom2d_BSplineCurve` (126).
///
/// The upper test is `PIPI * (1.0 + gp::Resolution())` (`ElSLib.cxx:50`) with
/// `gp::Resolution() == RealSmall() == DBL_MIN` (`gp.hxx:60`), so the factor is
/// exactly `1.0` and the loop wraps everything strictly above `2*PI`.
fn normalize_angle(mut u: f64) -> f64 {
    let two_pi = 2.0 * PI;
    while u < -COMPUTATIONAL {
        u += two_pi;
    }
    while u > two_pi * (1.0 + REAL_SMALL) {
        u -= two_pi;
    }
    if u < 0.0 {
        0.0
    } else {
        u
    }
}

fn to_local(pos: &GpAx3, p: &GpPnt) -> GpPnt {
    let mut t = GpTrsf::identity();
    t.set_transformation(pos);
    p.transformed(&t)
}

pub fn plane_value(pl: &GpPln, u: f64, v: f64) -> GpPnt {
    pt_add2(
        &pl.location().coord,
        pl.pos.x_direction().xyz(),
        u,
        pl.pos.y_direction().xyz(),
        v,
    )
}
pub fn plane_d1(pl: &GpPln, u: f64, v: f64) -> (GpPnt, GpVec, GpVec) {
    (
        plane_value(pl, u, v),
        GpVec::from_xyz(pl.pos.x_direction().xyz()),
        GpVec::from_xyz(pl.pos.y_direction().xyz()),
    )
}

/// `ElSLib::PlaneParameters`.
pub fn plane_parameters(pos: &GpAx3, p: &GpPnt) -> (f64, f64) {
    let loc = to_local(pos, p);
    (loc.x(), loc.y())
}

pub fn cylinder_value(cy: &GpCylinder, u: f64, v: f64) -> GpPnt {
    let r = cy.radius;
    pt_add3(
        &cy.location().coord,
        cy.pos.x_direction().xyz(),
        r * u.cos(),
        cy.pos.y_direction().xyz(),
        r * u.sin(),
        cy.pos.direction().xyz(),
        v,
    )
}

/// `ElSLib::CylinderParameters`.
pub fn cylinder_parameters(pos: &GpAx3, p: &GpPnt) -> (f64, f64) {
    let loc = to_local(pos, p);
    (normalize_angle(loc.y().atan2(loc.x())), loc.z())
}

pub fn cone_value(co: &GpCone, u: f64, v: f64) -> GpPnt {
    let r = co.radius;
    let a = co.semi_angle;
    let r0 = r + v * a.sin();
    let z0 = v * a.cos();
    // STEP/OCCT convention (ElSLib::ConeValue): v=0 is the placement plane
    // (radius = RefRadius), the apex is RefRadius/tan(semi_angle) below it
    // along the axis (`gp_Cone::Apex()`, `gp_Cone.hxx:105-111`).
    pt_add3(
        &co.location().coord,
        co.pos.x_direction().xyz(),
        r0 * u.cos(),
        co.pos.y_direction().xyz(),
        r0 * u.sin(),
        co.pos.direction().xyz(),
        z0,
    )
}

/// `ElSLib::ConeParameters` (`ElSLib.cxx:1573-1611`).
///
/// The apex guard is `|x| < gp::Resolution() && |y| < gp::Resolution()`
/// (`ElSLib.cxx:1586`) with `gp::Resolution() == RealSmall() == DBL_MIN`, i.e.
/// "exactly on the axis". A `1e-12` window would swallow points off the axis.
pub fn cone_parameters(pos: &GpAx3, radius: f64, s_angle: f64, p: &GpPnt) -> (f64, f64) {
    let loc = to_local(pos, p);
    let mut u = if loc.x().abs() < REAL_SMALL && loc.y().abs() < REAL_SMALL {
        0.0
    } else if -radius > loc.z() * s_angle.tan() {
        (-loc.y()).atan2(-loc.x())
    } else {
        loc.y().atan2(loc.x())
    };
    u = normalize_angle(u);
    let v = s_angle.sin() * (loc.x() * u.cos() + loc.y() * u.sin() - radius)
        + s_angle.cos() * loc.z();
    (u, v)
}

pub fn sphere_value(s: &GpSphere, u: f64, v: f64) -> GpPnt {
    let r = s.radius;
    let x = r * v.cos() * u.cos();
    let y = r * v.cos() * u.sin();
    let z = r * v.sin();
    pt_add3(
        &s.location().coord,
        s.pos.x_direction().xyz(),
        x,
        s.pos.y_direction().xyz(),
        y,
        s.pos.direction().xyz(),
        z,
    )
}

/// `ElSLib::SphereParameters` (`ElSLib.cxx:1615-1646`).
///
/// The pole guard is `l < gp::Resolution()` (`ElSLib.cxx:1627`) with
/// `gp::Resolution() == RealSmall() == DBL_MIN`: only a point *exactly* on the
/// axis takes the `U = 0` branch. With a `1e-12` window, a pole vertex whose
/// `l` is a few `1e-16` (the usual case - the 3D point comes from `cos(3*PI/2)`,
/// not from an exact zero) is forced to `U = 0` instead of OCCT's
/// `atan2(y, x) = PI` feed into `normalizeAngle`.
pub fn sphere_parameters(pos: &GpAx3, p: &GpPnt) -> (f64, f64) {
    let loc = to_local(pos, p);
    let l = (loc.x() * loc.x() + loc.y() * loc.y()).sqrt();
    if l < REAL_SMALL {
        let v = if loc.z() > 0.0 {
            std::f64::consts::FRAC_PI_2
        } else {
            -std::f64::consts::FRAC_PI_2
        };
        (0.0, v)
    } else {
        (normalize_angle(loc.y().atan2(loc.x())), (loc.z() / l).atan())
    }
}

pub fn torus_value(t: &GpTorus, u: f64, v: f64) -> GpPnt {
    let maj_r = t.major_radius;
    let min_r = t.minor_radius;
    let r0 = maj_r + min_r * v.cos();
    pt_add3(
        &t.location().coord,
        t.pos.x_direction().xyz(),
        r0 * u.cos(),
        t.pos.y_direction().xyz(),
        r0 * u.sin(),
        t.pos.direction().xyz(),
        min_r * v.sin(),
    )
}

/// `ElSLib::TorusParameters` (`ElSLib.cxx:1649-1701`).
///
/// The `V` branch is `dx.AngleWithRef(dP, dx ^ DZ)` on the *normalized*
/// `dPV` (`ElSLib.cxx:1688-1699`), guarded by `aMag <= gp::Resolution()`.
/// It must not be folded into a closed form: `AngleWithRef` goes through
/// `acos`/`asin` of the rounded normalized components, so a point that is
/// mathematically on the torus at `V = PI` comes out a few ULP *below* `PI`.
/// `BndLib::Add(gp_Torus)` then reads `floor(VMin / (PI/4))`
/// (`BndLib.cxx:1559-1562`), so that residue changes the sampled
/// cross-section ring set.
pub fn torus_parameters(pos: &GpAx3, major: f64, minor: f64, p: &GpPnt) -> (f64, f64) {
    let loc = to_local(pos, p);
    let mut u = loc.y().atan2(loc.x());
    if major < minor {
        let cosu = u.cos();
        let sinu = u.sin();
        let z2 = loc.z() * loc.z();
        let min_r2 = minor * minor;
        let xm = loc.x() - major * cosu;
        let ym = loc.y() - major * sinu;
        let xp = loc.x() + major * cosu;
        let yp = loc.y() + major * sinu;
        let d1 = (xm * xm + ym * ym + z2 - min_r2).abs();
        let d2 = (xp * xp + yp * yp + z2 - min_r2).abs();
        if d2 < d1 {
            u += PI;
        }
    }
    u = normalize_angle(u);
    // `ElSLib.cxx:1686-1699`.
    let cosu = u.cos();
    let sinu = u.sin();
    let dx = GpDir::from_xyz(&GpXyz::new(cosu, sinu, 0.0)).unwrap_or_else(|_| *pos.x_direction());
    let dpv = GpVec::new(loc.x() - major * cosu, loc.y() - major * sinu, loc.z());
    let mag = dpv.magnitude();
    let mut v = if mag <= REAL_SMALL {
        0.0
    } else {
        let d_p = GpDir::from_vec(&dpv).unwrap_or(dx);
        let dz = GpDir::from_xyz(&GpXyz::new(0.0, 0.0, 1.0)).unwrap_or(dx);
        let vref = dx.crossed(&dz).unwrap_or(dx);
        let vv = dx.angle_with_ref(&d_p, &vref);
        if std::env::var("DBG_TORPAR").is_ok() {
            let cross = dx.xyz().crossed(&d_p.xyz());
            eprintln!(
                "TORPAR loc=({:.17},{:.17},{:.17}) u={u:.17} cu={cosu:.17e} su={sinu:.17e} dpv=({:.17e},{:.17e},{:.17e}) mag={mag:.17e} dot={:.17e} cr={:.17e} v={vv:.17}",
                loc.x(),
                loc.y(),
                loc.z(),
                dpv.x(),
                dpv.y(),
                dpv.z(),
                dx.xyz().dot(&d_p.xyz()),
                cross.modulus()
            );
        }
        vv
    };
    v = normalize_angle(v);
    (u, v)
}

/// `ElSLib::SphereUIso` (`ElSLib.cxx:1738`).
pub fn sphere_u_iso(pos: &GpAx3, radius: f64, u: f64) -> GpCirc {
    let dx = GpVec::from_xyz(pos.x_direction().xyz());
    let dy = GpVec::from_xyz(pos.y_direction().xyz());
    let (su, cu) = u.sin_cos();
    let cx_vec = dx.multiplied_scalar(cu).added(&dy.multiplied_scalar(su));
    let cx = GpDir::from_vec(&cx_vec).unwrap_or_else(|_| *pos.x_direction());
    let n = cx.crossed(&pos.direction()).unwrap_or_else(|_| pos.direction());
    let axes = GpAx2::new(pos.location(), n, cx).unwrap_or_else(|_| pos.ax2());
    GpCirc::new(axes, radius)
}

/// `ElSLib::SphereVIso` (`ElSLib.cxx:1815`).
pub fn sphere_v_iso(pos: &GpAx3, radius: f64, v: f64) -> GpCirc {
    let mut axes = pos.ax2();
    let ve = GpVec::from_xyz(pos.direction().xyz()).multiplied_scalar(radius * v.sin());
    axes.set_location(axes.location().translated_vec(&ve));
    let mut r = radius * v.cos();
    if r < 0.0 {
        axes.set_direction(axes.direction().reversed());
        r = -r;
    }
    GpCirc::new(axes, r)
}

/// `ElSLib::TorusUIso` (`ElSLib.cxx:1751-1765`).
pub fn torus_u_iso(pos: &GpAx3, major: f64, minor: f64, u: f64) -> GpCirc {
    let dx = GpVec::from_xyz(pos.x_direction().xyz());
    let dy = GpVec::from_xyz(pos.y_direction().xyz());
    let (su, cu) = u.sin_cos();
    let cx_vec = dx.multiplied_scalar(cu).added(&dy.multiplied_scalar(su));
    let cx = GpDir::from_vec(&cx_vec).unwrap_or_else(|_| *pos.x_direction());
    let n = cx.crossed(&pos.direction()).unwrap_or_else(|_| pos.direction());
    let mut axes = GpAx2::new(pos.location(), n, cx).unwrap_or_else(|_| pos.ax2());
    let ve = GpVec::from_xyz(cx.xyz()).multiplied_scalar(major);
    axes.set_location(axes.location().translated_vec(&ve));
    GpCirc::new(axes, minor)
}

/// `ElSLib::TorusVIso` (`ElSLib.cxx:1836-1853`).
pub fn torus_v_iso(pos: &GpAx3, major: f64, minor: f64, v: f64) -> GpCirc {
    let mut axes = pos.ax2();
    let ve = GpVec::from_xyz(pos.direction().xyz()).multiplied_scalar(minor * v.sin());
    axes.set_location(axes.location().translated_vec(&ve));
    let mut r = major + minor * v.cos();
    if r < 0.0 {
        let x = axes.x_direction().reversed();
        axes = GpAx2::new(axes.location(), axes.direction(), x).unwrap_or(axes);
        r = -r;
    }
    GpCirc::new(axes, r)
}

/// `ElSLib::CylinderVIso` (`ElSLib.cxx:1781-1788`).
pub fn cylinder_v_iso(pos: &GpAx3, radius: f64, v: f64) -> GpCirc {
    let mut axes = pos.ax2();
    let ve = GpVec::from_xyz(pos.direction().xyz()).multiplied_scalar(v);
    axes.set_location(axes.location().translated_vec(&ve));
    GpCirc::new(axes, radius)
}

/// `ElSLib::PlaneUIso` (`ElSLib.cxx:1705-1712`).
pub fn plane_u_iso(pos: &GpAx3, u: f64) -> GpLin {
    let ve = GpVec::from_xyz(pos.x_direction().xyz()).multiplied_scalar(u);
    let loc = pos.location().translated_vec(&ve);
    GpLin::from_pnt_dir(loc, *pos.y_direction())
}

/// `ElSLib::CylinderUIso` (`ElSLib.cxx:1716-1723`).
pub fn cylinder_u_iso(pos: &GpAx3, radius: f64, u: f64) -> GpLin {
    let cy = GpCylinder {
        pos: *pos,
        radius,
    };
    let p = cylinder_value(&cy, u, 0.0);
    GpLin::from_pnt_dir(p, pos.direction())
}

/// `ElSLib::ConeUIso` (`ElSLib.cxx:1727-1733`).
pub fn cone_u_iso(pos: &GpAx3, radius: f64, s_angle: f64, u: f64) -> GpLin {
    let co = GpCone {
        pos: *pos,
        radius,
        semi_angle: s_angle,
    };
    let p = cone_value(&co, u, 0.0);
    let (su, cu) = u.sin_cos();
    let sa = s_angle.sin();
    let ca = s_angle.cos();
    let dv = GpVec::from_xyz(
        &pos.x_direction()
            .xyz()
            .multiplied(sa * cu)
            .added(&pos.y_direction().xyz().multiplied(sa * su))
            .added(&pos.direction().xyz().multiplied(ca)),
    );
    let dir = GpDir::from_vec(&dv).unwrap_or(pos.direction());
    GpLin::from_pnt_dir(p, dir)
}

/// `ElSLib::ConeVIso` (`ElSLib.cxx:1793-1810`).
pub fn cone_v_iso(pos: &GpAx3, radius: f64, s_angle: f64, v: f64) -> GpCirc {
    let mut axes = *pos;
    let ve = GpVec::from_xyz(pos.direction().xyz()).multiplied_scalar(v * s_angle.cos());
    axes.set_location(axes.location().translated_vec(&ve));
    let mut r = radius + v * s_angle.sin();
    if r < 0.0 {
        // OCCT `XReverse` then `YReverse` (`gp_Ax3.hxx:125-128`) reverse vx
        // and vy independently. `GpAx3::x_reverse`/`y_reverse` currently reverse
        // both axes and would cancel here.
        axes.vxdir.reverse();
        axes.vydir.reverse();
        r = -r;
    }
    GpCirc::new(axes.ax2(), r)
}
