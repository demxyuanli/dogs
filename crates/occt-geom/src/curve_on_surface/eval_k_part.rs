//! `Adaptor3d_CurveOnSurface::EvalKPart` (`cxx:1552-1733`).
//!
//! Builds the type-table cache that `GetType` / `Line` / `Circle` / `Ellipse` /
//! `Hyperbola` / `Parabola` / `Bezier` / `BSpline` and the `EvalD0`/`D1`/`D2`
//! fast paths read. Plane arm: `myType = CTy` (`cxx:1560`). Iso arm: a 2D line
//! parallel to `DX2d`/`DY2d` on a sphere/cylinder/cone/torus.

use std::sync::Arc;

use occt_core::elib::{clib, slib};
use occt_core::gp::{
    GpAx1, GpAx2, GpCirc, GpDir, GpDir2d, GpElips, GpHypr, GpLin, GpParab, GpPln, GpVec,
};
use occt_core::precision::{ANGULAR, PCONFUSION};
use occt_geom2d::curve::Curve2d;

use crate::curve::Curve;
use crate::surface::Surface;

/// Cached elementary image of a pcurve (`myCirc` / `myLin` plus the on-demand
/// plane conics and pole-lifted Bezier/BSpline).
#[derive(Default, Clone)]
pub(super) struct KPart {
    pub(super) circ: Option<GpCirc>,
    pub(super) lin: Option<GpLin>,
    pub(super) elips: Option<GpElips>,
    pub(super) parab: Option<GpParab>,
    pub(super) hypr: Option<GpHypr>,
    /// Plane-lifted poles (`Bezier` `cxx:1458-1485` / `BSpline` `cxx:1489-1520`).
    pub(super) poles: Option<Arc<dyn Curve>>,
}

/// `Adaptor3d_CurveOnSurface::EvalKPart` reverse of a classified circle
/// (`cxx:1597-1602` and the same `SetDirection` pattern on every iso Circle).
fn reverse_kpart_circ(circ: &mut GpCirc) {
    let mut ax = circ.position();
    ax.set_direction(ax.direction().reversed());
    circ.set_position(&ax);
}

/// `to3d(Pl, Circ2d)` (`Adaptor3d_CurveOnSurface.cxx:57-83`).
fn circ2d_to3d_on_plane(pl: &GpPln, c: &occt_core::gp::GpCirc2d) -> Option<GpCirc> {
    let loc = c.position().location();
    let p = slib::plane_value(pl, loc.x(), loc.y());
    let vx2 = *c.position().x_direction();
    let vy2 = *c.position().y_direction();
    let vx = GpVec::from_xyz(
        &pl.pos
            .x_direction()
            .xyz()
            .multiplied(vx2.x)
            .added(&pl.pos.y_direction().xyz().multiplied(vx2.y)),
    );
    let vy = GpVec::from_xyz(
        &pl.pos
            .x_direction()
            .xyz()
            .multiplied(vy2.x)
            .added(&pl.pos.y_direction().xyz().multiplied(vy2.y)),
    );
    let n = vx.crossed(&vy);
    let xd = GpDir::from_vec(&vx).ok()?;
    let nd = GpDir::from_vec(&n).ok()?;
    let ax = GpAx2::new(p, nd, xd).ok()?;
    Some(GpCirc::new(ax, c.radius()))
}

/// Rotate a V-iso circle by the 2d line U (`cxx:1594-1596`).
fn rotate_iso_v(circ: &mut GpCirc, axis: &occt_core::gp::GpAx3, u: f64) {
    let drev = axis
        .x_direction()
        .crossed(axis.y_direction())
        .unwrap_or(*axis.x_direction());
    let axe = GpAx1::new(axis.location(), drev);
    circ.rotate(&axe, u);
}

/// `EvalKPart` plane arm (`cxx:1558-1577`): `myType = CTy` (`cxx:1560`).
fn plane_k_part(pc: &dyn Curve2d, surf: &dyn Surface, pl: &GpPln) -> KPart {
    let mut k = KPart::default();
    if let Some(c2) = pc.gp_circ2d() {
        k.circ = circ2d_to3d_on_plane(pl, &c2);
    } else if pc.is_line() {
        let (uv, duv) = pc.d1(0.0);
        let (p, d1u, d1v) = surf.d1(uv.x(), uv.y());
        let v = GpVec::zero().set_linear_form_2(duv.x(), &d1u, duv.y(), &d1v);
        if let Ok(dir) = GpDir::from_vec(&v) {
            k.lin = Some(GpLin::from_pnt_dir(p, dir));
        }
    } else if let Some(e2) = pc.gp_elips2d() {
        // `Ellipse()` (`cxx:1399-1402`).
        k.elips = clib::to_3d_elips(&pl.pos.ax2(), &e2).ok();
    } else if let Some(p2) = pc.gp_parab2d() {
        // `Parabola()` (`cxx:1413-1416`).
        k.parab = clib::to_3d_parab(&pl.pos.ax2(), &p2).ok();
    } else if let Some(h2) = pc.gp_hypr2d() {
        // `Hyperbola()` (`cxx:1406-1409`).
        k.hypr = clib::to_3d_hypr(&pl.pos.ax2(), &h2).ok();
    } else if pc.is_bezier2d() || pc.is_bspline2d() {
        // `Bezier()` / `BSpline()` via `GeomLib::To3d` (`cxx:1458-1520`).
        k.poles = crate::geom_lib::to_3d(&pl.pos.ax2(), pc);
    }
    k
}

/// `Adaptor3d_CurveOnSurface::EvalKPart` (`cxx:1552-1733`).
///
/// `GeomAdaptor_Surface` of a rectangular trim reports the basis `GetType`, so
/// a trimmed surface unwraps to its basis before classification.
pub(super) fn eval_k_part(pc: &dyn Curve2d, surf: &dyn Surface) -> KPart {
    if let Some(basis) = surf.rectangular_trimmed_basis() {
        return eval_k_part(pc, basis.as_ref());
    }
    if let Some(pl) = surf.gp_pln() {
        return plane_k_part(pc, surf, &pl);
    }
    let Some(l2) = pc.gp_lin2d() else {
        return KPart::default();
    };
    let mut circ = None;
    let mut lin = None;
    let d = *l2.direction();
    let loc = l2.location();
    const DX2D: GpDir2d = GpDir2d { x: 1.0, y: 0.0 };
    const DY2D: GpDir2d = GpDir2d { x: 0.0, y: 1.0 };
    if d.is_parallel(&DX2D, ANGULAR) {
        // Iso V (`cxx:1582-1660`).
        if let Some(sph) = surf.gp_sphere() {
            if (loc.y().abs() - std::f64::consts::FRAC_PI_2).abs() >= PCONFUSION {
                let axis = sph.position();
                let mut c = slib::sphere_v_iso(axis, sph.radius(), loc.y());
                rotate_iso_v(&mut c, axis, loc.x());
                if d.is_opposite(&DX2D, ANGULAR) {
                    reverse_kpart_circ(&mut c);
                }
                circ = Some(c);
            }
        } else if let Some(cyl) = surf.gp_cylinder() {
            let axis = cyl.position();
            let mut c = slib::cylinder_v_iso(&axis, cyl.radius(), loc.y());
            rotate_iso_v(&mut c, &axis, loc.x());
            if d.is_opposite(&DX2D, ANGULAR) {
                reverse_kpart_circ(&mut c);
            }
            circ = Some(c);
        } else if let Some(cone) = surf.gp_cone() {
            let axis = cone.position();
            let mut c = slib::cone_v_iso(&axis, cone.radius(), cone.semi_angle(), loc.y());
            rotate_iso_v(&mut c, &axis, loc.x());
            if d.is_opposite(&DX2D, ANGULAR) {
                reverse_kpart_circ(&mut c);
            }
            circ = Some(c);
        } else if let Some(tor) = surf.gp_torus() {
            let axis = tor.position();
            let mut c = slib::torus_v_iso(axis, tor.major_radius(), tor.minor_radius(), loc.y());
            rotate_iso_v(&mut c, axis, loc.x());
            if d.is_opposite(&DX2D, ANGULAR) {
                reverse_kpart_circ(&mut c);
            }
            circ = Some(c);
        }
    } else if d.is_parallel(&DY2D, ANGULAR) {
        // Iso U (`cxx:1662-1728`).
        if let Some(sph) = surf.gp_sphere() {
            let axis = sph.position();
            let mut c = slib::sphere_u_iso(axis, sph.radius(), 0.0);
            let drev = axis
                .x_direction()
                .crossed(&axis.direction())
                .unwrap_or(*axis.x_direction());
            let axe_y = GpAx1::new(axis.location(), drev);
            c.rotate(&axe_y, loc.y());
            rotate_iso_v(&mut c, axis, loc.x());
            if d.is_opposite(&DY2D, ANGULAR) {
                reverse_kpart_circ(&mut c);
            }
            circ = Some(c);
        } else if let Some(cyl) = surf.gp_cylinder() {
            let mut l = slib::cylinder_u_iso(&cyl.position(), cyl.radius(), loc.x());
            let tr = GpVec::from_xyz(l.direction().xyz()).multiplied_scalar(loc.y());
            l = l.translated_vec(&tr);
            if d.is_opposite(&DY2D, ANGULAR) {
                l.set_direction(l.direction().reversed());
            }
            lin = Some(l);
        } else if let Some(cone) = surf.gp_cone() {
            let mut l =
                slib::cone_u_iso(&cone.position(), cone.radius(), cone.semi_angle(), loc.x());
            let tr = GpVec::from_xyz(l.direction().xyz()).multiplied_scalar(loc.y());
            l = l.translated_vec(&tr);
            if d.is_opposite(&DY2D, ANGULAR) {
                l.set_direction(l.direction().reversed());
            }
            lin = Some(l);
        } else if let Some(tor) = surf.gp_torus() {
            let mut c = slib::torus_u_iso(
                tor.position(),
                tor.major_radius(),
                tor.minor_radius(),
                loc.x(),
            );
            let axe = *c.position().axis();
            c.rotate(&axe, loc.y());
            if d.is_opposite(&DY2D, ANGULAR) {
                reverse_kpart_circ(&mut c);
            }
            circ = Some(c);
        }
    }
    KPart {
        circ,
        lin,
        ..KPart::default()
    }
}
