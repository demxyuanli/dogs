use super::*;

pub(crate) fn is_geom2d_line(c: &dyn Curve2d) -> bool {
    !c.first_parameter().is_finite()
        && !c.last_parameter().is_finite()
        && c.d2(0.0).2.square_magnitude() < 1e-30
}

pub(crate) fn reverse_circ_dir(circ: &mut GpCirc) {
    let mut ax = circ.position();
    ax.set_direction(ax.direction().reversed());
    circ.set_position(&ax);
}

/// `Adaptor3d_CurveOnSurface::EvalKPart` (`cxx:1579-1728`) when the pcurve
/// is a 2d line on a sphere / cylinder / torus iso.
pub(crate) fn cons_circle(pc: &dyn Curve2d, surf: &dyn Surface) -> Option<GpCirc> {
    if !is_geom2d_line(pc) {
        return None;
    }
    let loc = pc.d0(0.0);
    let dir = pc.d1(0.0).1;
    let (dx, dy) = (dir.x(), dir.y());
    if dy.abs() <= ANGULAR && dx.abs() > ANGULAR {
        let v = loc.y();
        let (mut circ, zaxis) = if let Some(t) = surf.gp_torus() {
            (
                slib::torus_v_iso(t.position(), t.major_radius(), t.minor_radius(), v),
                t.position().axis().clone(),
            )
        } else if let Some(s) = surf.gp_sphere() {
            (
                slib::sphere_v_iso(s.position(), s.radius(), v),
                s.position().axis().clone(),
            )
        } else if let Some(c) = surf.gp_cylinder() {
            (
                slib::cylinder_v_iso(&c.position(), c.radius(), v),
                c.position().axis().clone(),
            )
        } else {
            return None;
        };
        circ.rotate(&zaxis, loc.x());
        if dx < 0.0 {
            reverse_circ_dir(&mut circ);
        }
        Some(circ)
    } else if dx.abs() <= ANGULAR && dy.abs() > ANGULAR {
        if let Some(t) = surf.gp_torus() {
            let mut circ =
                slib::torus_u_iso(t.position(), t.major_radius(), t.minor_radius(), loc.x());
            let axis = circ.position().axis().clone();
            circ.rotate(&axis, loc.y());
            if dy < 0.0 {
                reverse_circ_dir(&mut circ);
            }
            Some(circ)
        } else if let Some(s) = surf.gp_sphere() {
            let mut circ = slib::sphere_u_iso(s.position(), s.radius(), 0.0);
            let yrev = s
                .position()
                .x_direction()
                .crossed(&s.position().direction())
                .ok()?;
            let axe_y = occt_core::gp::GpAx1::new(s.position().location(), yrev);
            circ.rotate(&axe_y, loc.y());
            circ.rotate(s.position().axis(), loc.x());
            if dy < 0.0 {
                reverse_circ_dir(&mut circ);
            }
            Some(circ)
        } else {
            None
        }
    } else {
        None
    }
}

/// `Geom2d_Curve::ReversedParameter` (`Geom2d_Curve.hxx`; the concrete
/// overrides are `FirstParameter() + LastParameter() - U`, e.g.
/// `Geom2d_Circle::ReversedParameter`). Shared with
/// `ShapeFix_Wire::CopyReversePcurves` (`ShapeFix_Wire.cxx:4154-4156`).
pub(crate) fn reversed_parameter(c: &dyn Curve2d, u: f64) -> f64 {
    let (cf, cl) = (c.first_parameter(), c.last_parameter());
    if cf.is_finite() && cl.is_finite() {
        cf + cl - u
    } else {
        -u
    }
}

pub(crate) fn cut_infinite_line(c: &dyn Curve2d, surf: &dyn Surface) -> (f64, f64, bool, bool) {
    let (mut uf, mut ul) = surf.u_range();
    let (mut vf, mut vl) = surf.v_range();
    // `ShapeFix_EdgeProjAux.cxx:281-296`: clamp to +/-23 (`ln(1e10)`) when the
    // basis is a hyperbola. `Curve::gp_hyperbola` is the `GeomAbs_Hyperbola`
    // query (`Adaptor3d_Curve::GetType`).
    if surf.is_surface_of_linear_extrusion() {
        // `cxx:281-288`: extrusion — clamp U.
        if let Some(basis) = surf.extrusion_basis_curve() {
            if basis.gp_hyperbola().is_some() {
                uf = uf.max(-23.0);
                ul = ul.min(23.0);
            }
        }
    }
    if surf.is_surface_of_revolution() {
        // `cxx:289-296`: revolution — clamp V.
        if let Some(basis) = surf.revolution_basis_curve() {
            if basis.gp_hyperbola().is_some() {
                vf = vf.max(-23.0);
                vl = vl.min(23.0);
            }
        }
    }
    let pnt = c.d0(0.0);
    let dir = c.d1(0.0).1;
    let dx = dir.x();
    let dy = dir.y();
    let mut par_u = false;
    let mut par_v = false;
    if uf.is_finite() && ul.is_finite() && vf.is_finite() && vl.is_finite() {
        let (cfi, cli) = if dy == 0.0 && dx != 0.0 {
            par_u = true;
            ((uf - pnt.x()) / dx, (ul - pnt.x()) / dx)
        } else if dx == 0.0 && dy != 0.0 {
            par_v = true;
            ((vf - pnt.y()) / dy, (vl - pnt.y()) / dy)
        } else if dx != 0.0 && dy != 0.0 {
            let xfi = (uf - pnt.x()) / dx;
            let xli = (ul - pnt.x()) / dx;
            let yfi = (vf - pnt.y()) / dy;
            let yli = (vl - pnt.y()) / dy;
            if dx * dy > 0.0 {
                (
                    if (xli - xfi).abs() < (xli - yfi).abs() {
                        xfi
                    } else {
                        yfi
                    },
                    if (xfi - xli).abs() < (xfi - yli).abs() {
                        xli
                    } else {
                        yli
                    },
                )
            } else {
                (
                    if (xli - xfi).abs() < (xli - yli).abs() {
                        xfi
                    } else {
                        yli
                    },
                    if (yli - xli).abs() < (yli - yfi).abs() {
                        xli
                    } else {
                        yfi
                    },
                )
            }
        } else {
            return (-10000.0, 10000.0, false, false);
        };
        return if cfi < cli {
            (cfi, cli, par_u, par_v)
        } else {
            (cli, cfi, par_u, par_v)
        };
    }
    if uf.is_finite() && ul.is_finite() {
        if dx != 0.0 {
            if dy == 0.0 {
                par_u = true;
            }
            let cfi = (uf - pnt.x()) / dx;
            let cli = (ul - pnt.x()) / dx;
            return if cfi < cli {
                (cfi, cli, par_u, par_v)
            } else {
                (cli, cfi, par_u, par_v)
            };
        }
        return (-10000.0, 10000.0, par_u, par_v);
    }
    (-10000.0, 10000.0, par_u, par_v)
}

pub(crate) fn cons_d0(pc: &dyn Curve2d, surf: &dyn Surface, t: f64) -> GpPnt {
    let uv = pc.d0(t);
    surf.d0(uv.x(), uv.y())
}
