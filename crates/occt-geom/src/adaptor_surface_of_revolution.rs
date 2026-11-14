//! `GeomAdaptor_SurfaceOfRevolution` — GetType / Cylinder / Sphere / Cone / Torus
//! arms used by `ShapeCustom_SweptToElementary`.
//!
//! Source: `ModelingData/TKG3d/GeomAdaptor/GeomAdaptor_SurfaceOfRevolution.cxx`
//! - `Load(Ax1)` (`cxx:100-199`), `GetType` (`cxx:370-468`),
//!   `Cylinder` / `Cone` / `Sphere` / `Torus` (`cxx:493-552`).

use std::sync::Arc;

use occt_core::elib::clib;
use occt_core::gp::{
    GpAx1, GpAx2, GpAx3, GpCone, GpCylinder, GpDir, GpLin, GpPnt, GpSphere, GpTorus, GpVec,
};
use occt_core::kernel::geomabs::SurfaceType;
use occt_core::precision::{Precision, ANGULAR, CONFUSION};

use crate::curve::Curve;

/// `GeomAdaptor_SurfaceOfRevolution`.
pub struct GeomAdaptorSurfaceOfRevolution {
    basis: Arc<dyn Curve>,
    axis: GpAx1,
    axe_rev: GpAx3,
}

impl GeomAdaptorSurfaceOfRevolution {
    /// `GeomAdaptor_SurfaceOfRevolution(C, V)` (`cxx:43-50`).
    pub fn new(basis: Arc<dyn Curve>, axis: GpAx1) -> Option<Self> {
        let placeholder = GpAx3::from_ax2(&GpAx2::from_axis(*axis.location(), *axis.direction()));
        let mut s = Self {
            basis,
            axis,
            axe_rev: placeholder,
        };
        s.load_axis(axis)?;
        Some(s)
    }

    fn value(&self, u: f64, v: f64) -> GpPnt {
        let mut out = self.basis.d0(v);
        out.rotate(&self.axis, u);
        out
    }

    fn lin(&self) -> GpLin {
        GpLin::from_pnt_dir(*self.axis.location(), *self.axis.direction())
    }

    /// `Load(V)` (`cxx:100-199`).
    fn load_axis(&mut self, v: GpAx1) -> Option<()> {
        self.axis = v;
        let o = *self.axis.location();
        let mut oz = *self.axis.direction();
        let mut yrev = false;
        if let Some(line) = self.basis.gp_line() {
            if line.direction().dot(&oz) < 0.0 {
                yrev = true;
                oz = oz.reversed();
            }
        }

        let (p, q) = if let Some(circ) = self.basis.gp_circ() {
            let loc = circ.location();
            (loc, loc)
        } else {
            let p = self.value(0.0, 0.0);
            // Mid-Load `GetType` Cone probe (`cxx:136`).
            if self.classify(false) == SurfaceType::Cone {
                if self.lin().distance(&p) <= CONFUSION {
                    if let Some(line) = self.basis.gp_line() {
                        (p, clib::line_value(&line, 1.0))
                    } else {
                        (p, p)
                    }
                } else {
                    (p, p)
                }
            } else {
                let first = self.basis.first_parameter();
                if Precision::is_infinite(first) {
                    (p, p)
                } else {
                    (p, self.value(0.0, first))
                }
            }
        };

        let dz = *self.axis.direction();
        let op = GpVec::from_pnts(&o, &p);
        let shift = op.dot(&GpVec::from_xyz(dz.xyz()));
        let o_rev = GpPnt::new(
            o.x() + dz.x() * shift,
            o.y() + dz.y() * shift,
            o.z() + dz.z() * shift,
        );

        let ox = if self.lin().distance(&q) > CONFUSION {
            GpDir::from_xyz(&q.xyz().subtracted(o_rev.xyz())).ok()?
        } else {
            let first = self.basis.first_parameter();
            let last = self.basis.last_parameter();
            let mut ratio = 1;
            let (pp, dist) = loop {
                let pp = self.basis.d0(first + (last - first) / ratio as f64);
                let dist = self.lin().distance(&pp);
                ratio += 1;
                if dist >= CONFUSION || ratio >= 100 {
                    break (pp, dist);
                }
            };
            if ratio >= 100 && dist < CONFUSION {
                return None;
            }
            let dir_pp = GpDir::from_xyz(&pp.xyz().subtracted(o_rev.xyz())).ok()?;
            oz.crossed(&dir_pp).ok()?.crossed(&oz).ok()?
        };

        self.axe_rev = GpAx3::new(o_rev, oz, &ox).ok()?;
        if yrev {
            self.axe_rev.y_reverse();
        } else if let Some(circ) = self.basis.gp_circ() {
            let dc = *circ.axis().direction();
            if let Ok(cross) = ox.crossed(&oz) {
                if cross.dot(&dc) < 0.0 {
                    self.axe_rev.z_reverse();
                }
            }
        }
        Some(())
    }

    /// `GetType()` (`cxx:370-468`).
    pub fn get_type(&self) -> SurfaceType {
        self.classify(true)
    }

    fn classify(&self, use_axe: bool) -> SurfaceType {
        let tol_conf = CONFUSION;
        let tol_ang = ANGULAR;
        let tol_cone = CONFUSION;
        if let Some(line) = self.basis.gp_line() {
            let axe = *line.position();
            if self.axis.is_parallel_tol(&axe, tol_ang) {
                if use_axe {
                    let p = self.value(0.0, 0.0);
                    let r = GpVec::from_pnts(&self.axe_rev.location(), &p)
                        .dot(&GpVec::from_xyz(self.axe_rev.x_direction().xyz()));
                    if r > tol_conf {
                        return SurfaceType::Cylinder;
                    }
                }
            } else if self
                .axis
                .direction()
                .is_normal_tol(axe.direction(), tol_ang)
            {
                return SurfaceType::Plane;
            } else {
                let uf = self.basis.first_parameter();
                let ul = self.basis.last_parameter();
                let istrim = !Precision::is_infinite(uf) && !Precision::is_infinite(ul);
                if istrim {
                    let pf = self.basis.d0(uf);
                    let pl = self.basis.d0(ul);
                    let len = pf.distance(&pl);
                    let vlin = GpVec::from_pnts(&pf, &pl);
                    let vaxe = GpVec::from_xyz(self.axis.direction().xyz());
                    let projlen = vaxe.dot(&vlin).abs();
                    if (len - projlen) <= tol_conf {
                        if use_axe {
                            let p = self.value(0.0, 0.0);
                            let r = GpVec::from_pnts(&self.axe_rev.location(), &p)
                                .dot(&GpVec::from_xyz(self.axe_rev.x_direction().xyz()));
                            if r > tol_conf {
                                return SurfaceType::Cylinder;
                            }
                        }
                    } else if projlen <= tol_conf {
                        return SurfaceType::Plane;
                    }
                }
                let vv = GpVec::from_pnts(self.axis.location(), &line.location());
                let w = GpVec::from_xyz(axe.direction().xyz());
                let axis_dir = GpVec::from_xyz(self.axis.direction().xyz());
                let proj = w.dot(&axis_dir).abs();
                if vv.dot_cross(&axis_dir, &w).abs() <= tol_conf
                    && proj >= tol_cone
                    && proj <= 1.0 - tol_cone
                {
                    return SurfaceType::Cone;
                }
            }
        } else if let Some(c) = self.basis.gp_circ() {
            let a_lin = self.lin();
            let a_lc = c.location();
            let a_r = c.radius();
            if !ax2_is_coplanar_ax1(&c.position(), &self.axis, tol_conf, tol_ang) {
                return SurfaceType::SurfaceOfRevolution;
            } else if a_lin.distance(&a_lc) <= tol_conf {
                return SurfaceType::Sphere;
            } else if a_lin.distance(&a_lc) > a_r {
                return SurfaceType::Torus;
            }
        }
        SurfaceType::SurfaceOfRevolution
    }

    /// `Cylinder()` (`cxx:493-501`).
    pub fn cylinder(&self) -> Option<GpCylinder> {
        if self.get_type() != SurfaceType::Cylinder {
            return None;
        }
        let p = self.value(0.0, 0.0);
        let r = GpVec::from_pnts(&self.axe_rev.location(), &p)
            .dot(&GpVec::from_xyz(self.axe_rev.x_direction().xyz()));
        GpCylinder::new(self.axe_rev, r).ok()
    }

    /// `Cone()` (`cxx:505-527`).
    pub fn cone(&self) -> Option<GpCone> {
        if self.get_type() != SurfaceType::Cone {
            return None;
        }
        let axe = self.axe_rev;
        let line = self.basis.gp_line()?;
        let ldir = line.direction();
        let mut angle = axe.direction().angle(&ldir);
        let p0 = self.value(0.0, 0.0);
        let r = axe.location().distance(&p0);
        if r >= CONFUSION {
            let o = axe.location();
            let mut op0 = GpVec::from_pnts(&o, &p0);
            let denom = GpVec::from_xyz(ldir.xyz()).dot(&GpVec::from_xyz(axe.x_direction().xyz()));
            if denom.abs() > CONFUSION {
                let t = op0.dot(&GpVec::from_xyz(axe.x_direction().xyz())) / denom;
                op0 = op0.add(&GpVec::from_xyz(ldir.xyz()).multiply_scalar(-t));
                if op0.dot(&GpVec::from_xyz(axe.direction().xyz())) > 0.0 {
                    angle = -angle;
                }
            }
        }
        GpCone::new(axe, r, angle).ok()
    }

    /// `Sphere()` (`cxx:531-540`).
    pub fn sphere(&self) -> Option<GpSphere> {
        if self.get_type() != SurfaceType::Sphere {
            return None;
        }
        let c = self.basis.gp_circ()?;
        let mut axe = self.axe_rev;
        axe.set_location(c.location());
        GpSphere::new(axe, c.radius()).ok()
    }

    /// `Torus()` (`cxx:544-552`).
    pub fn torus(&self) -> Option<GpTorus> {
        if self.get_type() != SurfaceType::Torus {
            return None;
        }
        let c = self.basis.gp_circ()?;
        let major = self.lin().distance(&c.location());
        GpTorus::new(self.axe_rev, major, c.radius()).ok()
    }
}

fn ax2_is_coplanar_ax1(ax2: &GpAx2, a1: &GpAx1, lin_tol: f64, ang_tol: f64) -> bool {
    let dd = ax2.direction();
    let pp = ax2.location();
    let ap = *a1.location();
    let d1 = (dd.x() * (ap.x() - pp.x())
        + dd.y() * (ap.y() - pp.y())
        + dd.z() * (ap.z() - pp.z()))
    .abs();
    d1 <= lin_tol && dd.is_normal_tol(a1.direction(), ang_tol)
}
