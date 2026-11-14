//! `GeomConvert_FuncSphereLSDist` / `FuncCylinderLSDist` / `FuncConeLSDist`.
//!
//! Sources:
//! - `GeomConvert_FuncSphereLSDist.cxx:24-104`
//! - `GeomConvert_FuncCylinderLSDist.cxx:22-123`
//! - `GeomConvert_FuncConeLSDist.cxx:24-60` (Value only; Cone is
//!   `math_MultipleVarFunction`, not WithGradient)

use occt_core::elib::slib;
use occt_core::gp::{GpAx3, GpDir, GpPnt, GpVec, GpXyz};
use occt_math::{MathMultipleVarFunction, MathMultipleVarFunctionWithGradient, MathVector};

/// `GeomConvert_FuncSphereLSDist` (`hxx:46-77`, `cxx:24-104`).
pub struct FuncSphereLSDist<'a> {
    points: &'a [GpXyz],
}

impl<'a> FuncSphereLSDist<'a> {
    /// `GeomConvert_FuncSphereLSDist(thePoints)` (`cxx:24-28`).
    pub fn new(points: &'a [GpXyz]) -> Self {
        Self { points }
    }
}

impl MathMultipleVarFunction for FuncSphereLSDist<'_> {
    fn nb_variables(&self) -> usize {
        4
    }

    fn value(&self, x: &MathVector, f: &mut f64) -> bool {
        let loc = GpXyz::new(x.value(1), x.value(2), x.value(3));
        let an_r2 = x.value(4) * x.value(4);
        let mut sum = 0.0;
        for p in self.points {
            let d = p.subtracted(&loc).square_modulus() - an_r2;
            sum += d * d;
        }
        *f = sum;
        true
    }

    fn as_gradient(&self) -> Option<&dyn MathMultipleVarFunctionWithGradient> {
        Some(self)
    }
}

impl MathMultipleVarFunctionWithGradient for FuncSphereLSDist<'_> {
    fn gradient(&self, x: &MathVector, g: &mut MathVector) -> bool {
        let loc = GpXyz::new(x.value(1), x.value(2), x.value(3));
        let an_r = x.value(4);
        let an_r2 = an_r * an_r;
        g.init(0.0);
        for p in self.points {
            let d_loc = p.subtracted(&loc);
            let d = d_loc.square_modulus() - an_r2;
            g.set_value(1, g.value(1) + d * d_loc.x());
            g.set_value(2, g.value(2) + d * d_loc.y());
            g.set_value(3, g.value(3) + d * d_loc.z());
            g.set_value(4, g.value(4) + d);
        }
        g.multiply_scalar(-4.0);
        g.set_value(4, g.value(4) * an_r);
        true
    }

    fn values(&self, x: &MathVector, f: &mut f64, g: &mut MathVector) -> bool {
        let loc = GpXyz::new(x.value(1), x.value(2), x.value(3));
        let an_r = x.value(4);
        let an_r2 = an_r * an_r;
        g.init(0.0);
        let mut sum = 0.0;
        for p in self.points {
            let d_loc = p.subtracted(&loc);
            let d = d_loc.square_modulus() - an_r2;
            g.set_value(1, g.value(1) + d * d_loc.x());
            g.set_value(2, g.value(2) + d * d_loc.y());
            g.set_value(3, g.value(3) + d * d_loc.z());
            g.set_value(4, g.value(4) + d);
            sum += d * d;
        }
        *f = sum;
        g.multiply_scalar(-4.0);
        g.set_value(4, g.value(4) * an_r);
        true
    }
}

/// `GeomConvert_FuncCylinderLSDist` (`hxx:59-94`, `cxx:22-123`).
pub struct FuncCylinderLSDist<'a> {
    points: &'a [GpXyz],
    dir: GpDir,
}

impl<'a> FuncCylinderLSDist<'a> {
    /// `GeomConvert_FuncCylinderLSDist(thePoints, theDir)` (`cxx:22-28`).
    pub fn new(points: &'a [GpXyz], dir: GpDir) -> Self {
        Self { points, dir }
    }
}

impl MathMultipleVarFunction for FuncCylinderLSDist<'_> {
    fn nb_variables(&self) -> usize {
        4
    }

    fn value(&self, x: &MathVector, f: &mut f64) -> bool {
        let loc = GpXyz::new(x.value(1), x.value(2), x.value(3));
        let an_r2 = x.value(4) * x.value(4);
        let mut sum = 0.0;
        let dir_v = GpVec::from_xyz(self.dir.xyz());
        for p in self.points {
            let a_v = GpVec::from_xyz(&p.subtracted(&loc));
            let a_d2 = a_v.cross_square_magnitude(&dir_v);
            let d = a_d2 - an_r2;
            sum += d * d;
        }
        *f = sum;
        true
    }

    fn as_gradient(&self) -> Option<&dyn MathMultipleVarFunctionWithGradient> {
        Some(self)
    }
}

impl MathMultipleVarFunctionWithGradient for FuncCylinderLSDist<'_> {
    fn gradient(&self, x: &MathVector, g: &mut MathVector) -> bool {
        // OCCT `cxx:59-87` writes `G(6) *= -2*anR` after `G *= 2`; the vector
        // has only 4 components. Values (`cxx:119-120`) uses `G(4)`. Port Values.
        let mut f = 0.0;
        self.values(x, &mut f, g)
    }

    fn values(&self, x: &MathVector, f: &mut f64, g: &mut MathVector) -> bool {
        let loc = GpXyz::new(x.value(1), x.value(2), x.value(3));
        let an_r = x.value(4);
        let an_r2 = an_r * an_r;
        let xd = self.dir.x();
        let yd = self.dir.y();
        let zd = self.dir.z();
        let dir_v = GpVec::from_xyz(self.dir.xyz());
        *f = 0.0;
        g.init(0.0);
        for p in self.points {
            let a_v = GpVec::from_xyz(&p.subtracted(&loc));
            let a_d2 = a_v.cross_square_magnitude(&dir_v);
            let d = a_d2 - an_r2;
            let dx0 = 2.0 * (a_v.z() * xd - a_v.x() * zd) * zd
                - 2.0 * (a_v.x() * yd - a_v.y() * xd) * yd;
            let dy0 = -2.0 * (a_v.y() * zd - a_v.z() * yd) * zd
                + 2.0 * (a_v.x() * yd - a_v.y() * xd) * xd;
            let dz0 = 2.0 * (a_v.y() * zd - a_v.z() * yd) * yd
                - 2.0 * (a_v.z() * xd - a_v.x() * zd) * xd;
            g.set_value(1, g.value(1) + d * dx0);
            g.set_value(2, g.value(2) + d * dy0);
            g.set_value(3, g.value(3) + d * dz0);
            g.set_value(4, g.value(4) + d);
            *f += d * d;
        }
        g.multiply_scalar(2.0);
        g.set_value(4, g.value(4) * (-2.0 * an_r));
        true
    }
}

/// `GeomConvert_FuncConeLSDist` (`hxx:31-59`, `cxx:24-60`).
pub struct FuncConeLSDist<'a> {
    points: &'a [GpXyz],
    dir: GpDir,
}

impl<'a> FuncConeLSDist<'a> {
    /// `GeomConvert_FuncConeLSDist(thePoints, theDir)` (`cxx:24-30`).
    pub fn new(points: &'a [GpXyz], dir: GpDir) -> Self {
        Self { points, dir }
    }
}

impl MathMultipleVarFunction for FuncConeLSDist<'_> {
    fn nb_variables(&self) -> usize {
        5
    }

    fn value(&self, x: &MathVector, f: &mut f64) -> bool {
        let a_loc = GpPnt::new(x.value(1), x.value(2), x.value(3));
        let a_semi_angle = x.value(4);
        let an_r = x.value(5);
        let Ok(a_pos) = GpAx3::from_point_dir(a_loc, self.dir) else {
            return false;
        };
        let mut sum = 0.0;
        for p in self.points {
            let a_pi = GpPnt::new(p.x(), p.y(), p.z());
            let (u, v) = slib::cone_parameters(&a_pos, an_r, a_semi_angle, &a_pi);
            let Ok(a_cone) = occt_core::gp::GpCone::new(a_pos.clone(), an_r, a_semi_angle) else {
                continue;
            };
            let a_pp = slib::cone_value(&a_cone, u, v);
            sum += a_pi.square_distance(&a_pp);
        }
        *f = sum;
        true
    }
}
