//! `ShapeUpgrade_SplitSurfaceContinuity`
//! (`ShapeUpgrade_SplitSurfaceContinuity.cxx`, ~390 lines).

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::{CONFUSION, PCONFUSION};
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::surface_of_linear_extrusion::GeomSurfaceOfLinearExtrusion;
use occt_geom::{Curve, Surface};

use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3};

use super::split_curve3d::SplitCurve3d;
use super::split_surface::SplitSurface;

fn geom_abs_as_u8(s: GeomAbsShape) -> u8 {
    match s {
        GeomAbsShape::C0 => 0,
        GeomAbsShape::G1 => 1,
        GeomAbsShape::C1 => 2,
        GeomAbsShape::G2 => 3,
        GeomAbsShape::C2 => 4,
        GeomAbsShape::C3 => 5,
        GeomAbsShape::CN => 6,
    }
}

/// `ShapeUpgrade_SplitSurfaceContinuity`.
#[derive(Clone)]
pub struct SplitSurfaceContinuity {
    base: SplitSurface,
    criterion: GeomAbsShape,
    cont: i32,
    tolerance: f64,
}

impl Default for SplitSurfaceContinuity {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitSurfaceContinuity {
    /// `ShapeUpgrade_SplitSurfaceContinuity()` (`cxx:35-40`).
    pub fn new() -> Self {
        Self {
            base: SplitSurface::new(),
            criterion: GeomAbsShape::C1,
            cont: 1,
            tolerance: CONFUSION,
        }
    }

    /// `SetCriterion` (`cxx:44-63`).
    pub fn set_criterion(&mut self, criterion: GeomAbsShape) {
        self.criterion = criterion;
        self.cont = match criterion {
            GeomAbsShape::C1 => 1,
            GeomAbsShape::C2 => 2,
            GeomAbsShape::C3 => 3,
            GeomAbsShape::CN => 4,
            _ => 1,
        };
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance = tol;
    }

    pub fn base(&self) -> &SplitSurface {
        &self.base
    }

    pub fn base_mut(&mut self) -> &mut SplitSurface {
        &mut self.base
    }

    pub fn init(&mut self, s: Arc<dyn Surface>) {
        self.base.init(s);
    }

    pub fn init_bounds(
        &mut self,
        s: Arc<dyn Surface>,
        u_first: f64,
        u_last: f64,
        v_first: f64,
        v_last: f64,
    ) {
        self.base
            .init_bounds(s, u_first, u_last, v_first, v_last, 0.0);
    }

    pub fn set_u_split_values(&mut self, values: &[f64]) {
        self.base.set_u_split_values(values);
    }

    pub fn set_v_split_values(&mut self, values: &[f64]) {
        self.base.set_v_split_values(values);
    }

    pub fn u_split_values(&self) -> &[f64] {
        self.base.u_split_values()
    }

    pub fn v_split_values(&self) -> &[f64] {
        self.base.v_split_values()
    }

    pub fn status(&self, s: i32) -> bool {
        self.base.status(s)
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute(segment);
        self.base.build(segment);
    }

    pub fn res_surfaces(&self) -> crate::shape_fix_compose_shell::CompositeSurface {
        self.base.res_surfaces().clone()
    }

    /// `Compute(Segment)` (`cxx:74-408`).
    pub fn compute(&mut self, segment: bool) {
        if !segment {
            if let Some(surf) = self.base.surface().cloned() {
                let (uf, ul) = surf.u_range();
                let (vf, vl) = surf.v_range();
                let u_vals = self.base.u_split_values_mut();
                if !u_vals.is_empty() {
                    if uf.is_finite() {
                        u_vals[0] = uf;
                    }
                    if ul.is_finite() {
                        let last = u_vals.len() - 1;
                        u_vals[last] = ul;
                    }
                }
                let v_vals = self.base.v_split_values_mut();
                if !v_vals.is_empty() {
                    if vf.is_finite() {
                        v_vals[0] = vf;
                    }
                    if vl.is_finite() {
                        let last = v_vals.len() - 1;
                        v_vals[last] = vl;
                    }
                }
            }
        }

        let Some(surf) = self.base.surface().cloned() else {
            return;
        };
        let u_first = *self.base.u_split_values().first().unwrap_or(&0.0);
        let u_last = *self.base.u_split_values().last().unwrap_or(&0.0);
        let v_first = *self.base.v_split_values().first().unwrap_or(&0.0);
        let v_last = *self.base.v_split_values().last().unwrap_or(&0.0);
        let precision = PCONFUSION;
        let crit = geom_abs_as_u8(self.criterion);

        if surf.continuity() < crit {
            self.base.or_status_bits(SHAPEEXTEND_DONE2);
        }
        if self.base.u_split_values().len() > 2 || self.base.v_split_values().len() > 2 {
            self.base.or_status_bits(SHAPEEXTEND_DONE1);
        }

        if surf.is_surface_of_revolution() {
            if surf.continuity() >= crit
                && self.base.u_split_values().len() == 2
                && self.base.v_split_values().len() == 2
            {
                return;
            }
            let Some(bas) = surf.revolution_basis_curve() else {
                return;
            };
            let mut spc = SplitCurve3d::new();
            spc.enable_continuity(self.criterion, self.tolerance);
            spc.init(bas, v_first, v_last);
            spc.set_split_values(self.base.v_split_values());
            spc.compute();
            *self.base.v_split_values_mut() = spc.split_values().to_vec();
            if spc.status(SHAPEEXTEND_DONE1) {
                self.base.or_status_bits(SHAPEEXTEND_DONE1);
            }
            if spc.status(SHAPEEXTEND_DONE2) {
                self.base.or_status_bits(SHAPEEXTEND_DONE2);
            }
            if spc.status(SHAPEEXTEND_DONE3) {
                self.base.or_status_bits(SHAPEEXTEND_DONE3);
            }
            return;
        }

        if surf.is_surface_of_linear_extrusion() {
            if surf.continuity() >= crit
                && self.base.u_split_values().len() == 2
                && self.base.v_split_values().len() == 2
            {
                return;
            }
            let Some(bas) = surf.extrusion_basis_curve() else {
                return;
            };
            let mut spc = SplitCurve3d::new();
            spc.enable_continuity(self.criterion, self.tolerance);
            spc.init(bas, u_first, u_last);
            spc.set_split_values(self.base.u_split_values());
            spc.compute();
            *self.base.u_split_values_mut() = spc.split_values().to_vec();
            if spc.status(SHAPEEXTEND_DONE1) {
                self.base.or_status_bits(SHAPEEXTEND_DONE1);
            }
            if spc.status(SHAPEEXTEND_DONE2) {
                self.base.or_status_bits(SHAPEEXTEND_DONE2);
            }
            if spc.status(SHAPEEXTEND_DONE3) {
                self.base.or_status_bits(SHAPEEXTEND_DONE3);
                // `Surface->SetBasisCurve(spc.GetCurve())` (`cxx:174-175`):
                // OCCT copies the curve into the existing extrusion handle;
                // replace `mySurface` with a new extrusion of the same
                // direction (no `Arc<dyn Surface>` in-place mutator).
                if let (Some(new_bas), Some(dir)) =
                    (spc.curve().cloned(), surf.extrusion_direction())
                {
                    let copied: Arc<dyn Curve> = Arc::from(new_bas.as_ref().clone_dyn());
                    self.base.set_surface(Arc::new(GeomSurfaceOfLinearExtrusion::new(
                        copied, dir,
                    )));
                }
            }
            return;
        }

        if let Some(basis) = surf.rectangular_trimmed_basis() {
            if surf.continuity() >= crit
                && self.base.u_split_values().len() == 2
                && self.base.v_split_values().len() == 2
            {
                return;
            }
            let (u1, u2) = surf.u_range();
            let (v1, v2) = surf.v_range();
            let mut sps = SplitSurfaceContinuity::new();
            sps.init_bounds(
                basis,
                u1.max(u_first),
                u2.min(u_last),
                v1.max(v_first),
                v2.min(v_last),
            );
            sps.set_u_split_values(self.base.u_split_values());
            sps.set_v_split_values(self.base.v_split_values());
            sps.set_tolerance(self.tolerance);
            sps.set_criterion(self.criterion);
            sps.compute(true);
            *self.base.u_split_values_mut() = sps.u_split_values().to_vec();
            *self.base.v_split_values_mut() = sps.v_split_values().to_vec();
            self.base.or_status_bits(sps.base.status_bits());
            return;
        }

        if surf.is_offset_surface() {
            let bas_criterion = match self.criterion {
                GeomAbsShape::C1 => GeomAbsShape::C2,
                GeomAbsShape::C2 => GeomAbsShape::C3,
                GeomAbsShape::C3 | GeomAbsShape::CN => GeomAbsShape::CN,
                _ => GeomAbsShape::C2,
            };
            let Some(basis) = surf.offset_basis_surface() else {
                return;
            };
            if basis.continuity() >= geom_abs_as_u8(bas_criterion)
                && self.base.u_split_values().len() == 2
                && self.base.v_split_values().len() == 2
            {
                return;
            }
            let mut sps = SplitSurfaceContinuity::new();
            sps.init_bounds(basis, u_first, u_last, v_first, v_last);
            sps.set_u_split_values(self.base.u_split_values());
            sps.set_v_split_values(self.base.v_split_values());
            sps.set_tolerance(self.tolerance);
            sps.set_criterion(bas_criterion);
            sps.compute(true);
            *self.base.u_split_values_mut() = sps.u_split_values().to_vec();
            *self.base.v_split_values_mut() = sps.v_split_values().to_vec();
            self.base.or_status_bits(sps.base.status_bits());
            return;
        }

        let Some(mut bs) = surf.osculating_bspline() else {
            return;
        };
        if surf.continuity() >= crit {
            return;
        }

        self.raise_knots_u(&mut bs, u_first, precision);
        self.raise_knots_v(&mut bs, v_first, precision);

        if self.base.status(SHAPEEXTEND_DONE3) {
            self.base.set_surface(Arc::new(bs));
        }
        if self.base.u_split_values().len() > 2 || self.base.v_split_values().len() > 2 {
            self.base.or_status_bits(SHAPEEXTEND_DONE1);
        }
    }

    fn raise_knots_u(&mut self, bs: &mut GeomBSplineSurface, mut u_first: f64, precision: f64) {
        let (knots, mults) = bs.distinct_knots_and_mults_u();
        if knots.len() <= 2 {
            return;
        }
        let degree = bs.deg_u() as i32;
        let first_ind = occt_core::bspl::locate::first_u_knot_index(degree, &mults) + 1;
        let mut last_ind = occt_core::bspl::locate::last_u_knot_index(degree, &mults) - 1;
        let mut iknot = first_ind;
        let mut j = 2usize;
        while j <= self.base.u_split_values().len() {
            let u_last = self.base.u_split_values()[j - 1];
            while iknot <= last_ind {
                let idx = (iknot - 1) as usize;
                if idx >= knots.len() {
                    break;
                }
                let valknot = knots[idx];
                if valknot <= u_first + precision {
                    iknot += 1;
                    continue;
                }
                if valknot >= u_last - precision {
                    break;
                }
                let continuity = degree - mults[idx];
                if continuity < self.cont {
                    let new_mult = degree - self.cont;
                    let mut corrected = false;
                    if new_mult >= 0 {
                        corrected = bs.remove_u_knot(iknot, new_mult, self.tolerance).unwrap_or(false);
                    }
                    if corrected && new_mult > 0 {
                        let (_, mults2) = bs.distinct_knots_and_mults_u();
                        let c2 = degree - mults2.get(idx).copied().unwrap_or(0);
                        corrected = c2 >= self.cont;
                    }
                    if corrected {
                        if new_mult == 0 {
                            iknot -= 1;
                            last_ind -= 1;
                        }
                        self.base.or_status_bits(SHAPEEXTEND_DONE3);
                    } else {
                        let u = knots[idx];
                        self.base.u_split_values_mut().insert(j - 1, u);
                        j += 1;
                        self.base.inc_resulting_row();
                    }
                }
                iknot += 1;
            }
            u_first = u_last;
            j += 1;
        }
    }

    fn raise_knots_v(&mut self, bs: &mut GeomBSplineSurface, mut v_first: f64, precision: f64) {
        let (knots, mults) = bs.distinct_knots_and_mults_v();
        if knots.len() <= 2 {
            return;
        }
        let degree = bs.deg_v() as i32;
        let first_ind = occt_core::bspl::locate::first_u_knot_index(degree, &mults) + 1;
        let mut last_ind = occt_core::bspl::locate::last_u_knot_index(degree, &mults) - 1;
        let mut iknot = first_ind;
        let mut j = 2usize;
        while j <= self.base.v_split_values().len() {
            let v_last = self.base.v_split_values()[j - 1];
            while iknot <= last_ind {
                let idx = (iknot - 1) as usize;
                if idx >= knots.len() {
                    break;
                }
                let valknot = knots[idx];
                if valknot <= v_first + precision {
                    iknot += 1;
                    continue;
                }
                if valknot >= v_last - precision {
                    break;
                }
                let continuity = degree - mults[idx];
                if continuity < self.cont {
                    let new_mult = degree - self.cont;
                    let mut corrected = false;
                    if new_mult >= 0 {
                        corrected = bs.remove_v_knot(iknot, new_mult, self.tolerance).unwrap_or(false);
                    }
                    if corrected && new_mult > 0 {
                        let (_, mults2) = bs.distinct_knots_and_mults_v();
                        let c2 = degree - mults2.get(idx).copied().unwrap_or(0);
                        corrected = c2 >= self.cont;
                    }
                    if corrected {
                        if new_mult == 0 {
                            iknot -= 1;
                            last_ind -= 1;
                        }
                        self.base.or_status_bits(SHAPEEXTEND_DONE3);
                    } else {
                        let v = knots[idx];
                        self.base.v_split_values_mut().insert(j - 1, v);
                        j += 1;
                        self.base.inc_resulting_col();
                    }
                }
                iknot += 1;
            }
            v_first = v_last;
            j += 1;
        }
    }
}
