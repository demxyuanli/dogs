//! `ShapeUpgrade_SplitSurfaceAngle`
//! (`ShapeUpgrade_SplitSurfaceAngle.cxx`, ~108 lines).

use std::sync::Arc;

use occt_core::precision::{ANGULAR, PCONFUSION};
use occt_geom::Surface;

use crate::shape_extend::SHAPEEXTEND_DONE2;

use super::split_surface::SplitSurface;

/// `ShapeUpgrade_SplitSurfaceAngle`.
#[derive(Clone)]
pub struct SplitSurfaceAngle {
    base: SplitSurface,
    max_angle: f64,
}

impl SplitSurfaceAngle {
    /// `ShapeUpgrade_SplitSurfaceAngle(MaxAngle)` (`cxx:35-38`).
    pub fn new(max_angle: f64) -> Self {
        Self {
            base: SplitSurface::new(),
            max_angle,
        }
    }

    pub fn set_max_angle(&mut self, max_angle: f64) {
        self.max_angle = max_angle;
    }

    pub fn max_angle(&self) -> f64 {
        self.max_angle
    }

    pub fn base(&self) -> &SplitSurface {
        &self.base
    }

    pub fn base_mut(&mut self) -> &mut SplitSurface {
        &mut self.base
    }

    pub fn init_bounds(
        &mut self,
        s: Arc<dyn Surface>,
        u1: f64,
        u2: f64,
        v1: f64,
        v2: f64,
        area: f64,
    ) {
        self.base.init_bounds(s, u1, u2, v1, v2, area);
    }

    pub fn perform(&mut self, segment: bool) {
        self.compute(segment);
        self.base.build(segment);
    }

    pub fn status(&self, st: i32) -> bool {
        self.base.status(st)
    }

    pub fn res_surfaces(&self) -> crate::shape_fix_compose_shell::CompositeSurface {
        self.base.res_surfaces().clone()
    }

    /// `Compute` (`cxx:56-108`).
    pub fn compute(&mut self, _segment: bool) {
        let Some(surf) = self.base.surface().cloned() else {
            return;
        };
        let mut s = surf.clone();
        let mut is_rect = false;
        let mut u1 = 0.0;
        let mut u2 = 0.0;
        if let Some(basis) = surf.rectangular_trimmed_basis() {
            is_rect = true;
            let (a, b) = surf.u_range();
            u1 = a;
            u2 = b;
            s = basis;
        } else if let Some(basis) = surf.offset_basis_surface() {
            s = basis;
        }

        let angular = s.is_surface_of_revolution()
            || s.gp_cone().is_some()
            || s.gp_torus().is_some()
            || s.gp_cylinder().is_some()
            || s.gp_sphere().is_some();
        if !angular {
            return;
        }

        let u_first = *self.base.u_split_values().first().unwrap_or(&0.0);
        let u_last = *self.base.u_split_values().last().unwrap_or(&0.0);
        let max_angle = self.max_angle;
        let u_length = u_last - u_first;
        let nb_segments = ((u_length - ANGULAR) / max_angle).floor() as i32 + 1;
        if nb_segments == 1 {
            if !is_rect || !(u_length < max_angle) || !((u2 - u1) < max_angle) {
                self.base.or_status_bits(SHAPEEXTEND_DONE2);
            }
        }
        if nb_segments <= 1 {
            return;
        }
        let seg_angle = u_length / nb_segments as f64;
        let mut curr = seg_angle + u_first;
        let mut splits = Vec::new();
        for _ in 1..nb_segments {
            splits.push(curr);
            curr += seg_angle;
        }
        let _ = PCONFUSION;
        self.base.set_u_split_values(&splits);
    }
}
