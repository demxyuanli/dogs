//! `ShapeUpgrade_SplitSurfaceArea`
//! (`ShapeUpgrade_SplitSurfaceArea.cxx`, ~133 lines).

use std::sync::Arc;

use occt_geom::Surface;

use super::split_surface::SplitSurface;

/// `ShapeUpgrade_SplitSurfaceArea`.
#[derive(Clone)]
pub struct SplitSurfaceArea {
    base: SplitSurface,
    nb_parts: i32,
    unb_split: i32,
    vnb_split: i32,
    splitting_into_squares: bool,
}

impl Default for SplitSurfaceArea {
    fn default() -> Self {
        Self::new()
    }
}

impl SplitSurfaceArea {
    /// `ShapeUpgrade_SplitSurfaceArea()` (`cxx:24-30`).
    pub fn new() -> Self {
        Self {
            base: SplitSurface::new(),
            nb_parts: 1,
            unb_split: -1,
            vnb_split: -1,
            splitting_into_squares: false,
        }
    }

    pub fn nb_parts_mut(&mut self) -> &mut i32 {
        &mut self.nb_parts
    }

    pub fn set_nb_parts(&mut self, n: i32) {
        self.nb_parts = n;
    }

    pub fn set_splitting_into_squares(&mut self, on: bool) {
        self.splitting_into_squares = on;
    }

    pub fn set_numbers_uv_splits(&mut self, nu: i32, nv: i32) {
        self.unb_split = nu;
        self.vnb_split = nv;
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

    /// `Compute` (`cxx:34-133`).
    pub fn compute(&mut self, _segment: bool) {
        if self.nb_parts <= 1 {
            return;
        }
        let Some(surf) = self.base.surface().cloned() else {
            return;
        };
        let u0 = *self.base.u_split_values().first().unwrap_or(&0.0);
        let u1 = *self.base.u_split_values().last().unwrap_or(&0.0);
        let v0 = *self.base.v_split_values().first().unwrap_or(&0.0);
        let v1 = *self.base.v_split_values().last().unwrap_or(&0.0);

        // `GeomAdaptor_Surface::UResolution(1.)` / `VResolution(1.)` (`cxx:46-47`).
        let (mut a_koef_u, mut a_koef_v) = surf.uv_resolution(1.0).unwrap_or((1.0, 1.0));
        if a_koef_u == 0.0 {
            a_koef_u = 1.0;
        }
        if a_koef_v == 0.0 {
            a_koef_v = 1.0;
        }
        let a_u_size = (u1 - u0).abs() / a_koef_u;
        let a_v_size = (v1 - v0).abs() / a_koef_v;
        let mut a_nb_uv = a_u_size / a_v_size;
        let an_is_u_first = a_nb_uv > 1.0;
        if a_nb_uv < 1.0 {
            a_nb_uv = 1.0 / a_nb_uv;
        }

        let an_is_fixed = self.unb_split > 0 && self.vnb_split > 0;
        let (nb_split_f, mut nb_split_s) = if self.splitting_into_squares && self.nb_parts > 0 {
            if !an_is_fixed {
                let area = self.base.area();
                let usize = self.base.usize();
                let vsize = self.base.vsize();
                let square = (area / self.nb_parts as f64).sqrt();
                self.unb_split = (usize / square) as i32;
                self.vnb_split = (vsize / square) as i32;
                if self.unb_split == 0 {
                    self.unb_split = 1;
                }
                if self.vnb_split == 0 {
                    self.vnb_split = 1;
                }
            }
            if an_is_u_first {
                (self.unb_split, self.vnb_split)
            } else {
                (self.vnb_split, self.unb_split)
            }
        } else {
            let nb_f = if a_nb_uv >= self.nb_parts as f64 {
                self.nb_parts
            } else {
                (self.nb_parts as f64 * a_nb_uv.ceil()).sqrt().ceil() as i32
            };
            let nb_s = if a_nb_uv >= self.nb_parts as f64 {
                0
            } else {
                ((self.nb_parts as f64) / (nb_f as f64)).ceil() as i32
            };
            (nb_f, nb_s)
        };
        if nb_split_s == 1 && !an_is_fixed {
            nb_split_s += 1;
        }
        if nb_split_f == 0 {
            return;
        }

        let first_is_u = a_u_size / a_v_size >= 1.0;
        insert_uniform_splits(
            if first_is_u {
                self.base.u_split_values_mut()
            } else {
                self.base.v_split_values_mut()
            },
            nb_split_f,
        );
        if nb_split_s > 0 {
            insert_uniform_splits(
                if first_is_u {
                    self.base.v_split_values_mut()
                } else {
                    self.base.u_split_values_mut()
                },
                nb_split_s,
            );
        }
    }
}

fn insert_uniform_splits(vals: &mut Vec<f64>, nb_split: i32) {
    if vals.len() < 2 || nb_split <= 1 {
        return;
    }
    let step = (vals[1] - vals[0]) / nb_split as f64;
    let mut prev = vals[0];
    for i in 1..nb_split {
        let next = prev + step;
        vals.insert(i as usize, next);
        prev = next;
    }
}
