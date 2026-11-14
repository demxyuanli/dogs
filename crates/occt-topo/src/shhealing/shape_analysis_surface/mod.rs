//! `ShapeAnalysis_Surface` (`ShapeAnalysis_Surface.cxx`, ~1946 lines).

use std::sync::Arc;

use occt_core::gp::{GpPnt, GpPnt2d};
use occt_core::precision::CONFUSION;
use occt_geom::Surface;

/// Singularity record.
#[derive(Clone, Debug)]
pub struct SurfaceSingularity {
    pub preci: f64,
    pub p3d: GpPnt,
    pub first_p2d: GpPnt2d,
    pub last_p2d: GpPnt2d,
    pub u_iso: bool,
    pub param: f64,
}

/// `ShapeAnalysis_Surface`.
pub struct ShapeAnalysisSurface {
    pub(crate) surface: Option<Arc<dyn Surface>>,
    pub(crate) u1: f64,
    pub(crate) u2: f64,
    pub(crate) v1: f64,
    pub(crate) v2: f64,
    pub(crate) gap: f64,
    pub(crate) singularities: Vec<SurfaceSingularity>,
    pub(crate) singularities_done: bool,
}

impl Default for ShapeAnalysisSurface {
    fn default() -> Self {
        Self {
            surface: None,
            u1: 0.0,
            u2: 1.0,
            v1: 0.0,
            v2: 1.0,
            gap: 0.0,
            singularities: Vec::new(),
            singularities_done: false,
        }
    }
}

impl ShapeAnalysisSurface {
    pub fn new(surf: Arc<dyn Surface>) -> Self {
        let mut s = Self::default();
        s.init(surf);
        s
    }
    pub fn init(&mut self, surf: Arc<dyn Surface>) {
        let (u1, u2) = surf.u_range();
        let (v1, v2) = surf.v_range();
        self.surface = Some(surf);
        self.u1 = u1;
        self.u2 = u2;
        self.v1 = v1;
        self.v2 = v2;
        self.gap = 0.0;
        self.singularities.clear();
        self.singularities_done = false;
    }
    pub fn gap(&self) -> f64 {
        self.gap
    }
    pub fn surface(&self) -> Option<&Arc<dyn Surface>> {
        self.surface.as_ref()
    }
    pub fn value_of_uv(&mut self, p3d: &GpPnt, preci: f64) -> GpPnt2d {
        let Some(surf) = self.surface.clone() else {
            return GpPnt2d::new(0.0, 0.0);
        };
        match occt_geom::geom_api::project_point_on_surface(surf.as_ref(), p3d, preci.max(CONFUSION))
        {
            Some(ps) => {
                self.gap = ps.distance;
                GpPnt2d::new(ps.u, ps.v)
            }
            None => GpPnt2d::new(0.5 * (self.u1 + self.u2), 0.5 * (self.v1 + self.v2)),
        }
    }
}

mod init_and_domain;
mod singularities;
mod bound_isos;
mod closedness;
mod value_projection;
