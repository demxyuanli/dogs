//! `GeomConvert_SurfToAnaSurf` (`GeomConvert_SurfToAnaSurf.cxx`, ~1187 lines).

mod convert;
mod cylinder_cone;
mod helpers;
mod torus_sphere;

use std::sync::Arc;

use occt_core::kernel::geomabs::SurfaceType;
use occt_core::precision::Precision;

use crate::surface::Surface;
use crate::surface_of_revolution::GeomSurfaceOfRevolution;

use super::ConvType;
use helpers::check_v_trim_for_rev_surf;

/// `GeomConvert_SurfToAnaSurf` (`hxx:39-141`).
pub struct SurfToAnaSurf {
    surf: Option<Arc<dyn Surface>>,
    gap: f64,
    conv_type: ConvType,
    target: SurfaceType,
}

impl SurfToAnaSurf {
    /// Default (`cxx:727-732`).
    pub fn new() -> Self {
        Self {
            surf: None,
            gap: -1.0,
            conv_type: ConvType::Simplest,
            target: SurfaceType::Plane,
        }
    }

    /// `SurfToAnaSurf(S)` (`cxx:736-742`).
    pub fn with_surface(s: Arc<dyn Surface>) -> Self {
        let mut this = Self::new();
        this.init(s);
        this
    }

    /// `Init` (`cxx:746-749`).
    pub fn init(&mut self, s: Arc<dyn Surface>) {
        self.surf = Some(s);
    }

    pub fn set_conv_type(&mut self, t: ConvType) {
        self.conv_type = t;
    }

    pub fn set_target(&mut self, t: SurfaceType) {
        self.target = t;
    }

    pub fn gap(&self) -> f64 {
        self.gap
    }

    /// `ConvertToAnalytical(InitialToler)` (`cxx:753-774`).
    pub fn convert_to_analytical(&mut self, initial_toler: f64) -> Option<Arc<dyn Surface>> {
        let surf = self.surf.as_ref()?;
        let (mut u1, mut u2) = surf.u_range();
        let (mut v1, mut v2) = surf.v_range();
        if Precision::is_infinite(u1) && Precision::is_infinite(u2) {
            u1 = -1.0;
            u2 = 1.0;
        }
        if Precision::is_infinite(v1) && Precision::is_infinite(v2) {
            v1 = -1.0;
            v2 = 1.0;
            if let (Some(bc), Some(ax)) = (surf.revolution_basis_curve(), surf.revolution_axis()) {
                let rev = GeomSurfaceOfRevolution::new(bc, ax);
                check_v_trim_for_rev_surf(&rev, &mut v1, &mut v2);
            }
        }
        self.convert_to_analytical_uv(initial_toler, u1, u2, v1, v2)
    }

}

impl Default for SurfToAnaSurf {
    fn default() -> Self {
        Self::new()
    }
}
