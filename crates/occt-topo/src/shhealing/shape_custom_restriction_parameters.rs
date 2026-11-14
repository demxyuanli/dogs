//! `ShapeCustom_RestrictionParameters` (`ShapeCustom_RestrictionParameters.cxx`).

/// `ShapeCustom_RestrictionParameters` (`ShapeCustom_RestrictionParameters.hxx`).
#[derive(Debug, Clone, PartialEq)]
pub struct ShapeCustomRestrictionParameters {
    /// `myGMaxSeg` (`cxx:25`).
    pub g_max_seg: i32,
    /// `myGMaxDegree` (`cxx:26`).
    pub g_max_degree: i32,
    /// `myConvPlane` (`cxx:28`).
    pub conv_plane: bool,
    /// `myConvConicalSurf` (`cxx:31`).
    pub conv_conical_surf: bool,
    /// `myConvSphericalSurf` (`cxx:32`).
    pub conv_spherical_surf: bool,
    /// `myConvCylindricalSurf` (`cxx:33`).
    pub conv_cylindrical_surf: bool,
    /// `myConvToroidalSurf` (`cxx:34`).
    pub conv_toroidal_surf: bool,
    /// `myConvBezierSurf` (`cxx:36`).
    pub conv_bezier_surf: bool,
    /// `myConvRevolSurf` (`cxx:37`).
    pub conv_revol_surf: bool,
    /// `myConvExtrSurf` (`cxx:38`).
    pub conv_extr_surf: bool,
    /// `myConvOffsetSurf` (`cxx:39`).
    pub conv_offset_surf: bool,
    /// `mySegmentSurfaceMode` (`cxx:40`).
    pub segment_surface_mode: bool,
    /// `myConvCurve3d` (`cxx:41`).
    pub conv_curve3d: bool,
    /// `myConvOffsetCurv3d` (`cxx:42`).
    pub conv_offset_curv3d: bool,
    /// `myConvCurve2d` (`cxx:43`).
    pub conv_curve2d: bool,
    /// `myConvOffsetCurv2d` (`cxx:44`).
    pub conv_offset_curv2d: bool,
}

impl Default for ShapeCustomRestrictionParameters {
    /// `ShapeCustom_RestrictionParameters()` (`cxx:23-45`).
    fn default() -> Self {
        Self {
            g_max_seg: 10000,
            g_max_degree: 15,
            conv_plane: false,
            conv_conical_surf: false,
            conv_spherical_surf: false,
            conv_cylindrical_surf: false,
            conv_toroidal_surf: false,
            conv_bezier_surf: false,
            conv_revol_surf: true,
            conv_extr_surf: true,
            conv_offset_surf: true,
            segment_surface_mode: true,
            conv_curve3d: true,
            conv_offset_curv3d: true,
            conv_curve2d: true,
            conv_offset_curv2d: true,
        }
    }
}

impl ShapeCustomRestrictionParameters {
    pub fn new() -> Self {
        Self::default()
    }
}
