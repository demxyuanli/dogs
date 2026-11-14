//! `ShapeCustom_BSplineRestriction`
//! (`ShapeCustom_BSplineRestriction.cxx`, ~1881 lines).

mod convert_curve;
mod convert_curve2d;
mod convert_surface;
mod helpers;

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape;
use occt_core::precision::{Precision, APPROXIMATION, CONFUSION};
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face};
use crate::shhealing::shape_custom_restriction_parameters::ShapeCustomRestrictionParameters;

/// `ShapeCustom_BSplineRestriction`.
pub struct ShapeCustomBSplineRestriction {
    pub(crate) approx_surface_flag: bool,
    pub(crate) approx_curve3d_flag: bool,
    pub(crate) approx_curve2d_flag: bool,
    pub(crate) tol3d: f64,
    pub(crate) tol2d: f64,
    pub(crate) continuity3d: Shape,
    pub(crate) continuity2d: Shape,
    pub(crate) max_degree: i32,
    pub(crate) nb_max_seg: i32,
    /// `myDeg` — prefer raising segment budget over degree (`cxx:166`).
    pub(crate) priority_degree: bool,
    pub(crate) rational: bool,
    pub(crate) params: ShapeCustomRestrictionParameters,
    pub(crate) curve3d_error: f64,
    pub(crate) curve2d_error: f64,
    pub(crate) surface_error: f64,
    /// `myConvert` (`cxx:164`).
    pub(crate) convert: bool,
    /// `myNbOfSpan` (`cxx:163`).
    pub(crate) nb_of_span: i32,
}

impl Default for ShapeCustomBSplineRestriction {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeCustomBSplineRestriction {
    pub fn new() -> Self {
        Self {
            approx_surface_flag: true,
            approx_curve3d_flag: true,
            approx_curve2d_flag: true,
            tol3d: APPROXIMATION,
            tol2d: CONFUSION,
            continuity3d: Shape::C1,
            continuity2d: Shape::C1,
            max_degree: 9,
            nb_max_seg: 10000,
            priority_degree: true,
            rational: false,
            params: ShapeCustomRestrictionParameters::new(),
            curve3d_error: 0.0,
            curve2d_error: 0.0,
            surface_error: 0.0,
            convert: false,
            nb_of_span: 0,
        }
    }

    /// `NewSurface` (`cxx:239-312` control flow).
    pub fn new_surface(
        &mut self,
        face: &Face,
        s: &mut Option<Arc<dyn Surface>>,
        tol: &mut f64,
        rev_wires: &mut bool,
        rev_face: &mut bool,
    ) -> bool {
        *rev_wires = false;
        *rev_face = false;
        if !self.approx_surface_flag {
            return false;
        }
        self.convert = false;
        let Some(surf) = BRepTool::face_surface(face) else {
            return false;
        };
        let mut is_of = true;
        if self.params.conv_offset_surf {
            is_of = false;
        }
        let (mut uf, mut ul) = surf.u_range();
        let (mut vf, mut vl) = surf.v_range();
        // `BRepTools::UVBounds` (`ShapeCustom_BSplineRestriction.cxx:442-461`).
        let (umin, umax, vmin, vmax) = BRepTool::uv_bounds(face);
        if self.params.segment_surface_mode {
            uf = umin;
            ul = umax;
            vf = vmin;
            vl = vmax;
        } else {
            if Precision::is_infinite(uf) || Precision::is_infinite(ul) {
                uf = umin;
                ul = umax;
            }
            if Precision::is_infinite(vf) || Precision::is_infinite(vl) {
                vf = vmin;
                vl = vmax;
            }
        }
        let is_conv = if let Some(out) = self.convert_surface(surf.as_ref(), uf, ul, vf, vl, is_of)
        {
            *s = Some(out);
            true
        } else {
            false
        };
        *tol = CONFUSION;
        is_conv
    }

    /// `NewCurve` (`cxx:1007-1084` reduced): ConvertCurve when approx flag set.
    pub fn new_curve(
        &mut self,
        edge: &Edge,
        c: &mut Option<Arc<dyn Curve>>,
        tol: &mut f64,
    ) -> bool {
        if !self.approx_curve3d_flag {
            return false;
        }
        *tol = BRepTool::edge_tolerance(edge);
        let Some(curve) = BRepTool::edge_curve(edge) else {
            return false;
        };
        let mut is_of = true;
        if self.params.conv_offset_curv3d {
            is_of = false;
        }
        let first = curve.first_parameter();
        let last = curve.last_parameter();
        let mut tol_cur = *tol;
        if let Some(out) =
            self.convert_curve(curve.as_ref(), false, first, last, &mut tol_cur, is_of)
        {
            *c = Some(out);
            *tol = BRepTool::edge_tolerance(edge);
            return true;
        }
        false
    }

    /// `NewCurve2d` entry that drives `ConvertCurve2d` (`cxx:1411-1495` reduced).
    pub fn new_curve2d(
        &mut self,
        edge: &Edge,
        _face: &Face,
        c: &mut Option<Arc<dyn Curve2d>>,
        tol: &mut f64,
        curve2d: Option<&dyn Curve2d>,
        first: f64,
        last: f64,
    ) -> bool {
        if !self.approx_curve2d_flag {
            return false;
        }
        let Some(curve) = curve2d else {
            return false;
        };
        let mut is_of = true;
        if self.params.conv_offset_curv2d {
            is_of = false;
        }
        let mut tol_cur = *tol;
        if let Some(out) = self.convert_curve2d(curve, false, first, last, &mut tol_cur, is_of) {
            *c = Some(out);
            *tol = BRepTool::edge_tolerance(edge);
            return true;
        }
        false
    }
}
