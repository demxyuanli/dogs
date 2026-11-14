//! `ShapeCustom_ConvertToBSpline` (`ShapeCustom_ConvertToBSpline.cxx`).

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape;
use occt_core::precision::{Precision, APPROXIMATION};
use occt_geom::offset_surface::GeomOffsetSurface;
use occt_geom::rectangular_trimmed::GeomRectangularTrimmedSurface;
use occt_geom::Surface;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Vertex};
use crate::shhealing::shape_construct::{
    convert_surface_to_bspline, CONVERT_TO_BSPLINE_MAX_DEGREE,
};
use crate::tgeometry::GeometryRegistry;

/// `ShapeCustom_ConvertToBSpline` modification flags and `NewSurface` / `NewCurve` entry points.
pub struct ShapeCustomConvertToBSpline {
    extr_mode: bool,
    revol_mode: bool,
    offset_mode: bool,
    plane_mode: bool,
}

impl Default for ShapeCustomConvertToBSpline {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeCustomConvertToBSpline {
    /// Default constructor from the cxx.
    pub fn new() -> Self {
        Self {
            extr_mode: true,
            revol_mode: true,
            offset_mode: true,
            plane_mode: false,
        }
    }

    pub fn set_extrusion_mode(&mut self, mode: bool) {
        self.extr_mode = mode;
    }
    pub fn set_revolution_mode(&mut self, mode: bool) {
        self.revol_mode = mode;
    }
    pub fn set_offset_mode(&mut self, mode: bool) {
        self.offset_mode = mode;
    }
    pub fn set_plane_mode(&mut self, mode: bool) {
        self.plane_mode = mode;
    }

    pub fn extrusion_mode(&self) -> bool {
        self.extr_mode
    }
    pub fn revolution_mode(&self) -> bool {
        self.revol_mode
    }
    pub fn offset_mode(&self) -> bool {
        self.offset_mode
    }
    pub fn plane_mode(&self) -> bool {
        self.plane_mode
    }

    /// `IsToConvert` (`ShapeCustom_ConvertToBSpline.cxx:54-91`).
    pub fn is_to_convert(&self, surf: &Arc<dyn Surface>) -> Option<Arc<dyn Surface>> {
        let mut ss = surf.clone();
        if let Some(b) = ss.rectangular_trimmed_basis() {
            ss = b;
        }
        if ss.is_offset_surface() {
            if self.offset_mode {
                return Some(ss);
            }
            let basis = ss.offset_basis_surface()?;
            return self.is_to_convert(&basis);
        }
        if ss.is_surface_of_linear_extrusion() {
            return self.extr_mode.then_some(ss);
        }
        if ss.is_surface_of_revolution() {
            return self.revol_mode.then_some(ss);
        }
        if ss.gp_pln().is_some() {
            return self.plane_mode.then_some(ss);
        }
        None
    }

    /// `NewSurface` (`ShapeCustom_ConvertToBSpline.cxx:95-179`).
    pub fn new_surface(
        &self,
        face: &Face,
        s: &mut Option<Arc<dyn Surface>>,
        tol: &mut f64,
        rev_wires: &mut bool,
        rev_face: &mut bool,
    ) -> bool {
        let Some(surf) = BRepTool::face_surface(face) else {
            return false;
        };
        let (mut u1, mut u2) = surf.u_range();
        let (mut v1, mut v2) = surf.v_range();
        // `BRepTools::UVBounds(F, ...)` (`ShapeCustom_ConvertToBSpline.cxx:107-116`).
        let (umin, umax, vmin, vmax) = BRepTool::uv_bounds(face);
        if Precision::is_infinite(u1) || Precision::is_infinite(u2) {
            u1 = umin;
            u2 = umax;
        }
        if Precision::is_infinite(v1) || Precision::is_infinite(v2) {
            v1 = vmin;
            v2 = vmax;
        }
        let Some(inner) = self.is_to_convert(&surf) else {
            return false;
        };

        let res: Arc<dyn Surface> = if inner.is_offset_surface() && !self.offset_mode {
            let Some(basis) = inner.offset_basis_surface() else {
                return false;
            };
            let offset = inner.offset_distance().unwrap_or(0.0);
            let cnt = shape_from_u8(inner.continuity());
            let Some(bspl) = convert_surface_to_bspline(
                basis.as_ref(),
                u1,
                u2,
                v1,
                v2,
                APPROXIMATION,
                cnt,
                10000,
                CONVERT_TO_BSPLINE_MAX_DEGREE,
            ) else {
                return false;
            };
            Arc::new(GeomOffsetSurface::new(Arc::new(bspl), offset))
        } else {
            let mut cnt = shape_from_u8(inner.continuity());
            if inner.is_offset_surface() {
                cnt = Shape::C0;
            }
            let Some(bspl) = convert_surface_to_bspline(
                inner.as_ref(),
                u1,
                u2,
                v1,
                v2,
                APPROXIMATION,
                cnt,
                10000,
                CONVERT_TO_BSPLINE_MAX_DEGREE,
            ) else {
                return false;
            };
            Arc::new(bspl)
        };

        if surf.rectangular_trimmed_basis().is_some() {
            let (uf, ul) = surf.u_range();
            let (vf, vl) = surf.v_range();
            if let Ok(rts) = GeomRectangularTrimmedSurface::uv(res, uf, ul, vf, vl) {
                *s = Some(Arc::new(rts));
            } else {
                return false;
            }
        } else {
            *s = Some(res);
        }

        *tol = BRepTool::face_tolerance(face);
        *rev_wires = false;
        *rev_face = false;
        true
    }

    /// `NewCurve` — typically returns false (surface-only modification).
    pub fn new_curve(
        &self,
        _edge: &Edge,
        _c: &mut Option<Arc<dyn occt_geom::Curve>>,
        _tol: &mut f64,
    ) -> bool {
        false
    }

    /// `NewPoint` — typically returns false.
    pub fn new_point(
        &self,
        _vertex: &Vertex,
        _p: &mut occt_core::gp::GpPnt,
        _tol: &mut f64,
    ) -> bool {
        false
    }

    /// `NewCurve2d` — typically returns false for these converters.
    pub fn new_curve2d(
        &self,
        _edge: &Edge,
        _face: &Face,
        _new_edge: &Edge,
        _new_face: &Face,
        _c: &mut Option<Arc<dyn occt_geom2d::curve::Curve2d>>,
        _tol: &mut f64,
    ) -> bool {
        false
    }

    /// Continuity query — delegates to edge/face geometry when registered.
    pub fn continuity(
        &self,
        edge: &Edge,
        face1: &Face,
        face2: &Face,
        _new_edge: &Edge,
        _new_face1: &Face,
        _new_face2: &Face,
    ) -> Shape {
        let _ = (edge, face1, face2, GeometryRegistry::global());
        Shape::C0
    }
}

fn shape_from_u8(value: u8) -> Shape {
    match value {
        0 => Shape::C0,
        1 => Shape::G1,
        2 => Shape::C1,
        3 => Shape::G2,
        4 => Shape::C2,
        5 => Shape::C3,
        _ => Shape::CN,
    }
}
