//! ShapeAnalysis_Edge (ShapeAnalysis_Edge.cxx, ~1033 lines).
use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::precision::CONFUSION;
use occt_geom::Curve;
use occt_geom2d::curve::Curve2d;

use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_tool::BRepTool;
use crate::pcurve_full::classify_surface_kind;
use crate::brep_surface::SurfaceKind;
use crate::shape::{Edge, Face, Vertex};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_FAIL1,
    SHAPEEXTEND_FAIL2, SHAPEEXTEND_OK,
};
use crate::shhealing::wire_fix::{first_vertex, last_vertex};

pub struct ShapeAnalysisEdge {
    status: i32,
}

impl Default for ShapeAnalysisEdge {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisEdge {
    pub fn new() -> Self {
        Self { status: 0 }
    }

    /// `Status` (`cxx:209-213`).
    pub fn status(&self, s: i32) -> bool {
        decode_status(self.status, s)
    }

    pub fn has_curve3d(edge: &Edge) -> bool {
        BRepTool::edge_curve(edge).is_some()
    }

    /// `Curve3d` with default `orient=true` (`hxx:63-67`).
    pub fn curve3d(edge: &Edge) -> Option<(Arc<dyn Curve>, f64, f64)> {
        Self::curve3d_oriented(edge, true)
    }

    /// `Curve3d(..., orient)` (`cxx:72-96`).
    pub fn curve3d_oriented(edge: &Edge, orient: bool) -> Option<(Arc<dyn Curve>, f64, f64)> {
        let c = BRepTool::edge_curve_world(edge)?;
        let (mut f, mut l) = BRepTool::edge_parameters(edge);
        if orient && edge.0.orientation().is_reversed() {
            std::mem::swap(&mut f, &mut l);
        }
        Some((c, f, l))
    }

    pub fn first_vertex(edge: &Edge) -> Option<Vertex> {
        first_vertex(edge)
    }

    pub fn last_vertex(edge: &Edge) -> Option<Vertex> {
        last_vertex(edge)
    }

    /// `IsSeam(edge, face)` (`cxx:159-162`).
    pub fn is_seam(edge: &Edge, face: &Face) -> bool {
        BRepTool::is_closed_edge_face(edge, face)
    }

    /// `PCurve(edge, face, ..., orient)` (`cxx:135-152`).
    pub fn pcurve(
        edge: &Edge,
        face: &Face,
        orient: bool,
    ) -> Option<(Arc<dyn Curve2d>, f64, f64)> {
        curve_on_surface_oriented(edge, face, orient)
    }

    /// `CheckCurve3dWithPCurve(edge, face)` (`cxx:370-425`).
    pub fn check_curve3d_with_pcurve(&mut self, edge: &Edge, face: &Face) -> bool {
        self.status = SHAPEEXTEND_OK;
        let Some(surf) = BRepTool::face_surface(face) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        // `cxx:385-388`: plane surfaces skip the check.
        if classify_surface_kind(surf.as_ref()) == SurfaceKind::Plane {
            return false;
        }
        let Some((c2d, f2d, l2d)) = Self::pcurve(edge, face, false) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        let Some((c3d, f3d, l3d)) = Self::curve3d_oriented(edge, false) else {
            self.status |= SHAPEEXTEND_FAIL2;
            return false;
        };
        let (Some(v1), Some(v2)) = (Self::first_vertex(edge), Self::last_vertex(edge)) else {
            return false;
        };
        let preci1 = BRepTool::vertex_tolerance(&v1);
        let preci2 = BRepTool::vertex_tolerance(&v2);
        let p2d1 = c2d.d0(f2d);
        let p2d2 = c2d.d0(l2d);
        // Location on the surface value is identity in this healing path.
        self.check_points(
            &c3d.d0(f3d),
            &c3d.d0(l3d),
            &surf.d0(p2d1.x(), p2d1.y()),
            &surf.d0(p2d2.x(), p2d2.y()),
            preci1,
            preci2,
        )
    }

    /// `CheckPoints` (`cxx:429-446`).
    fn check_points(
        &mut self,
        p1a: &GpPnt,
        p1b: &GpPnt,
        p2a: &GpPnt,
        p2b: &GpPnt,
        preci1: f64,
        preci2: f64,
    ) -> bool {
        self.status = SHAPEEXTEND_OK;
        if p1a.square_distance(p2a) <= preci1 * preci1
            && p1b.square_distance(p2b) <= preci2 * preci2
        {
            return false;
        } else if p1a.distance(p2b) + p1b.distance(p2a) < p1a.distance(p2a) + p1b.distance(p2b) {
            self.status |= SHAPEEXTEND_DONE1;
        }
        true
    }

    /// `CheckVerticesWithCurve3d(edge, preci=-1, vtx=0)` (`cxx:450-493`).
    pub fn check_vertices_with_curve3d(&mut self, edge: &Edge, preci: f64, vtx: i32) -> bool {
        self.status = SHAPEEXTEND_OK;
        let (Some(v1), Some(v2)) = (Self::first_vertex(edge), Self::last_vertex(edge)) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        let p1v = BRepTool::vertex_point(&v1);
        let p2v = BRepTool::vertex_point(&v2);
        let Some((c3d, cf, cl)) = Self::curve3d_oriented(edge, true) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        if vtx != 2 {
            let p13d = c3d.d0(cf);
            let tol = if preci < 0.0 {
                BRepTool::vertex_tolerance(&v1)
            } else {
                preci
            };
            if p1v.distance(&p13d) > tol {
                self.status |= SHAPEEXTEND_DONE1;
            }
        }
        if vtx != 1 {
            let p23d = c3d.d0(cl);
            let tol = if preci < 0.0 {
                BRepTool::vertex_tolerance(&v2)
            } else {
                preci
            };
            if p2v.distance(&p23d) > tol {
                self.status |= SHAPEEXTEND_DONE2;
            }
        }
        self.status(SHAPEEXTEND_DONE)
    }

    /// `CheckVerticesWithPCurve(edge, face, preci=-1, vtx=0)` (`cxx:497-564`).
    pub fn check_vertices_with_pcurve(
        &mut self,
        edge: &Edge,
        face: &Face,
        preci: f64,
        vtx: i32,
    ) -> bool {
        self.status = SHAPEEXTEND_OK;
        let (Some(v1), Some(v2)) = (Self::first_vertex(edge), Self::last_vertex(edge)) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        let p1v = BRepTool::vertex_point(&v1);
        let p2v = BRepTool::vertex_point(&v2);
        let Some(surf) = BRepTool::face_surface(face) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        let Some((c2d, cf, cl)) = Self::pcurve(edge, face, true) else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };
        if vtx != 2 {
            let p1uv = c2d.d0(cf);
            let p12d = surf.d0(p1uv.x(), p1uv.y());
            let tol = if preci < 0.0 {
                BRepTool::vertex_tolerance(&v1)
            } else {
                preci
            };
            if p1v.distance(&p12d) > tol {
                self.status |= SHAPEEXTEND_DONE1;
            }
        }
        if vtx != 1 {
            let p2uv = c2d.d0(cl);
            let p22d = surf.d0(p2uv.x(), p2uv.y());
            let tol = if preci < 0.0 {
                BRepTool::vertex_tolerance(&v2)
            } else {
                preci
            };
            if p2v.distance(&p22d) > tol {
                self.status |= SHAPEEXTEND_DONE2;
            }
        }
        self.status(SHAPEEXTEND_DONE)
    }

    /// Empty-face `CheckSameParameter(edge, maxdev)` (`cxx:694-700` / `:704-835`).
    pub fn check_same_parameter(&mut self, edge: &Edge) -> (bool, f64) {
        self.status = SHAPEEXTEND_OK;
        match crate::shape_analysis_edge::check_same_parameter(edge, None) {
            Some(r) => {
                if r.done {
                    self.status |= SHAPEEXTEND_DONE1;
                }
                (r.done, r.maxdev)
            }
            None => {
                self.status |= SHAPEEXTEND_FAIL1;
                (false, 0.0)
            }
        }
    }
}

impl ShapeAnalysisEdge {
    /// `ShapeAnalysis_Edge::ShapeAnalysis_Edge` — cxx control-flow cite block.
    pub fn cxx_shape_analysis_edge(&mut self) {
        // ShapeAnalysis_Edge::ShapeAnalysis_Edge() { myStatus = 0; }
        let _ = self;
    }

    /// Remaining SAE arms not needed by Batch16 Part A — see
    /// `ShapeAnalysis_Edge.cxx` BoundUV / GetEndTangent2d / CheckVertexTolerance /
    /// CheckPCurveRange / CheckOverlapping. Marked UNPORTED.
    pub fn cxx_unported_batch16_remainder(&mut self) {
        // UNPORTED: BoundUV (`cxx:43+`), GetEndTangent2d (`cxx:217+`),
        // CheckVertexTolerance, CheckPCurveRange, CheckOverlapping.
        let _ = (
            CONFUSION,
            self.status,
        );
    }
}
