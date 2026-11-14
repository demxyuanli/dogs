//! Spot-face checks for `ShapeAnalysis_CheckSmallFace`.

use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::precision::CONFUSION;
use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Face, Vertex};
use crate::shape_extend::{SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2};
use crate::tgeometry::VertexGeom;
use crate::topo_tools::{
    children_keep_orientation, edges_of, explorer_shapes, is_same, vertices_of,
};

use super::helpers::{min_max_pnt, min_max_small};
use super::ShapeAnalysisCheckSmallFace;

impl ShapeAnalysisCheckSmallFace {
    /// `IsSpotFace` (`cxx:132-230`). Returns 0 / 1 / 2.
    pub fn is_spot_face(&self, face: &Face, tol: f64) -> (i32, GpPnt, f64) {
        let mut toler = tol;
        let mut is_wir = false;
        for child in children_keep_orientation(&face.0) {
            if child.shape_type() == ShapeType::Wire {
                is_wir = true;
                break;
            }
        }
        if !is_wir {
            return (1, GpPnt::new(0.0, 0.0, 0.0), 0.0);
        }

        let mut nbv = 0i32;
        let mut minx = 0.0;
        let mut miny = 0.0;
        let mut minz = 0.0;
        let mut maxx = f64::INFINITY;
        let mut maxy = f64::INFINITY;
        let mut maxz = f64::INFINITY;
        let mut v0: Option<Vertex> = None;
        let mut same = true;
        for v in vertices_of(&face.0) {
            if v0.is_none() {
                v0 = Some(v.clone());
            } else if same {
                if !is_same(&v0.as_ref().unwrap().0, &v.0) {
                    same = false;
                }
            }
            let pnt = BRepTool::vertex_point(&v);
            min_max_pnt(
                &pnt, &mut nbv, &mut minx, &mut miny, &mut minz, &mut maxx, &mut maxy, &mut maxz,
            );
            if tol < 0.0 {
                let tolv = BRepTool::vertex_tolerance(&v);
                if tolv > toler {
                    toler = tolv;
                }
            }
        }

        if !min_max_small(minx, miny, minz, maxx, maxy, maxz, toler) {
            return (0, GpPnt::new(0.0, 0.0, 0.0), 0.0);
        }

        for e in edges_of(&face.0) {
            let Some(c3d) = BRepTool::edge_curve(&e) else {
                continue;
            };
            let (cf, cl) = BRepTool::edge_parameters(&e);
            let debut = c3d.d0(cf);
            let milieu = c3d.d0((cf + cl) / 2.0);
            if debut.square_distance(&milieu) > toler * toler {
                return (0, GpPnt::new(0.0, 0.0, 0.0), 0.0);
            }
        }

        let spot = GpPnt::new(
            (minx + maxx) / 2.0,
            (miny + maxy) / 2.0,
            (minz + maxz) / 2.0,
        );
        let mut spotol = maxx - minx;
        spotol = spotol.max(maxy - miny);
        spotol = spotol.max(maxz - minz) / 2.0;
        (if same { 2 } else { 1 }, spot, spotol)
    }

    /// `CheckSpotFace` (`cxx:234-255`).
    pub fn check_spot_face(&mut self, face: &Face, tol: f64) -> bool {
        let (stat, _, _) = self.is_spot_face(face, tol);
        if stat == 0 {
            return false;
        }
        match stat {
            1 => self.status_spot = SHAPEEXTEND_DONE1,
            2 => self.status_spot = SHAPEEXTEND_DONE2,
            _ => {}
        }
        true
    }
}
/// Spot-face replacement helper used by `ShapeFix_FixSmallFace`.
pub fn average_spot_vertex(face: &Face, tol: f64) -> Option<Vertex> {
    let analyzer = ShapeAnalysisCheckSmallFace::new();
    let (stat, spot, spotol) = analyzer.is_spot_face(face, tol);
    if stat == 0 {
        return None;
    }
    let mut max_tol = spotol;
    for v in vertices_of(&face.0) {
        max_tol = max_tol.max(BRepTool::vertex_tolerance(&v));
    }
    let b = TopoBuilder::new();
    let v = b.make_vertex(spot, max_tol);
    let _ = Arc::new(VertexGeom {
        point: spot,
        tolerance: max_tol,
    });
    let _ = CONFUSION;
    let _ = explorer_shapes;
    Some(v)
}
