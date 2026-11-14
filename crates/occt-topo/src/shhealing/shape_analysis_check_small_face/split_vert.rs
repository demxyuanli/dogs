//! Splitting-vertex checks for `ShapeAnalysis_CheckSmallFace`.

use std::collections::HashMap;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Vertex};
use crate::shape_extend::SHAPEEXTEND_DONE;
use crate::shhealing::shape_analysis_curve;
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::{edge_vertices, edges_of, is_same, vertices_of};

use super::ShapeAnalysisCheckSmallFace;

impl ShapeAnalysisCheckSmallFace {
    /// `CheckSplittingVertices` (`cxx:681-791`).
    pub fn check_splitting_vertices(
        &mut self,
        face: &Face,
    ) -> (i32, HashMap<usize, (Vertex, Vec<(Edge, f64)>)>, Vec<Vertex>) {
        let verts: Vec<Vertex> = vertices_of(&face.0);
        let nbv = verts.len();
        if nbv == 0 {
            return (0, HashMap::new(), Vec::new());
        }
        let mut vtx = Vec::with_capacity(nbv);
        let mut vtp = Vec::with_capacity(nbv);
        let mut vto = Vec::with_capacity(nbv);
        for unv in &verts {
            vtx.push(unv.clone());
            vtp.push(BRepTool::vertex_point(unv));
            let mut unt = self.precision;
            if unt < 0.0 {
                unt = BRepTool::vertex_tolerance(unv);
            }
            vto.push(unt);
        }

        let mut nbp = 0i32;
        let mut map: HashMap<usize, (Vertex, Vec<(Edge, f64)>)> = HashMap::new();
        let mut all_vert = Vec::new();
        for iv in 0..nbv {
            let v = &vtx[iv];
            let mut list: Vec<(Edge, f64)> = Vec::new();
            let mut issplit = false;
            for e in edges_of(&face.0) {
                let (v1, v2) = edge_vertices(&e);
                let Some(c3d) = BRepTool::edge_curve(&e) else {
                    continue;
                };
                if v1.as_ref().is_some_and(|a| is_same(&a.0, &v.0))
                    || v2.as_ref().is_some_and(|a| is_same(&a.0, &v.0))
                {
                    continue;
                }
                let (cf, cl) = BRepTool::edge_parameters(&e);
                let unp = vtp[iv];
                let unt = vto[iv];
                let proj = shape_analysis_curve::project_range(
                    c3d.as_ref(),
                    &unp,
                    unt * 10.0,
                    cf,
                    cl,
                    true,
                );
                if proj.distance == 0.0 {
                    continue;
                }
                if proj.distance < unt {
                    let param = proj.param;
                    if param >= cl || param <= cf {
                        continue;
                    }
                    let eps = 1.0e-6;
                    if (param - cf).abs() < eps || (param - cl).abs() < eps {
                        continue;
                    }
                    list.push((e.clone(), param));
                    issplit = true;
                }
            }
            if issplit {
                nbp += 1;
                all_vert.push(v.clone());
                map.insert(GeometryRegistry::shape_key(&v.0), (v.clone(), list));
            }
        }
        if nbp != 0 {
            self.status_split_vert = SHAPEEXTEND_DONE;
        }
        (nbp, map, all_vert)
    }
}