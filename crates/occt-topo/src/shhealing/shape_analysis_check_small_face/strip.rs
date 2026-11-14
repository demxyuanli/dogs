//! Strip-face checks for `ShapeAnalysis_CheckSmallFace`.

use occt_geom::Curve;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Vertex};
use crate::shape_extend::SHAPEEXTEND_DONE1;
use crate::shape_extend::SHAPEEXTEND_DONE2;
use crate::shape_extend::SHAPEEXTEND_DONE3;
use crate::shhealing::shape_analysis_curve;
use crate::topo_tools::{edge_vertices, edges_of, is_same, vertices_of};

use super::helpers::{min_max_pnt, min_max_small, surface_poles};
use super::ShapeAnalysisCheckSmallFace;

impl ShapeAnalysisCheckSmallFace {
    /// `IsStripSupport` (`cxx:259-343`).
    pub fn is_strip_support(&mut self, face: &Face, tol: f64) -> bool {
        let mut toler = tol;
        if toler < 0.0 {
            toler = 1.0e-7;
        }
        let Some(surf) = BRepTool::face_surface(face) else {
            return false;
        };
        let poles = surface_poles(surf.as_ref());
        let Some((nbu, nbv, grid)) = poles else {
            return false;
        };

        let mut issmall = true;
        for iu in 0..nbu {
            let mut nb = 0i32;
            let mut minx = 0.0;
            let mut miny = 0.0;
            let mut minz = 0.0;
            let mut maxx = 0.0;
            let mut maxy = 0.0;
            let mut maxz = 0.0;
            for iv in 0..nbv {
                let unp = grid[iu * nbv + iv];
                min_max_pnt(
                    &unp, &mut nb, &mut minx, &mut miny, &mut minz, &mut maxx, &mut maxy, &mut maxz,
                );
            }
            if !min_max_small(minx, miny, minz, maxx, maxy, maxz, toler) {
                issmall = false;
                break;
            }
        }
        if issmall {
            self.status_strip = SHAPEEXTEND_DONE2;
            return true;
        }
        issmall = true;
        for iv in 0..nbv {
            let mut nb = 0i32;
            let mut minx = 0.0;
            let mut miny = 0.0;
            let mut minz = 0.0;
            let mut maxx = 0.0;
            let mut maxy = 0.0;
            let mut maxz = 0.0;
            for iu in 0..nbu {
                let unp = grid[iu * nbv + iv];
                min_max_pnt(
                    &unp, &mut nb, &mut minx, &mut miny, &mut minz, &mut maxx, &mut maxy, &mut maxz,
                );
            }
            if !min_max_small(minx, miny, minz, maxx, maxy, maxz, toler) {
                issmall = false;
                break;
            }
        }
        if issmall {
            self.status_strip = SHAPEEXTEND_DONE1;
            return true;
        }
        false
    }

    /// `CheckStripEdges` (`cxx:347-433`).
    pub fn check_strip_edges(&self, e1: &Edge, e2: &Edge, tol: f64) -> Option<f64> {
        let mut toler = tol;
        if tol < 0.0 {
            let tole = BRepTool::edge_tolerance(e1) + BRepTool::edge_tolerance(e2);
            if toler < tole / 2.0 {
                toler = tole / 2.0;
            }
        }
        let nbint = 10;
        let mut dmax = 0.0;
        let Some(c1) = BRepTool::edge_curve(e1) else {
            return None;
        };
        let Some(c2) = BRepTool::edge_curve(e2) else {
            return None;
        };
        let (mut cf1, mut cl1) = BRepTool::edge_parameters(e1);
        let (mut cf2, mut cl2) = BRepTool::edge_parameters(e2);
        cf1 = cf1.max(c1.first_parameter());
        cl1 = cl1.min(c1.last_parameter());
        cf2 = cf2.max(c2.first_parameter());
        cl2 = cl2.min(c2.last_parameter());

        let mut cd1 = (cl1 - cf1) / nbint as f64;
        let cd2 = (cl2 - cf2) / nbint as f64;
        let mut u = cf1;
        let mut f = cf2;
        let mut l = cl2;
        let mut use_c1 = true;
        for numcur in 0..2 {
            if numcur != 0 {
                use_c1 = false;
                cd1 = cd2;
                u = cf2;
                f = cf1;
                l = cl1;
            }
            for _ in 0..=nbint {
                let p1 = if use_c1 { c1.d0(u) } else { c2.d0(u) };
                let proj_curve: &dyn Curve = if use_c1 { c2.as_ref() } else { c1.as_ref() };
                let proj = shape_analysis_curve::project_adaptor_bounds(
                    proj_curve, &p1, toler, f, l, true,
                );
                if proj.param < f || proj.param > l {
                    return None;
                }
                if proj.distance > dmax {
                    dmax = proj.distance;
                }
                if proj.distance > toler {
                    return None;
                }
                u += cd1;
            }
        }
        if dmax < toler {
            Some(dmax)
        } else {
            None
        }
    }

    /// `FindStripEdges` (`cxx:437-512`).
    pub fn find_strip_edges(
        &mut self,
        face: &Face,
        tol: f64,
    ) -> Option<(Edge, Edge, f64)> {
        let mut e1: Option<Edge> = None;
        let mut e2: Option<Edge> = None;
        let mut nb = 0i32;
        for e in edges_of(&face.0) {
            if nb == 1 && e1.as_ref().is_some_and(|a| is_same(&a.0, &e.0)) {
                continue;
            }
            let (v1, v2) = edge_vertices(&e);
            let (Some(v1), Some(v2)) = (v1, v2) else {
                continue;
            };
            let p1 = BRepTool::vertex_point(&v1);
            let p2 = BRepTool::vertex_point(&v2);
            let mut toler = tol;
            if toler <= 0.0 {
                toler = (BRepTool::vertex_tolerance(&v1) + BRepTool::vertex_tolerance(&v2)) / 2.0;
            }
            let dist = p1.distance(&p2);
            let mut is_null_length = true;
            if let Some(cc) = BRepTool::edge_curve(&e) {
                let (cf, cl) = BRepTool::edge_parameters(&e);
                let pp = cc.d0((cf + cl) / 2.0);
                if pp.distance(&p1) < toler && pp.distance(&p2) < toler {
                    continue;
                }
                is_null_length = false;
            }
            if dist <= toler && is_null_length {
                continue;
            }
            nb += 1;
            if nb == 1 {
                e1 = Some(e);
            } else if nb == 2 {
                e2 = Some(e);
            } else {
                return None;
            }
        }
        let (Some(e1), Some(e2)) = (e1, e2) else {
            return None;
        };
        let Some(dmax) = self.check_strip_edges(&e1, &e2, tol) else {
            return None;
        };
        self.status_strip = SHAPEEXTEND_DONE3;
        Some((e1, e2, dmax))
    }

    /// `CheckSingleStrip` (`cxx:516-651`).
    pub fn check_single_strip(
        &mut self,
        face: &Face,
        tol: f64,
    ) -> Option<(Edge, Edge)> {
        let mut toler = tol;
        let mut v1: Option<Vertex> = None;
        let mut v2: Option<Vertex> = None;
        for v in vertices_of(&face.0) {
            if v1.is_none() {
                v1 = Some(v);
            } else if is_same(&v1.as_ref().unwrap().0, &v.0) {
                continue;
            } else if v2.is_none() {
                v2 = Some(v);
            } else if is_same(&v2.as_ref().unwrap().0, &v.0) {
                continue;
            } else {
                return None;
            }
        }

        let mut e1: Option<Edge> = None;
        let mut e2: Option<Edge> = None;
        let mut nb = 0i32;
        for e in edges_of(&face.0) {
            if nb == 1 && e1.as_ref().is_some_and(|a| is_same(&a.0, &e.0)) {
                continue;
            }
            let (va, vb) = edge_vertices(&e);
            let (Some(va), Some(vb)) = (va, vb) else {
                continue;
            };
            if tol < 0.0 {
                for vv in [&va, &vb] {
                    let tolv = BRepTool::vertex_tolerance(vv);
                    if toler < tolv {
                        toler = tolv;
                    }
                }
            }
            if is_same(&va.0, &vb.0) {
                if BRepTool::is_degenerated(&e) {
                    continue;
                }
                let Some(c3d) = BRepTool::edge_curve(&e) else {
                    continue;
                };
                let (cf, cl) = BRepTool::edge_parameters(&e);
                let mut np = 0i32;
                let mut minx = 0.0;
                let mut miny = 0.0;
                let mut minz = 0.0;
                let mut maxx = 0.0;
                let mut maxy = 0.0;
                let mut maxz = 0.0;
                for u in [cf, cl, (cf + cl) / 2.0] {
                    min_max_pnt(
                        &c3d.d0(u),
                        &mut np,
                        &mut minx,
                        &mut miny,
                        &mut minz,
                        &mut maxx,
                        &mut maxy,
                        &mut maxz,
                    );
                }
                if !min_max_small(minx, miny, minz, maxx, maxy, maxz, toler) {
                    return None;
                }
            } else {
                nb += 1;
                if nb > 2 {
                    return None;
                }
                if nb == 1 {
                    let _ = (va, vb);
                    e1 = Some(e);
                } else if nb == 2 {
                    e2 = Some(e);
                } else {
                    return None;
                }
            }
        }
        if nb < 2 {
            return None;
        }
        let (Some(e1), Some(e2)) = (e1, e2) else {
            return None;
        };
        if self.check_strip_edges(&e1, &e2, tol).is_none() {
            return None;
        }
        self.status_strip = SHAPEEXTEND_DONE3;
        Some((e1, e2))
    }

    /// `CheckStripFace` (`cxx:655-677`).
    pub fn check_strip_face(&mut self, face: &Face, tol: f64) -> Option<(Edge, Edge)> {
        if let Some(pair) = self.check_single_strip(face, tol) {
            return Some(pair);
        }
        self.find_strip_edges(face, tol)
            .map(|(e1, e2, _)| (e1, e2))
    }
}