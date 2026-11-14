//! `ShapeAnalysis_CheckSmallFace` (`ShapeAnalysis_CheckSmallFace.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::precision::{CONFUSION, Precision};
use occt_geom::Surface;
use occt_geom::Curve;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, Vertex, Wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3,
    SHAPEEXTEND_OK,
};
use crate::shhealing::shape_analysis_curve;
use crate::shhealing::wire_fix::{first_vertex, last_vertex};
use crate::tgeometry::{GeometryRegistry, VertexGeom};
use crate::topo_tools::{
    children_keep_orientation, edge_vertices, edges_of, explorer_shapes, is_same, vertices_of,
    wires_of_face,
};
use crate::builder::TopoBuilder;

/// `ShapeAnalysis_CheckSmallFace` (`ShapeAnalysis_CheckSmallFace.hxx`).
#[derive(Clone)]
pub struct ShapeAnalysisCheckSmallFace {
    status: i32,
    status_spot: i32,
    status_strip: i32,
    status_pin: i32,
    status_twisted: i32,
    status_split_vert: i32,
    status_pin_face: i32,
    status_pin_edges: i32,
    /// `myPrecision` (`hxx:213`).
    precision: f64,
}

impl Default for ShapeAnalysisCheckSmallFace {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisCheckSmallFace {
    /// `ShapeAnalysis_CheckSmallFace()` (`cxx:58-65`).
    pub fn new() -> Self {
        Self {
            status: SHAPEEXTEND_OK,
            status_spot: SHAPEEXTEND_OK,
            status_strip: SHAPEEXTEND_OK,
            status_pin: SHAPEEXTEND_OK,
            status_twisted: SHAPEEXTEND_OK,
            status_split_vert: SHAPEEXTEND_OK,
            status_pin_face: SHAPEEXTEND_OK,
            status_pin_edges: SHAPEEXTEND_OK,
            precision: -1.0,
        }
    }

    /// `SetTolerance(tol)` (`hxx:183`).
    pub fn set_tolerance(&mut self, tol: f64) {
        self.precision = tol;
    }

    /// `Tolerance()` (`hxx:187`).
    pub fn tolerance(&self) -> f64 {
        self.precision
    }

    pub fn status(&self, s: i32) -> bool {
        decode_status(self.status, s)
    }
    pub fn status_spot(&self, s: i32) -> bool {
        decode_status(self.status_spot, s)
    }
    pub fn status_strip(&self, s: i32) -> bool {
        decode_status(self.status_strip, s)
    }
    pub fn status_pin(&self, s: i32) -> bool {
        decode_status(self.status_pin, s)
    }
    pub fn status_twisted(&self, s: i32) -> bool {
        decode_status(self.status_twisted, s)
    }
    pub fn status_split_vert(&self, s: i32) -> bool {
        decode_status(self.status_split_vert, s)
    }
    pub fn status_pin_face(&self, s: i32) -> bool {
        decode_status(self.status_pin_face, s)
    }
    pub fn status_pin_edges(&self, s: i32) -> bool {
        decode_status(self.status_pin_edges, s)
    }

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

    /// `CheckPin` (`cxx:848-958`).
    pub fn check_pin(&mut self, face: &Face) -> Option<(i32, i32)> {
        let Some(surf) = BRepTool::face_surface(face) else {
            return None;
        };
        if is_elementary_surface(surf.as_ref()) {
            return None;
        }
        let mut toler = self.precision;
        if toler < 0.0 {
            toler = 1.0e-4;
        }
        let tolpin = 1.0e-9;
        let Some((nbu, nbv, grid)) = surface_poles(surf.as_ref()) else {
            return None;
        };
        if nbu == 0 || nbv == 0 {
            return None;
        }

        let mut sens = 0i32;
        let mut whatrow = 0i32;
        let mut stat = iso_stat(&grid, nbu, nbv, 1, 1, tolpin, toler);
        if stat != 0 {
            sens = 1;
            whatrow = nbu as i32;
        }
        stat = iso_stat(&grid, nbu, nbv, 1, nbu, tolpin, toler);
        if stat != 0 {
            sens = 1;
            whatrow = nbu as i32;
        }
        stat = iso_stat(&grid, nbu, nbv, 2, 1, tolpin, toler);
        if stat != 0 {
            sens = 2;
            whatrow = 1;
        }
        stat = iso_stat(&grid, nbu, nbv, 2, nbv, tolpin, toler);
        if stat != 0 {
            sens = 2;
            whatrow = nbv as i32;
        }
        if sens == 0 {
            return None;
        }
        match stat {
            1 => self.status_pin = SHAPEEXTEND_DONE1,
            2 => self.status_pin = SHAPEEXTEND_DONE2,
            _ => {}
        }
        if stat == 1
            && (check_poles(&grid, nbu, nbv, 2, nbv)
                || check_poles(&grid, nbu, nbv, 2, 1)
                || check_poles(&grid, nbu, nbv, 1, nbu)
                || check_poles(&grid, nbu, nbv, 1, 1))
        {
            self.status_pin = SHAPEEXTEND_DONE3;
        }
        Some((whatrow, sens))
    }

    /// `CheckTwisted` (`cxx:972-1059`).
    pub fn check_twisted(&mut self, face: &Face) -> Option<(f64, f64)> {
        let Some(surf) = BRepTool::face_surface(face) else {
            return None;
        };
        if is_elementary_surface(surf.as_ref()) {
            return None;
        }
        let nbint = 5;
        let (umin, umax) = surf.u_range();
        let (vmin, _vmax) = surf.v_range();
        let du = (umax - umin) / nbint as f64;
        // OCCT `cxx:1001`: `dv = (umax - umin) / nbint` (uses U span).
        let dv = (umax - umin) / nbint as f64;
        let mut nx = vec![0.0; (nbint + 1) * (nbint + 1)];
        let mut ny = vec![0.0; (nbint + 1) * (nbint + 1)];
        let mut nz = vec![0.0; (nbint + 1) * (nbint + 1)];
        let mut u = umin;
        for iu in 1..=nbint {
            let mut v = vmin;
            for iv in 1..=nbint {
                let (_p, v1, v2) = surf.d1(u, v);
                let vx = v1.crossed(&v2);
                let idx = iu * (nbint + 1) + iv;
                nx[idx] = vx.x();
                ny[idx] = vx.y();
                nz[idx] = vx.z();
                v += dv;
            }
            u += du;
        }
        for iu in 1..nbint {
            for iv in 1..nbint {
                let i = iu * (nbint + 1) + iv;
                let i_v = iu * (nbint + 1) + (iv + 1);
                let i_u = (iu + 1) * (nbint + 1) + iv;
                if twisted_norm(nx[i], ny[i], nz[i], nx[i_v], ny[i_v], nz[i_v]) < 0.0
                    || twisted_norm(nx[i], ny[i], nz[i], nx[i_u], ny[i_u], nz[i_u]) < 0.0
                {
                    self.status_twisted = SHAPEEXTEND_DONE;
                    let paramu = umin + du * iu as f64 - du / 2.0;
                    let paramv = vmin + dv * iv as f64 - dv / 2.0;
                    return Some((paramu, paramv));
                }
            }
        }
        None
    }

    /// `CheckPinEdges` (`cxx:1203-1341`).
    pub fn check_pin_edges(
        &self,
        first: &Edge,
        second: &Edge,
        coef1: f64,
        coef2: f64,
        toler: f64,
    ) -> bool {
        let Some(c1) = BRepTool::edge_curve(first) else {
            return false;
        };
        let Some(c2) = BRepTool::edge_curve(second) else {
            return false;
        };
        let (cf1, cl1) = BRepTool::edge_parameters(first);
        let (cf2, cl2) = BRepTool::edge_parameters(second);
        let d1 = (cf1 - cl1) / coef1;
        let d2 = (cf2 - cl2) / coef2;
        let p1 = c1.d0(cf1);
        let p2 = c1.d0(cl1);
        let pp1 = c2.d0(cf2);
        let pp2 = c2.d0(cl2);
        let Some(shared) = last_vertex(first) else {
            return false;
        };
        let tol = if (toler + 1.0).abs() < f64::EPSILON && toler < 0.0 {
            BRepTool::vertex_tolerance(&shared)
        } else if toler == -1.0 {
            BRepTool::vertex_tolerance(&shared)
        } else {
            toler
        };
        let pv = BRepTool::vertex_point(&shared);
        let mut paramc1 = 0.0;
        let mut paramc2 = 0.0;
        if pv.distance(&p1) <= tol {
            paramc1 = cf1;
        } else if pv.distance(&p2) <= tol {
            paramc1 = cl1;
        }
        if pv.distance(&pp1) <= tol {
            paramc2 = cf2;
        } else if pv.distance(&pp2) <= tol {
            paramc2 = cl2;
        }
        let (c3, proj, _coef) = if p1.distance(&p2) < pp1.distance(&pp2) {
            let proj = if (paramc1 - cf1).abs() < f64::EPSILON {
                c1.d0(paramc1 + (coef1 - 3.0) * d1)
            } else {
                c1.d0(paramc1 - 3.0 * d1)
            };
            (c1.clone(), proj, coef1)
        } else {
            let proj = if (paramc2 - cf2).abs() < f64::EPSILON {
                c2.d0(paramc2 + (coef2 - 3.0) * d2)
            } else {
                c2.d0(paramc2 - 3.0 * d2)
            };
            (c2.clone(), proj, coef2)
        };
        let f = c3.first_parameter();
        let l = c3.last_parameter();
        let dist = shape_analysis_curve::project_adaptor_bounds(c3.as_ref(), &proj, tol, f, l, true);
        if dist.param < f || dist.param > l {
            return false;
        }
        if dist.distance > tol {
            return false;
        }
        let (_tmp, v11, v21) = c1.d2(paramc1);
        let (_tmp2, v12, v22) = c2.d2(paramc2);
        let angle1 = v11.angle(&v12);
        let angle2 = v21.angle(&v22);
        (angle1 <= 0.001 && angle2 <= 0.01)
            || ((std::f64::consts::PI - angle2) <= 0.001
                && (std::f64::consts::PI - angle2) <= 0.01)
    }

    /// `CheckPinFace` (`cxx:1065-1197`).
    ///
    /// UNPORTED: full `ShapeAnalysis_WireOrder` reorder of the outer wire
    /// (`cxx:1075-1095`) when `WireOrder` 3D mode is unavailable on this face;
    /// the edge walk still runs on explorer order.
    pub fn check_pin_face(
        &mut self,
        face: &Face,
        toler: f64,
    ) -> Option<(Edge, Edge)> {
        let wires = wires_of_face(face);
        if wires.is_empty() {
            return None;
        }
        let mut coef1 = 0.0;
        let mut the_first: Option<Edge> = None;
        let mut i = 1i32;
        for e in edges_of(&face.0) {
            let (Some(v1), Some(v2)) = (first_vertex(&e), last_vertex(&e)) else {
                continue;
            };
            let p1 = BRepTool::vertex_point(&v1);
            let p2 = BRepTool::vertex_point(&v2);
            if i == 1 {
                the_first = Some(e.clone());
                let mut tol = BRepTool::vertex_tolerance(&v1).max(BRepTool::vertex_tolerance(&v2));
                if toler > 0.0 {
                    tol = toler;
                }
                let d1 = p1.distance(&p2);
                if d1 == 0.0 {
                    return None;
                }
                if d1 / tol >= 1.0 {
                    coef1 = d1 / tol;
                } else {
                    continue;
                }
                if coef1 <= 3.0 {
                    continue;
                }
                i += 1;
                continue;
            }
            let the_second = e;
            let mut tol = if toler == -1.0 {
                BRepTool::vertex_tolerance(&v1).max(BRepTool::vertex_tolerance(&v2))
            } else {
                toler
            };
            let _ = &tol;
            if p1.distance(&p2) > tol {
                continue;
            }
            let d2 = p1.distance(&p2);
            if d2 == 0.0 {
                return None;
            }
            let coef2 = if d2 / tol >= 1.0 {
                d2 / tol
            } else {
                continue;
            };
            if coef2 <= 3.0 {
                continue;
            }
            if coef1 > coef2 * 10.0 {
                continue;
            }
            if coef2 > coef1 * 10.0 {
                the_first = Some(the_second);
                coef1 = coef2;
                continue;
            }
            let Some(first) = the_first.as_ref() else {
                continue;
            };
            if self.check_pin_edges(first, &the_second, coef1, coef2, toler) {
                self.status_pin_face = SHAPEEXTEND_DONE;
                return Some((first.clone(), the_second));
            }
            the_first = Some(the_second);
            coef1 = coef2;
        }
        None
    }
}

fn min_max_pnt(
    p: &GpPnt,
    nb: &mut i32,
    minx: &mut f64,
    miny: &mut f64,
    minz: &mut f64,
    maxx: &mut f64,
    maxy: &mut f64,
    maxz: &mut f64,
) {
    let (x, y, z) = (p.x(), p.y(), p.z());
    if *nb < 1 {
        *minx = x;
        *maxx = x;
        *miny = y;
        *maxy = y;
        *minz = z;
        *maxz = z;
    } else {
        *minx = minx.min(x);
        *maxx = maxx.max(x);
        *miny = miny.min(y);
        *maxy = maxy.max(y);
        *minz = minz.min(z);
        *maxz = maxz.max(z);
    }
    *nb += 1;
}

fn min_max_small(
    minx: f64,
    miny: f64,
    minz: f64,
    maxx: f64,
    maxy: f64,
    maxz: f64,
    toler: f64,
) -> bool {
    let dx = maxx - minx;
    let dy = maxy - miny;
    let dz = maxz - minz;
    (dx <= toler || Precision::is_infinite(dx))
        && (dy <= toler || Precision::is_infinite(dy))
        && (dz <= toler || Precision::is_infinite(dz))
}

fn surface_poles(surf: &dyn Surface) -> Option<(usize, usize, Vec<GpPnt>)> {
    if let Some(rows) = surf.bspline_surface_poles() {
        let nbu = rows.len();
        let nbv = rows.first()?.len();
        let mut grid = Vec::with_capacity(nbu * nbv);
        for row in rows {
            grid.extend_from_slice(row);
        }
        return Some((nbu, nbv, grid));
    }
    if let Some((poles, nbu, nbv)) = surf.bezier_control_grid() {
        return Some((nbu, nbv, poles));
    }
    None
}

fn is_elementary_surface(surf: &dyn Surface) -> bool {
    surf.gp_pln().is_some()
        || surf.gp_cylinder().is_some()
        || surf.gp_cone().is_some()
        || surf.gp_sphere().is_some()
        || surf.gp_torus().is_some()
}

fn iso_stat(
    poles: &[GpPnt],
    nbu: usize,
    nbv: usize,
    uorv: i32,
    rank: usize,
    tolpin: f64,
    toler: f64,
) -> i32 {
    let mut np = 0i32;
    let mut xmin = 0.0;
    let mut ymin = 0.0;
    let mut zmin = 0.0;
    let mut xmax = 0.0;
    let mut ymax = 0.0;
    let mut zmax = 0.0;
    if uorv == 1 {
        if rank == 0 || rank > nbu {
            return 0;
        }
        for i in 0..nbv {
            min_max_pnt(
                &poles[(rank - 1) * nbv + i],
                &mut np,
                &mut xmin,
                &mut ymin,
                &mut zmin,
                &mut xmax,
                &mut ymax,
                &mut zmax,
            );
        }
    } else {
        if rank == 0 || rank > nbv {
            return 0;
        }
        for i in 0..nbu {
            min_max_pnt(
                &poles[i * nbv + (rank - 1)],
                &mut np,
                &mut xmin,
                &mut ymin,
                &mut zmin,
                &mut xmax,
                &mut ymax,
                &mut zmax,
            );
        }
    }
    if min_max_small(xmin, ymin, zmin, xmax, ymax, zmax, tolpin) {
        return 0;
    }
    if min_max_small(xmin, ymin, zmin, xmax, ymax, zmax, toler) {
        return 1;
    }
    2
}

fn check_poles(poles: &[GpPnt], nbu: usize, nbv: usize, uorv: i32, rank: usize) -> bool {
    if uorv == 1 {
        if rank == 0 || rank > nbu || nbv < 2 {
            return false;
        }
        for i in 0..nbv - 1 {
            let a = &poles[(rank - 1) * nbv + i];
            let b = &poles[(rank - 1) * nbv + i + 1];
            if a.is_equal_with_tolerance(b, 1e-15) {
                return true;
            }
        }
    } else {
        if rank == 0 || rank > nbv || nbu < 2 {
            return false;
        }
        for i in 0..nbu - 1 {
            let a = &poles[i * nbv + (rank - 1)];
            let b = &poles[(i + 1) * nbv + (rank - 1)];
            if a.is_equal_with_tolerance(b, 1e-15) {
                return true;
            }
        }
    }
    false
}

fn twisted_norm(x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64) -> f64 {
    x1 * x2 + y1 * y2 + z1 * z2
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

/// Re-export Wire for callers that collect free-bound notches.
#[allow(dead_code)]
pub type FreeBoundWire = Wire;

/// Placeholder compound of split vertices (`CheckSplittingVertices` out-arg).
#[allow(dead_code)]
pub type SplitVertexCompound = Vec<Vertex>;

/// Status helpers shared with `ShapeFix_FixSmallFace`.
pub use crate::shape_extend::SHAPEEXTEND_FAIL1;
