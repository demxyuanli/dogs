//! `ShapeAnalysis_Wire` main class (`ShapeAnalysis_Wire.hxx` / `.cxx` ~2331 lines).
//!
//! Wraps the already-ported check arms behind the OCCT object API (`Init` /
//! `Load` / `Perform` / status fields).
//!
//! (`ShapeConstruct_MakeTriangulation` is ported separately under
//! `shape_construct::make_triangulation`.)

use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom2d::curve::Curve2d;

use crate::abs::Orientation;
use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_tool::BRepTool;
use crate::meshing::wire_order::{WireOrder, WireOrderStatus};
use crate::pcurve_full::select_forward_seam;
use crate::shape::{Face, Wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_DONE3,
    SHAPEEXTEND_DONE4, SHAPEEXTEND_DONE5, SHAPEEXTEND_DONE6, SHAPEEXTEND_DONE7, SHAPEEXTEND_FAIL,
    SHAPEEXTEND_FAIL1, SHAPEEXTEND_FAIL2, SHAPEEXTEND_FAIL3, SHAPEEXTEND_FAIL4, SHAPEEXTEND_FAIL5,
    SHAPEEXTEND_FAIL6, SHAPEEXTEND_FAIL7, SHAPEEXTEND_OK,
};
use crate::shhealing::loop_wire::check_loop;
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::shhealing::small_area::check_small_area;
use crate::shhealing::wire_fix::{
    check_connected, check_degenerated, check_lacking, check_notched_edges, check_small,
    DegeneratedCheck,
};
use crate::shhealing::wire_self_inter_driver::{
    check_closed as saw_check_closed, check_self_intersection,
};
use crate::topo_tools::edges_of_wire;

/// `ShapeAnalysis_Wire` (`ShapeAnalysis_Wire.hxx:89+`).
#[derive(Clone)]
pub struct ShapeAnalysisWire {
    wire: Option<Wire>,
    face: Option<Face>,
    precision: f64,
    status_order: i32,
    status_connected: i32,
    status_edge_curves: i32,
    status_degenerated: i32,
    status_closed: i32,
    status_lacking: i32,
    status_self_intersection: i32,
    status_small: i32,
    status_gaps3d: i32,
    status_gaps2d: i32,
    status_curve_gaps: i32,
    status_loop: i32,
    status: i32,
    min3d: f64,
    min2d: f64,
    max3d: f64,
    max2d: f64,
}

impl Default for ShapeAnalysisWire {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisWire {
    /// `ShapeAnalysis_Wire()` (`cxx:88-92`).
    pub fn new() -> Self {
        let mut s = Self {
            wire: None,
            face: None,
            precision: occt_core::precision::CONFUSION,
            status_order: 0,
            status_connected: 0,
            status_edge_curves: 0,
            status_degenerated: 0,
            status_closed: 0,
            status_lacking: 0,
            status_self_intersection: 0,
            status_small: 0,
            status_gaps3d: 0,
            status_gaps2d: 0,
            status_curve_gaps: 0,
            status_loop: 0,
            status: 0,
            min3d: 0.0,
            min2d: 0.0,
            max3d: 0.0,
            max2d: 0.0,
        };
        s.clear_statuses();
        s
    }

    /// `Init(wire, face, precision)` (`cxx:114-119`).
    pub fn init(&mut self, wire: &Wire, face: &Face, precision: f64) {
        self.load(wire);
        self.set_face(face);
        self.set_precision(precision);
    }

    /// `Load(wire)` (`cxx:134-138`).
    pub fn load(&mut self, wire: &Wire) {
        self.clear_statuses();
        self.wire = Some(wire.clone());
    }

    /// `SetFace(face)` (`cxx:150-163`).
    pub fn set_face(&mut self, face: &Face) {
        self.face = Some(face.clone());
    }

    /// `SetPrecision(precision)` (`cxx:201-204`).
    pub fn set_precision(&mut self, precision: f64) {
        self.precision = precision;
    }

    /// `ClearStatuses()` (`cxx:208-215`).
    pub fn clear_statuses(&mut self) {
        self.status_order = 0;
        self.status_connected = 0;
        self.status_edge_curves = 0;
        self.status_degenerated = 0;
        self.status_closed = 0;
        self.status_lacking = 0;
        self.status_self_intersection = 0;
        self.status_small = 0;
        self.status_gaps3d = 0;
        self.status_gaps2d = 0;
        self.status_curve_gaps = 0;
        self.status_loop = 0;
        self.status = 0;
        self.min3d = 0.0;
        self.min2d = 0.0;
        self.max3d = 0.0;
        self.max2d = 0.0;
    }

    /// `IsLoaded()` (`hxx`).
    pub fn is_loaded(&self) -> bool {
        self.wire
            .as_ref()
            .map(|w| !edges_of_wire(w).is_empty())
            .unwrap_or(false)
    }

    /// `IsReady()` (`hxx`).
    pub fn is_ready(&self) -> bool {
        self.is_loaded() && self.face.is_some()
    }

    pub fn precision(&self) -> f64 {
        self.precision
    }

    pub fn nb_edges(&self) -> usize {
        self.wire
            .as_ref()
            .map(|w| edges_of_wire(w).len())
            .unwrap_or(0)
    }

    pub fn face(&self) -> Option<&Face> {
        self.face.as_ref()
    }

    pub fn wire(&self) -> Option<&Wire> {
        self.wire.as_ref()
    }

    /// `Perform()` (`cxx:219-231`).
    pub fn perform(&mut self) -> bool {
        let mut result = false;
        result |= self.check_order(true, true);
        result |= self.check_small(0.0);
        result |= self.check_connected(0.0);
        result |= self.check_edge_curves();
        result |= self.check_degenerated();
        result |= self.check_self_intersection();
        result |= self.check_lacking();
        result |= self.check_closed(0.0);
        result
    }

    /// `CheckOrder(isClosed, mode3d)` (`cxx:235-241`).
    pub fn check_order(&mut self, is_closed: bool, mode3d: bool) -> bool {
        let mut sawo = WireOrder::new();
        self.check_order_into(&mut sawo, is_closed, mode3d, false);
        self.status_order = self.status;
        self.status_order(SHAPEEXTEND_DONE)
    }

    /// `CheckOrder(sawo, isClosed, theMode3D, theModeBoth)` (`cxx:593-688`).
    pub fn check_order_into(
        &mut self,
        sawo: &mut WireOrder,
        is_closed: bool,
        mode3d: bool,
        mode_both: bool,
    ) -> bool {
        if (!mode3d || mode_both) && self.face.is_none() {
            self.status = SHAPEEXTEND_FAIL2;
            return false;
        }
        self.status = SHAPEEXTEND_OK;
        sawo.set_mode(mode3d, 0.0, mode_both);
        let Some(wire) = self.wire.clone() else {
            return false;
        };
        let edges = edges_of_wire(&wire);
        let mut is_all_2d_ok = true;
        for e in &edges {
            let mut p1_xyz = None;
            let mut p2_xyz = None;
            let mut p1_xy = None;
            let mut p2_xy = None;
            if mode3d || mode_both {
                let (Some(v1), Some(v2)) = (
                    ShapeAnalysisEdge::first_vertex(e),
                    ShapeAnalysisEdge::last_vertex(e),
                ) else {
                    self.status = SHAPEEXTEND_FAIL2;
                    return false;
                };
                p1_xyz = Some(BRepTool::vertex_point(&v1));
                p2_xyz = Some(BRepTool::vertex_point(&v2));
            }
            if !mode3d || mode_both {
                let Some(face) = self.face.as_ref() else {
                    self.status = SHAPEEXTEND_FAIL2;
                    return false;
                };
                // `cxx:632`: `tmpF = myFace.Oriented(TopAbs_FORWARD)`.
                let mut forward_face = face.clone();
                forward_face.0.set_orientation(Orientation::Forward);
                match ShapeAnalysisEdge::pcurve(e, &forward_face, false) {
                    Some((c2d, f, l)) => {
                        p1_xy = Some(c2d.d0(f));
                        p2_xy = Some(c2d.d0(l));
                    }
                    None => {
                        if !mode3d && !mode_both {
                            self.status = SHAPEEXTEND_FAIL2;
                            return false;
                        }
                        is_all_2d_ok = false;
                    }
                }
            }
            if mode3d && !mode_both {
                sawo.add_edge_xyz(p1_xyz.unwrap(), p2_xyz.unwrap());
            } else if !mode3d && !mode_both {
                sawo.add_edge(p1_xy.unwrap(), p2_xy.unwrap());
            } else if let (Some(a), Some(b), Some(c), Some(d)) = (p1_xyz, p2_xyz, p1_xy, p2_xy)
            {
                // `cxx:662`: `sawo.Add(aP1XYZ, aP2XYZ, aP1XY, aP2XY)`.
                sawo.add_edge_both(a, b, c, d);
            } else if let (Some(a), Some(b)) = (p1_xyz, p2_xyz) {
                // Missing pcurve under ModeBoth — still record 3d; SetMode below.
                sawo.add_edge_xyz(a, b);
            }
        }
        // `cxx:666-669`: switch to 3d when both-mode lost a pcurve.
        if mode_both && !is_all_2d_ok {
            sawo.set_mode(true, 0.0, false);
        }
        sawo.perform_closed(is_closed);
        self.status = match sawo.status() {
            WireOrderStatus::Same => SHAPEEXTEND_OK,
            WireOrderStatus::Reordered => SHAPEEXTEND_DONE1,
            // status 2 / -2 / -10 are documented as not returned (`cxx:681-685`).
            WireOrderStatus::Reversed => SHAPEEXTEND_DONE3,
            WireOrderStatus::Shifted => SHAPEEXTEND_DONE5,
        };
        self.last_check_status(SHAPEEXTEND_DONE)
    }

    /// `CheckConnected(prec)` driver (`cxx:247+`).
    pub fn check_connected(&mut self, prec: f64) -> bool {
        let Some(wire) = self.wire.as_ref() else {
            return false;
        };
        let p = if prec > 0.0 { prec } else { self.precision };
        let mut any = false;
        let nb = edges_of_wire(wire).len();
        for i in 1..=nb {
            let c = check_connected(wire, self.precision, p, i);
            // `CheckConnected(prec)` (`cxx:234-241`) ORs each edge status and
            // returns `StatusConnected(DONE)`. `FAIL1` / `FAIL2` are recorded
            // and do not count as DONE (`cxx:615-650`).
            if c.is_done() {
                any = true;
                self.status |= SHAPEEXTEND_DONE;
            } else if c.is_fail() {
                self.status |= SHAPEEXTEND_FAIL;
            }
        }
        self.status_connected |= self.status;
        any
    }

    /// `CheckSmall(precsmall)` driver (`cxx:245-251`).
    pub fn check_small(&mut self, precsmall: f64) -> bool {
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return false;
        };
        let prec = if precsmall > 0.0 {
            precsmall
        } else {
            self.precision
        };
        let mut any = false;
        let nb = edges_of_wire(wire).len();
        for i in 1..=nb {
            let c = check_small(wire, face, prec, i);
            if c.ok {
                any = true;
                self.status |= SHAPEEXTEND_DONE;
            }
        }
        self.status_small |= self.status;
        any
    }

    /// `CheckSmall(num, precsmall)` (`cxx:765-835`).
    pub fn check_small_num(&mut self, num: usize, precsmall: f64) -> bool {
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return false;
        };
        let c = check_small(wire, face, precsmall, num);
        self.status = if c.ok {
            SHAPEEXTEND_DONE
        } else {
            SHAPEEXTEND_OK
        };
        c.ok
    }

    /// `CheckEdgeCurves()` (`cxx:269-356`).
    pub fn check_edge_curves(&mut self) -> bool {
        self.status_edge_curves = SHAPEEXTEND_OK;
        if !self.is_ready() {
            return false;
        }
        let (Some(wire), Some(face)) = (self.wire.clone(), self.face.clone()) else {
            return false;
        };
        let edges = edges_of_wire(&wire);
        let nb = edges.len();
        let mut sae = ShapeAnalysisEdge::new();
        for i in 1..=nb {
            let e = &edges[i - 1];

            sae.check_curve3d_with_pcurve(e, &face);
            if sae.status(SHAPEEXTEND_DONE) {
                self.status_edge_curves |= SHAPEEXTEND_DONE1;
            }
            if sae.status(SHAPEEXTEND_FAIL) {
                self.status_edge_curves |= SHAPEEXTEND_FAIL1;
            }

            sae.check_vertices_with_pcurve(e, &face, -1.0, 0);
            if sae.status(SHAPEEXTEND_DONE) {
                self.status_edge_curves |= SHAPEEXTEND_DONE2;
            }
            if sae.status(SHAPEEXTEND_FAIL) {
                self.status_edge_curves |= SHAPEEXTEND_FAIL2;
            }

            sae.check_vertices_with_curve3d(e, -1.0, 0);
            if sae.status(SHAPEEXTEND_DONE) {
                self.status_edge_curves |= SHAPEEXTEND_DONE3;
            }
            if sae.status(SHAPEEXTEND_FAIL) {
                self.status_edge_curves |= SHAPEEXTEND_FAIL3;
            }

            self.check_seam(i);
            if self.last_check_status(SHAPEEXTEND_DONE) {
                self.status_edge_curves |= SHAPEEXTEND_DONE4;
            }
            if self.last_check_status(SHAPEEXTEND_FAIL) {
                self.status_edge_curves |= SHAPEEXTEND_FAIL4;
            }

            self.check_gap3d(i);
            if self.last_check_status(SHAPEEXTEND_DONE) {
                self.status_edge_curves |= SHAPEEXTEND_DONE5;
            }
            if self.last_check_status(SHAPEEXTEND_FAIL) {
                self.status_edge_curves |= SHAPEEXTEND_FAIL5;
            }

            self.check_gap2d(i);
            if self.last_check_status(SHAPEEXTEND_DONE) {
                self.status_edge_curves |= SHAPEEXTEND_DONE6;
            }
            if self.last_check_status(SHAPEEXTEND_FAIL) {
                self.status_edge_curves |= SHAPEEXTEND_FAIL6;
            }

            let (done, _maxdev) = sae.check_same_parameter(e);
            if done {
                self.status_edge_curves |= SHAPEEXTEND_DONE7;
            }
            if sae.status(SHAPEEXTEND_FAIL) {
                self.status_edge_curves |= SHAPEEXTEND_FAIL7;
            }
        }
        self.status_edge_curves(SHAPEEXTEND_DONE)
    }

    /// `CheckSeam(num, C1, C2, cf, cl)` (`cxx:839-883`).
    pub fn check_seam_curves(
        &mut self,
        num: usize,
    ) -> Option<(Arc<dyn Curve2d>, Arc<dyn Curve2d>, f64, f64)> {
        self.status = SHAPEEXTEND_OK;
        if !self.is_ready() {
            return None;
        }
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return None;
        };
        let edges = edges_of_wire(wire);
        let n = if num == 0 { edges.len() } else { num };
        let Some(e) = edges.get(n.checked_sub(1)?) else {
            return None;
        };
        if !ShapeAnalysisEdge::is_seam(e, face) {
            return None;
        }
        // `cxx:861-867`: ForwardFace + Oriented(FORWARD/REVERSED).
        let mut forward_face = face.clone();
        forward_face.0.set_orientation(Orientation::Forward);
        let mut ef = e.clone();
        ef.0.set_orientation(Orientation::Forward);
        let mut er = e.clone();
        er.0.set_orientation(Orientation::Reversed);
        let (Some((c1, cf, cl)), Some((c2, _, _))) = (
            curve_on_surface_oriented(&ef, &forward_face, false),
            curve_on_surface_oriented(&er, &forward_face, false),
        ) else {
            return None;
        };
        // `cxx:875-879`: SelectForwardSeam == 2 means pcurves need swap.
        if select_forward_seam(c1.as_ref(), c2.as_ref()) != 2 {
            return None;
        }
        self.status = SHAPEEXTEND_DONE1;
        Some((c1, c2, cf, cl))
    }

    /// `CheckSeam(num)` (`cxx:887-892`).
    pub fn check_seam(&mut self, num: usize) -> bool {
        self.check_seam_curves(num).is_some()
    }

    /// `CheckGap3d(num)` (`cxx:1124-1152`).
    pub fn check_gap3d(&mut self, num: usize) -> bool {
        self.status = SHAPEEXTEND_OK;
        if !self.is_loaded() || self.nb_edges() < 1 {
            return false;
        }
        let Some(wire) = self.wire.as_ref() else {
            return false;
        };
        let edges = edges_of_wire(wire);
        let nb = edges.len();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let e1 = &edges[n1 - 1];
        let e2 = &edges[n2 - 1];
        // `cxx:1139`: Curve3d default orient=true.
        let (Some((c1, _uf1, ul1)), Some((c2, uf2, _ul2))) = (
            ShapeAnalysisEdge::curve3d_oriented(e1, true),
            ShapeAnalysisEdge::curve3d_oriented(e2, true),
        ) else {
            self.status = SHAPEEXTEND_FAIL1;
            return false;
        };
        let p1 = c1.d0(ul1);
        let p2 = c2.d0(uf2);
        let dist = p1.distance(&p2);
        self.min3d = dist;
        self.max3d = dist;
        if dist > self.precision {
            self.status = SHAPEEXTEND_DONE1;
        }
        self.last_check_status(SHAPEEXTEND_DONE)
    }

    /// `CheckGap2d(num)` (`cxx:1156-1192`).
    pub fn check_gap2d(&mut self, num: usize) -> bool {
        let Some(face) = self.face.as_ref() else {
            self.status = SHAPEEXTEND_FAIL1;
            return false;
        };
        let Some(surf) = BRepTool::face_surface(face) else {
            self.status = SHAPEEXTEND_FAIL1;
            return false;
        };
        self.status = SHAPEEXTEND_OK;
        if !self.is_ready() || self.nb_edges() < 1 {
            return false;
        }
        let Some(wire) = self.wire.as_ref() else {
            return false;
        };
        let edges = edges_of_wire(wire);
        let nb = edges.len();
        let n2 = if num > 0 { num } else { nb };
        let n1 = if n2 > 1 { n2 - 1 } else { nb };
        let (Some((c1, _uf1, ul1)), Some((c2, uf2, _ul2))) = (
            curve_on_surface_oriented(&edges[n1 - 1], face, true),
            curve_on_surface_oriented(&edges[n2 - 1], face, true),
        ) else {
            self.status = SHAPEEXTEND_FAIL1;
            return false;
        };
        let p1 = c1.d0(ul1);
        let p2 = c2.d0(uf2);
        let dist = p1.distance(&p2);
        self.min2d = dist;
        self.max2d = dist;
        let res = occt_geom::approx_same_parameter::u_resolution(surf.as_ref(), self.precision)
            .max(occt_geom::approx_same_parameter::v_resolution(
                surf.as_ref(),
                self.precision,
            ));
        if dist > res + PCONFUSION {
            self.status = SHAPEEXTEND_DONE1;
        }
        self.last_check_status(SHAPEEXTEND_DONE)
    }

    /// `CheckGaps3d()` (`cxx:503-529`).
    pub fn check_gaps3d(&mut self) -> bool {
        self.status_gaps3d = SHAPEEXTEND_OK;
        if !self.is_loaded() || self.nb_edges() < 1 {
            return false;
        }
        let mut maxdist = 0.0;
        let nb = self.nb_edges();
        for i in 1..=nb {
            self.check_gap3d(i);
            self.status_gaps3d |= self.status;
            if !self.last_check_status(SHAPEEXTEND_FAIL1) {
                let dist = self.min3d;
                if maxdist < dist {
                    maxdist = dist;
                }
            }
        }
        self.min3d = maxdist;
        self.max3d = maxdist;
        self.status_gaps3d(SHAPEEXTEND_DONE)
    }

    /// `CheckGaps2d()` (`cxx:533+`).
    pub fn check_gaps2d(&mut self) -> bool {
        self.status_gaps2d = SHAPEEXTEND_OK;
        if !self.is_ready() || self.nb_edges() < 1 {
            return false;
        }
        let mut maxdist = 0.0;
        let nb = self.nb_edges();
        for i in 1..=nb {
            self.check_gap2d(i);
            self.status_gaps2d |= self.status;
            if !self.last_check_status(SHAPEEXTEND_FAIL1) {
                let dist = self.min2d;
                if maxdist < dist {
                    maxdist = dist;
                }
            }
        }
        self.min2d = maxdist;
        self.max2d = maxdist;
        self.status_gaps2d(SHAPEEXTEND_DONE)
    }

    /// `CheckCurveGaps()` (`cxx:563-588`).
    pub fn check_curve_gaps(&mut self) -> bool {
        self.status_curve_gaps = SHAPEEXTEND_OK;
        if !self.is_ready() || self.nb_edges() < 1 {
            return false;
        }
        let mut maxdist = 0.0;
        let nb = self.nb_edges();
        for i in 1..=nb {
            self.check_curve_gap(i);
            self.status_curve_gaps |= self.status;
            if !self.last_check_status(SHAPEEXTEND_FAIL1) {
                let dist = self.min3d;
                if maxdist < dist {
                    maxdist = dist;
                }
            }
        }
        self.min3d = maxdist;
        self.max3d = maxdist;
        self.status_curve_gaps(SHAPEEXTEND_DONE)
    }

    /// `CheckCurveGap(num)` (`cxx:1196-1240`).
    pub fn check_curve_gap(&mut self, num: usize) -> bool {
        self.status = SHAPEEXTEND_OK;
        if !self.is_loaded() || self.nb_edges() < 1 {
            return false;
        }
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return false;
        };
        let edges = edges_of_wire(wire);
        let n = if num > 0 { num } else { edges.len() };
        if n == 0 || n > edges.len() {
            return false;
        }
        let e = &edges[n - 1];
        // `cxx:1208`: `Curve3d(..., orient=false)`.
        let Some((c, cuf, cul)) = ShapeAnalysisEdge::curve3d_oriented(e, false) else {
            self.status = SHAPEEXTEND_FAIL1;
            return false;
        };
        // `cxx:1214`: `PCurve(..., orient=false)`.
        let Some((pc, pcuf, pcul)) = ShapeAnalysisEdge::pcurve(e, face, false) else {
            self.status = SHAPEEXTEND_FAIL1;
            return false;
        };
        let Some(surf) = BRepTool::face_surface(face) else {
            self.status = SHAPEEXTEND_FAIL1;
            return false;
        };
        // `cxx:1219-1233`: 45 samples of `c` vs `Adaptor3d_CurveOnSurface`.
        let nbp = 45i32;
        let mut maxdist = 0.0;
        for i in 0..nbp {
            let t3 = cuf + (i as f64) * (cul - cuf) / ((nbp - 1) as f64);
            let t2 = pcuf + (i as f64) * (pcul - pcuf) / ((nbp - 1) as f64);
            let cpnt = c.d0(t3);
            let uv = pc.d0(t2);
            let pcpnt = surf.d0(uv.x(), uv.y());
            let dist = cpnt.square_distance(&pcpnt);
            if maxdist < dist {
                maxdist = dist;
            }
        }
        self.min3d = maxdist.sqrt();
        self.max3d = self.min3d;
        if self.min3d > self.precision {
            self.status = SHAPEEXTEND_DONE1;
        }
        self.last_check_status(SHAPEEXTEND_DONE)
    }

    /// `CheckLacking()` driver (`cxx:454-466`).
    pub fn check_lacking(&mut self) -> bool {
        if !self.is_ready() || self.nb_edges() < 2 {
            return false;
        }
        let nb = self.nb_edges();
        for i in 1..=nb {
            self.check_lacking_num(i, 0.0);
            self.status_lacking |= self.status;
        }
        self.status_lacking(SHAPEEXTEND_DONE)
    }

    /// `CheckLacking(num, Tolerance)` (`cxx:1797-1800` / `:1711-1793`).
    pub fn check_lacking_num(&mut self, num: usize, tolerance: f64) -> bool {
        self.status = SHAPEEXTEND_OK;
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return false;
        };
        match check_lacking(wire, face, num, tolerance) {
            Some(r) => {
                self.max2d = r.max2d;
                self.max3d = r.max3d;
                self.status |= SHAPEEXTEND_DONE1;
                if r.done2 {
                    self.status |= SHAPEEXTEND_DONE2;
                }
                true
            }
            None => false,
        }
    }

    /// `CheckNotchedEdges(num, shortNum, param, Tolerance)` (`cxx:1864-2000`).
    pub fn check_notched_edges(
        &mut self,
        num: usize,
        tolerance: f64,
    ) -> Option<(usize, f64)> {
        self.status = SHAPEEXTEND_OK;
        if !self.is_ready() {
            return None;
        }
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return None;
        };
        let r = check_notched_edges(wire, face, num, tolerance)?;
        Some((r.short_num, r.param))
    }

    /// `CheckDegenerated()` driver.
    pub fn check_degenerated(&mut self) -> bool {
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return false;
        };
        let mut any = false;
        let nb = edges_of_wire(wire).len();
        for i in 1..=nb {
            match check_degenerated(wire, face, self.precision, i) {
                DegeneratedCheck::None => {}
                _ => {
                    any = true;
                    self.status |= SHAPEEXTEND_DONE;
                }
            }
        }
        self.status_degenerated |= self.status;
        any
    }

    /// `CheckSelfIntersection()` (`cxx:372-449`).
    pub fn check_self_intersection(&mut self) -> bool {
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return false;
        };
        let r = check_self_intersection(wire, face);
        if r {
            self.status |= SHAPEEXTEND_DONE;
        }
        self.status_self_intersection |= self.status;
        r
    }

    /// `CheckClosed(prec)` (`cxx:470-499`).
    pub fn check_closed(&mut self, prec: f64) -> bool {
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return false;
        };
        let p = if prec > 0.0 { prec } else { self.precision };
        let r = saw_check_closed(wire, face, p);
        if r {
            self.status |= SHAPEEXTEND_DONE;
        }
        self.status_closed |= self.status;
        r
    }

    /// `CheckSmallArea(theWire)` (`cxx:2004-2098`).
    pub fn check_small_area(&mut self, wire: &Wire) -> bool {
        let Some(face) = self.face.as_ref() else {
            return false;
        };
        let r = check_small_area(wire, face);
        self.status = if r {
            SHAPEEXTEND_DONE
        } else {
            SHAPEEXTEND_OK
        };
        r
    }

    /// `CheckLoop(...)` (`cxx:2228-2340`).
    pub fn check_loop(&mut self) -> bool {
        let (Some(wire), Some(face)) = (self.wire.as_ref(), self.face.as_ref()) else {
            return false;
        };
        let r = check_loop(wire, face);
        self.status_loop = if r.is_some() {
            SHAPEEXTEND_DONE
        } else {
            SHAPEEXTEND_OK
        };
        r.is_some()
    }

    pub fn status_order(&self, s: i32) -> bool {
        decode_status(self.status_order, s)
    }
    pub fn status_connected(&self, s: i32) -> bool {
        decode_status(self.status_connected, s)
    }
    pub fn status_small(&self, s: i32) -> bool {
        decode_status(self.status_small, s)
    }
    pub fn status_degenerated(&self, s: i32) -> bool {
        decode_status(self.status_degenerated, s)
    }
    pub fn status_closed(&self, s: i32) -> bool {
        decode_status(self.status_closed, s)
    }
    pub fn status_self_intersection(&self, s: i32) -> bool {
        decode_status(self.status_self_intersection, s)
    }
    pub fn status_edge_curves(&self, s: i32) -> bool {
        decode_status(self.status_edge_curves, s)
    }
    pub fn status_lacking(&self, s: i32) -> bool {
        decode_status(self.status_lacking, s)
    }
    pub fn status_gaps3d(&self, s: i32) -> bool {
        decode_status(self.status_gaps3d, s)
    }
    pub fn status_gaps2d(&self, s: i32) -> bool {
        decode_status(self.status_gaps2d, s)
    }
    pub fn status_curve_gaps(&self, s: i32) -> bool {
        decode_status(self.status_curve_gaps, s)
    }
    pub fn last_check_status(&self, s: i32) -> bool {
        decode_status(self.status, s)
    }

    pub fn min3d(&self) -> f64 {
        self.min3d
    }
    pub fn max3d(&self) -> f64 {
        self.max3d
    }
    pub fn min2d(&self) -> f64 {
        self.min2d
    }
    pub fn max2d(&self) -> f64 {
        self.max2d
    }
}
