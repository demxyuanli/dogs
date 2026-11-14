//! `ShapeUpgrade_FixSmallCurves` (`ShapeUpgrade_FixSmallCurves.cxx:33-92`)
//! and `ShapeUpgrade_FixSmallBezierCurves::Approx`
//! (`ShapeUpgrade_FixSmallBezierCurves.cxx:48-218`).

use std::sync::Arc;

use occt_core::kernel::geomabs::Shape;
use occt_core::precision::CONFUSION;
use occt_geom::approx_same_parameter::{u_resolution, v_resolution};
use occt_geom::convert_approx_curve::GeomConvertApproxCurve;
use occt_geom::trimmed::GeomTrimmedCurve;
use occt_geom::Curve;
use occt_geom2d::convert_approx_curve::Geom2dConvertApproxCurve;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::trimmed::Geom2dTrimmedCurve;

use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face};
use crate::shape_extend::{decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_FAIL, SHAPEEXTEND_OK};
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;

use super::split_curve2d::SplitCurve2d;
use super::split_curve3d::SplitCurve3d;
use super::tool::ShapeUpgradeTool;

/// `ShapeUpgrade_FixSmallCurves` / `ShapeUpgrade_FixSmallBezierCurves`.
#[derive(Clone)]
pub struct FixSmallCurves {
    tool: ShapeUpgradeTool,
    edge: Option<Edge>,
    face: Option<Face>,
    status: i32,
    split_curve3d: SplitCurve3d,
    split_curve2d: SplitCurve2d,
    /// When true, `Approx` is `ShapeUpgrade_FixSmallBezierCurves::Approx`.
    bezier: bool,
}

impl Default for FixSmallCurves {
    fn default() -> Self {
        Self::new()
    }
}

impl FixSmallCurves {
    /// `ShapeUpgrade_FixSmallCurves()` (`cxx:33-36`).
    pub fn new() -> Self {
        Self {
            tool: ShapeUpgradeTool::new(),
            edge: None,
            face: None,
            status: SHAPEEXTEND_OK,
            split_curve3d: SplitCurve3d::new(),
            split_curve2d: SplitCurve2d::new(),
            bezier: false,
        }
    }

    /// `ShapeUpgrade_FixSmallBezierCurves()` (`FixSmallBezierCurves.cxx:46`).
    pub fn new_bezier() -> Self {
        let mut s = Self::new();
        s.bezier = true;
        s
    }

    /// `Init` (`cxx:40-44`).
    pub fn init(&mut self, edge: &Edge, face: Option<&Face>) {
        self.edge = Some(edge.clone());
        self.face = face.cloned();
    }

    /// `Approx` — base always false (`FixSmallCurves.cxx:48-55`); Bezier body
    /// is `FixSmallBezierCurves.cxx:48-218`.
    pub fn approx(
        &mut self,
        curve3d: &mut Option<Arc<dyn Curve>>,
        curve2d: &mut Option<Arc<dyn Curve2d>>,
        curve2d_r: &mut Option<Arc<dyn Curve2d>>,
        first: &mut f64,
        last: &mut f64,
    ) -> bool {
        if self.bezier {
            self.approx_bezier(curve3d, curve2d, curve2d_r, first, last)
        } else {
            false
        }
    }

    /// `ShapeUpgrade_FixSmallBezierCurves::Approx` (`cxx:48-218`).
    fn approx_bezier(
        &mut self,
        curve3d: &mut Option<Arc<dyn Curve>>,
        curve2d: &mut Option<Arc<dyn Curve2d>>,
        curve2d_r: &mut Option<Arc<dyn Curve2d>>,
        first: &mut f64,
        last: &mut f64,
    ) -> bool {
        let Some(edge) = self.edge.clone() else {
            return false;
        };
        let sae = ShapeAnalysisEdge::new();
        let _ = sae;

        if let Some((c3d, f, l)) = ShapeAnalysisEdge::curve3d(&edge) {
            if *first < f {
                *first = f;
            }
            if *last > l {
                *last = l;
            }
            let trc: Arc<dyn Curve> =
                Arc::new(GeomTrimmedCurve::new(c3d, *first, *last));
            let mut a_cont = continuity_shape(trc.continuity());
            // `cxx:70-73`.
            if matches!(a_cont, Shape::C3 | Shape::CN) {
                a_cont = Shape::C2;
            }
            let approx = GeomConvertApproxCurve::new(
                trc.as_ref(),
                self.tool.precision().max(CONFUSION),
                a_cont,
                1,
                9,
            );
            if approx.is_done() {
                if let Some(new_c) = approx.curve() {
                    let arc: Arc<dyn Curve> = Arc::new(new_c.clone());
                    self.split_curve3d.init(arc, *first, *last);
                    self.split_curve3d.perform(true);
                    if !self.split_curve3d.status(SHAPEEXTEND_FAIL) {
                        let segs = self.split_curve3d.get_curves();
                        if segs.len() > 1 {
                            return false;
                        }
                        if let Some(s0) = segs.first() {
                            *curve3d = Some(s0.clone());
                        }
                    }
                }
            }
        }

        let Some(face) = self.face.clone() else {
            // `cxx:107-110`.
            return true;
        };
        let Some(surf) = BRepTool::face_surface(&face) else {
            return true;
        };
        let prec = u_resolution(surf.as_ref(), self.tool.precision())
            .max(v_resolution(surf.as_ref(), self.tool.precision()));

        let mut f = 0.0;
        let mut l = 0.0;
        if let Some((c2d, cf, cl)) = pcurve_of(&edge, &face) {
            f = cf;
            l = cl;
            if *first < f {
                *first = f;
            }
            if *last > l {
                *last = l;
            }
            let trc2d: Arc<dyn Curve2d> =
                Arc::new(Geom2dTrimmedCurve::new(c2d, *first, *last));
            let a_cont = continuity_shape(trc2d.continuity());
            let approx2d = Geom2dConvertApproxCurve::new(trc2d.as_ref(), prec, a_cont, 1, 9);
            if approx2d.is_done() {
                if let Some(new_c) = approx2d.curve() {
                    let arc: Arc<dyn Curve2d> = Arc::new(new_c.clone());
                    self.split_curve2d.init(arc, *first, *last);
                    self.split_curve2d.perform(true);
                    if self.split_curve2d.status(SHAPEEXTEND_FAIL) {
                        return false;
                    }
                    let segs = self.split_curve2d.get_curves();
                    if segs.len() > 1 {
                        return false;
                    }
                    if let Some(s0) = segs.first() {
                        *curve2d = Some(s0.clone());
                    }
                }
            }
        }

        // Seam reversed pcurve (`cxx:162-216`).
        if BRepTool::is_closed_edge_face(&edge, &face) {
            let mut erev = edge.clone();
            erev.0.reverse();
            if let Some((c2, _f2, _l2)) = pcurve_of(&erev, &face) {
                // OCCT writes `if (First > f) First = f` / `if (Last > l) Last = l`
                // (`cxx:172-178`) — ported as written.
                if *first > f {
                    *first = f;
                }
                if *last > l {
                    *last = l;
                }
                let trc2d: Arc<dyn Curve2d> =
                    Arc::new(Geom2dTrimmedCurve::new(c2, *first, *last));
                let a_cont = continuity_shape(trc2d.continuity());
                let approx2d = Geom2dConvertApproxCurve::new(trc2d.as_ref(), prec, a_cont, 1, 9);
                if approx2d.is_done() {
                    if let Some(new_c) = approx2d.curve() {
                        let arc: Arc<dyn Curve2d> = Arc::new(new_c.clone());
                        self.split_curve2d.init(arc, *first, *last);
                        self.split_curve2d.perform(true);
                        if !self.split_curve2d.status(SHAPEEXTEND_DONE) {
                            return false;
                        }
                        let segs = self.split_curve2d.get_curves();
                        if segs.len() > 1 {
                            return false;
                        }
                        if let Some(s0) = segs.first() {
                            *curve2d_r = Some(s0.clone());
                        }
                    }
                }
            }
        }
        true
    }

    pub fn set_split_curve3d_tool(&mut self, tool: SplitCurve3d) {
        self.split_curve3d = tool;
    }

    pub fn set_split_curve2d_tool(&mut self, tool: SplitCurve2d) {
        self.split_curve2d = tool;
    }

    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.tool.set_min_tolerance(mintol);
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.tool.set_precision(preci);
    }

    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    pub fn tool_mut(&mut self) -> &mut ShapeUpgradeTool {
        &mut self.tool
    }
}

fn continuity_shape(c: u8) -> Shape {
    match c {
        0 => Shape::C0,
        1 => Shape::G1,
        2 => Shape::C1,
        3 => Shape::G2,
        4 => Shape::C2,
        5 => Shape::C3,
        _ => Shape::CN,
    }
}

fn pcurve_of(edge: &Edge, face: &Face) -> Option<(Arc<dyn Curve2d>, f64, f64)> {
    crate::boptools_2d::curve_on_surface_oriented(edge, face, false)
}
