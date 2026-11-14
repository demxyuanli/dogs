//! `ShapeUpgrade_ClosedEdgeDivide`
//! (`ShapeUpgrade_ClosedEdgeDivide.cxx`, ~145 lines).

use std::sync::Arc;

use occt_geom::Curve;
use occt_geom2d::curve::Curve2d;

use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face};
use crate::shhealing::shape_analysis_edge::ShapeAnalysisEdge;
use crate::topo_tools::is_same;

use super::edge_divide::EdgeDivide;

/// Closed-edge split values (`cxx:42-145`). Configures [`EdgeDivide`] closed mode.
pub fn compute_closed(edge_divide: &mut EdgeDivide, edge: &Edge) -> bool {
    edge_divide.clear();
    let Some(v1) = ShapeAnalysisEdge::first_vertex(edge) else {
        return false;
    };
    let Some(v2) = ShapeAnalysisEdge::last_vertex(edge) else {
        return false;
    };
    if !is_same(&v1.0, &v2.0) || BRepTool::is_degenerated(edge) {
        return false;
    }

    const NB_POINTS: i32 = 23;
    let pnt_v = BRepTool::vertex_point(&v1);
    let mut tol_v1 = edge_divide.tool().limit_tolerance(BRepTool::vertex_tolerance(&v1));
    tol_v1 *= tol_v1;

    let (curve3d, f, l) = match BRepTool::edge_curve(edge) {
        Some(c) => {
            let (a, b) = BRepTool::edge_parameters(edge);
            (Some(c), a, b)
        }
        None => (None, 0.0, 0.0),
    };
    edge_divide.set_has_curve3d(curve3d.is_some());

    let mut f2d = 0.0;
    let mut l2d = 0.0;
    let mut pcurve1: Option<Arc<dyn Curve2d>> = None;
    if let Some(face) = edge_divide.face() {
        if let Some((c2d, a, b)) = curve_on_surface_oriented(edge, face, false) {
            pcurve1 = Some(c2d);
            f2d = a;
            l2d = b;
        }
    }
    edge_divide.set_has_curve2d(pcurve1.is_some());

    if let Some(c3d) = curve3d {
        let mut max_par = f;
        let mut d_max = 0.0;
        let step = (l - f) / (NB_POINTS - 1) as f64;
        let mut param = f + step;
        for _ in 1..NB_POINTS {
            let cur = c3d.value(param);
            let dist = pnt_v.square_distance(&cur);
            if dist > d_max {
                max_par = param;
                d_max = dist;
            }
            param += step;
        }
        if d_max > tol_v1 {
            {
                let split3d = edge_divide.get_split_curve3d_tool_mut();
                split3d.init(c3d, f, l);
                split3d.set_split_values(&[max_par]);
            }
            let knots3d = edge_divide.get_split_curve3d_tool().split_values().to_vec();
            edge_divide.set_knots3d(knots3d);
            if edge_divide.has_curve2d() {
                if let Some(c2d) = pcurve1 {
                    {
                        let split2d = edge_divide.get_split_curve2d_tool_mut();
                        split2d.init(c2d, f2d, l2d);
                    }
                    let knots2d = edge_divide.get_split_curve2d_tool().split_values().to_vec();
                    edge_divide.set_knots2d(knots2d);
                }
            }
            return true;
        }
        return false;
    }

    if let (Some(c2d), Some(face)) = (pcurve1, edge_divide.face().cloned()) {
        let Some(surf) = BRepTool::face_surface(&face) else {
            return false;
        };
        let mut max_par = f2d;
        let mut d_max = 0.0;
        let step = (l2d - f2d) / (NB_POINTS - 1) as f64;
        let mut param = f2d + step;
        for _ in 1..NB_POINTS {
            let p2d = c2d.value(param);
            let cur = surf.value(p2d.x(), p2d.y());
            let dist = pnt_v.square_distance(&cur);
            if dist > d_max {
                max_par = param;
                d_max = dist;
            }
            param += step;
        }
        if d_max > tol_v1 {
            {
                let split2d = edge_divide.get_split_curve2d_tool_mut();
                split2d.init(c2d, f2d, l2d);
                split2d.set_split_values(&[max_par]);
            }
            let knots2d = edge_divide.get_split_curve2d_tool().split_values().to_vec();
            edge_divide.set_knots2d(knots2d);
            return true;
        }
        return false;
    }
    false
}

/// Build an [`EdgeDivide`] in ClosedEdgeDivide mode.
pub fn new_closed_edge_divide() -> EdgeDivide {
    let mut e = EdgeDivide::new();
    e.set_closed_mode(true);
    e
}

/// Re-export face accessor used by closed compute.
#[allow(dead_code)]
fn _face_ty(_: &Face) {}

/// Keep `Curve` in scope for docs.
#[allow(dead_code)]
fn _curve_ty(_: &dyn Curve) {}
