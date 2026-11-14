//! `ShapeUpgrade_EdgeDivide` (`ShapeUpgrade_EdgeDivide.cxx:29-112`).

use std::sync::Arc;

use occt_geom::Curve;
use occt_geom2d::curve::Curve2d;

use crate::boptools_2d::curve_on_surface_oriented;
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face};
use crate::shape_extend::SHAPEEXTEND_DONE;

use super::convert_curve2d_to_bezier::ConvertCurve2dToBezier;
use super::convert_curve3d_to_bezier::ConvertCurve3dToBezier;
use super::split_curve2d::SplitCurve2d;
use super::split_curve3d::SplitCurve3d;
use super::tool::ShapeUpgradeTool;

/// `ShapeUpgrade_EdgeDivide`.
#[derive(Clone)]
pub struct EdgeDivide {
    tool: ShapeUpgradeTool,
    face: Option<Face>,
    has_curve2d: bool,
    has_curve3d: bool,
    knots2d: Vec<f64>,
    knots3d: Vec<f64>,
    split_curve3d: SplitCurve3d,
    split_curve2d: SplitCurve2d,
    convert_curve3d: Option<ConvertCurve3dToBezier>,
    convert_curve2d: Option<ConvertCurve2dToBezier>,
    /// `ShapeUpgrade_ClosedEdgeDivide` mode.
    closed_mode: bool,
}

impl Default for EdgeDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl EdgeDivide {
    /// `ShapeUpgrade_EdgeDivide()` (`cxx:29-34`).
    pub fn new() -> Self {
        Self {
            tool: ShapeUpgradeTool::new(),
            face: None,
            has_curve2d: false,
            has_curve3d: false,
            knots2d: Vec::new(),
            knots3d: Vec::new(),
            split_curve3d: SplitCurve3d::new(),
            split_curve2d: SplitCurve2d::new(),
            convert_curve3d: None,
            convert_curve2d: None,
            closed_mode: false,
        }
    }

    /// `Clear` (`cxx:38-44`).
    pub fn clear(&mut self) {
        self.knots3d.clear();
        self.knots2d.clear();
        self.has_curve3d = false;
        self.has_curve2d = false;
    }

    /// `SetFace` (`.lxx`).
    pub fn set_face(&mut self, face: Option<Face>) {
        self.face = face;
    }

    pub fn face(&self) -> Option<&Face> {
        self.face.as_ref()
    }

    pub fn set_closed_mode(&mut self, on: bool) {
        self.closed_mode = on;
    }

    pub(crate) fn set_has_curve3d(&mut self, v: bool) {
        self.has_curve3d = v;
    }

    pub(crate) fn set_has_curve2d(&mut self, v: bool) {
        self.has_curve2d = v;
    }

    pub(crate) fn set_knots3d(&mut self, v: Vec<f64>) {
        self.knots3d = v;
    }

    pub(crate) fn set_knots2d(&mut self, v: Vec<f64>) {
        self.knots2d = v;
    }

    /// `Compute` (`cxx:48-84`); ClosedEdgeDivide when `closed_mode`.
    pub fn compute(&mut self, edge: &Edge) -> bool {
        if self.closed_mode {
            return super::closed_edge_divide::compute_closed(self, edge);
        }
        self.clear();

        let (curve3d, f, l) = match BRepTool::edge_curve_range(edge) {
            Some((c, a, b)) => (Some(c), a, b),
            None => (None, 0.0, 0.0),
        };
        self.has_curve3d = curve3d.is_some();
        if let Some(c) = curve3d {
            if let Some(conv) = &mut self.convert_curve3d {
                conv.init(c, f, l);
                conv.compute();
                self.knots3d = conv.split_values().to_vec();
                self.split_curve3d = conv.clone_split_tool();
            } else {
                self.split_curve3d.init(c, f, l);
                self.split_curve3d.compute();
                self.knots3d = self.split_curve3d.split_values().to_vec();
            }
        }

        let mut f2d = 0.0;
        let mut l2d = 0.0;
        let mut pcurve1: Option<Arc<dyn Curve2d>> = None;
        if let Some(face) = &self.face {
            if let Some((c2d, a, b)) = curve_on_surface_oriented(edge, face, false) {
                pcurve1 = Some(c2d);
                f2d = a;
                l2d = b;
            }
        }
        self.has_curve2d = pcurve1.is_some();
        if let Some(c2d) = pcurve1 {
            if let Some(conv) = &mut self.convert_curve2d {
                conv.init(c2d, f2d, l2d);
                conv.compute();
                self.knots2d = conv.split_values().to_vec();
                self.split_curve2d = conv.clone_split_tool();
            } else {
                self.split_curve2d.init(c2d, f2d, l2d);
                self.split_curve2d.compute();
                self.knots2d = self.split_curve2d.split_values().to_vec();
            }
        }

        let done3d = if let Some(conv) = &self.convert_curve3d {
            conv.status(SHAPEEXTEND_DONE)
        } else {
            self.split_curve3d.status(SHAPEEXTEND_DONE)
        };
        let done2d = if let Some(conv) = &self.convert_curve2d {
            conv.status(SHAPEEXTEND_DONE)
        } else {
            self.split_curve2d.status(SHAPEEXTEND_DONE)
        };
        done3d || done2d
    }

    pub fn has_curve2d(&self) -> bool {
        self.has_curve2d
    }

    pub fn has_curve3d(&self) -> bool {
        self.has_curve3d
    }

    pub fn knots2d(&self) -> &[f64] {
        &self.knots2d
    }

    pub fn knots3d(&self) -> &[f64] {
        &self.knots3d
    }

    pub fn set_split_curve2d_tool(&mut self, tool: SplitCurve2d) {
        self.split_curve2d = tool;
        self.convert_curve2d = None;
    }

    pub fn set_split_curve3d_tool(&mut self, tool: SplitCurve3d) {
        self.split_curve3d = tool;
        self.convert_curve3d = None;
    }

    pub fn set_convert_curve3d_tool(&mut self, tool: ConvertCurve3dToBezier) {
        self.convert_curve3d = Some(tool);
    }

    pub fn set_convert_curve2d_tool(&mut self, tool: ConvertCurve2dToBezier) {
        self.convert_curve2d = Some(tool);
    }

    pub fn convert_curve3d_tool_mut(&mut self) -> Option<&mut ConvertCurve3dToBezier> {
        self.convert_curve3d.as_mut()
    }

    pub fn convert_curve2d_tool_mut(&mut self) -> Option<&mut ConvertCurve2dToBezier> {
        self.convert_curve2d.as_mut()
    }

    pub fn get_split_curve2d_tool(&self) -> &SplitCurve2d {
        &self.split_curve2d
    }

    pub fn get_split_curve3d_tool(&self) -> &SplitCurve3d {
        &self.split_curve3d
    }

    pub fn get_split_curve2d_tool_mut(&mut self) -> &mut SplitCurve2d {
        &mut self.split_curve2d
    }

    pub fn get_split_curve3d_tool_mut(&mut self) -> &mut SplitCurve3d {
        &mut self.split_curve3d
    }

    pub fn tool_mut(&mut self) -> &mut ShapeUpgradeTool {
        &mut self.tool
    }

    pub fn tool(&self) -> &ShapeUpgradeTool {
        &self.tool
    }
}

/// `BRep_Tool::Curve(E, f, l)` as `(curve, first, last)`.
trait EdgeCurveRange {
    fn edge_curve_range(edge: &Edge) -> Option<(Arc<dyn Curve>, f64, f64)>;
}

impl EdgeCurveRange for BRepTool {
    fn edge_curve_range(edge: &Edge) -> Option<(Arc<dyn Curve>, f64, f64)> {
        let c = BRepTool::edge_curve(edge)?;
        let (f, l) = BRepTool::edge_parameters(edge);
        Some((c, f, l))
    }
}
