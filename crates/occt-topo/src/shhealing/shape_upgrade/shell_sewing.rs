//! `ShapeUpgrade_ShellSewing`
//! (`ShapeUpgrade_ShellSewing.cxx`, ~138 lines).

use crate::abs::ShapeType;
use crate::brep_builder_api_sewing::Sewing;
use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::shape_analysis_shape_tolerance::ShapeAnalysisShapeTolerance;
use crate::topo_tools::explorer_shapes;

/// `ShapeUpgrade_ShellSewing`.
pub struct ShellSewing {
    reshape: SharedReShape,
    shells: Vec<TopoShape>,
}

impl Default for ShellSewing {
    fn default() -> Self {
        Self::new()
    }
}

impl ShellSewing {
    /// `ShapeUpgrade_ShellSewing()` (`cxx:29-32`).
    pub fn new() -> Self {
        Self {
            reshape: SharedReShape::new(),
            shells: Vec::new(),
        }
    }

    /// `Init` (`cxx:36-53`).
    pub fn init(&mut self, shape: &TopoShape) {
        self.shells.clear();
        if shape.is_null() {
            return;
        }
        if shape.is_shell() {
            self.shells.push(shape.clone());
        } else {
            for s in explorer_shapes(shape, ShapeType::Shell) {
                self.shells.push(s);
            }
        }
    }

    /// `Prepare` (`cxx:57-78`).
    pub fn prepare(&mut self, tol: f64) -> i32 {
        let mut ns = 0;
        for sl in &self.shells {
            let mut ss = Sewing::new(tol, true, true, true, false);
            for face in explorer_shapes(sl, ShapeType::Face) {
                ss.add(&face);
            }
            let _ = ss.perform();
            if let Some(newsh) = ss.sewed_shape() {
                self.reshape.replace(sl, newsh);
                ns += 1;
            }
        }
        ns
    }

    /// `Apply` (`cxx:82-113`).
    pub fn apply(&mut self, shape: &TopoShape, tol: f64) -> TopoShape {
        if shape.is_null() || self.shells.is_empty() {
            return shape.clone();
        }
        let res = self.reshape.apply(shape);
        // UNPORTED: solid infinite-point orientation flip via
        // `BRepClass3d_SolidClassifier` (`cxx:91-110`).
        let _ = tol;
        res
    }

    /// `ApplySewing` (`cxx:117-138`).
    pub fn apply_sewing(&mut self, shape: &TopoShape, tol: f64) -> TopoShape {
        if shape.is_null() {
            return shape.clone();
        }
        let use_tol = if tol <= 0.0 {
            // `ShapeAnalysis_ShapeTolerance::Tolerance(shape, 0)` (`cxx:127-128`).
            let mut stu = ShapeAnalysisShapeTolerance::new();
            stu.tolerance(shape, 0, ShapeType::Shape)
        } else {
            tol
        };
        self.init(shape);
        if self.prepare(use_tol) == 0 {
            return shape.clone();
        }
        self.apply(shape, use_tol)
    }
}
