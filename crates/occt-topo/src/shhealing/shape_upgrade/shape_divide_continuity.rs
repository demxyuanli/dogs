//! `ShapeUpgrade_ShapeDivideContinuity`
//! (`ShapeUpgrade_ShapeDivideContinuity.cxx`, ~107 lines).

use occt_core::kernel::geomabs::Shape as GeomAbsShape;
use occt_core::precision::{CONFUSION, PCONFUSION};

use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::SharedReShape;

use super::face_divide::{FaceDivide, SplitSurfaceTool};
use super::shape_divide::ShapeDivide;
use super::split_curve2d_continuity::SplitCurve2dContinuity;
use super::split_curve3d_continuity::SplitCurve3dContinuity;
use super::split_surface_continuity::SplitSurfaceContinuity;
use super::wire_divide::WireDivide;

/// `ShapeUpgrade_ShapeDivideContinuity`.
pub struct ShapeDivideContinuity {
    divide: ShapeDivide,
    curve3d_criterion: GeomAbsShape,
    curve2d_criterion: GeomAbsShape,
    surface_criterion: GeomAbsShape,
    tolerance3d: f64,
    tolerance2d: f64,
}

impl Default for ShapeDivideContinuity {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeDivideContinuity {
    /// `ShapeUpgrade_ShapeDivideContinuity()` (`cxx:28-35`).
    pub fn new() -> Self {
        Self {
            divide: ShapeDivide::new(),
            curve3d_criterion: GeomAbsShape::C1,
            curve2d_criterion: GeomAbsShape::C1,
            surface_criterion: GeomAbsShape::C1,
            tolerance3d: CONFUSION,
            tolerance2d: PCONFUSION,
        }
    }

    pub fn init(&mut self, s: &TopoShape) {
        self.divide.init(s);
    }

    pub fn set_tolerance(&mut self, tol: f64) {
        self.tolerance3d = tol;
    }

    pub fn set_tolerance2d(&mut self, tol: f64) {
        self.tolerance2d = tol;
    }

    pub fn set_boundary_criterion(&mut self, c: GeomAbsShape) {
        self.curve3d_criterion = c;
    }

    pub fn set_pcurve_criterion(&mut self, c: GeomAbsShape) {
        self.curve2d_criterion = c;
    }

    pub fn set_surface_criterion(&mut self, c: GeomAbsShape) {
        self.surface_criterion = c;
    }

    pub fn set_max_tolerance(&mut self, t: f64) {
        self.divide.set_max_tolerance(t);
    }

    pub fn set_precision(&mut self, p: f64) {
        self.divide.set_precision(p);
    }

    /// `GetSplitFaceTool` (`cxx:86-107`).
    pub fn get_split_face_tool(&self) -> FaceDivide {
        let mut c2d = SplitCurve2dContinuity::new();
        c2d.set_criterion(self.curve2d_criterion);
        c2d.set_tolerance(self.tolerance2d);
        let mut c3d = SplitCurve3dContinuity::new();
        c3d.set_criterion(self.curve3d_criterion);
        c3d.set_tolerance(self.tolerance3d);
        let mut surf = SplitSurfaceContinuity::new();
        surf.set_criterion(self.surface_criterion);
        surf.set_tolerance(self.tolerance3d);
        let mut wtool = WireDivide::new();
        wtool.set_split_curve2d_tool(c2d.into_split_curve2d());
        wtool.set_split_curve3d_tool(c3d.into_split_curve3d());
        let mut ftool = FaceDivide::new();
        ftool.set_split_surface_tool(SplitSurfaceTool::Continuity(surf));
        ftool.set_wire_divide_tool(wtool);
        ftool
    }

    fn install(&mut self) {
        let tool = self.get_split_face_tool();
        self.divide.set_split_face_tool(tool);
    }

    pub fn perform(&mut self) -> bool {
        self.install();
        self.divide.perform(true)
    }

    pub fn status(&self, st: i32) -> bool {
        self.divide.status(st)
    }

    pub fn result(&self) -> Option<&TopoShape> {
        self.divide.result()
    }

    pub fn context(&self) -> &SharedReShape {
        self.divide.context()
    }

    pub fn context_mut(&mut self) -> &mut SharedReShape {
        self.divide.context_mut()
    }
}
