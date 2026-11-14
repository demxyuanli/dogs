//! `ShapeUpgrade_ShapeDivideAngle`
//! (`ShapeUpgrade_ShapeDivideAngle.cxx`, ~68 lines).

use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::SharedReShape;

use super::face_divide::{FaceDivide, SplitSurfaceTool};
use super::shape_divide::ShapeDivide;
use super::split_surface_angle::SplitSurfaceAngle;

/// `ShapeUpgrade_ShapeDivideAngle`.
pub struct ShapeDivideAngle {
    divide: ShapeDivide,
    max_angle: f64,
}

impl ShapeDivideAngle {
    /// `ShapeUpgrade_ShapeDivideAngle(MaxAngle)` (`cxx:25-28`).
    pub fn new(max_angle: f64) -> Self {
        let mut s = Self {
            divide: ShapeDivide::new(),
            max_angle,
        };
        s.init_tool(max_angle);
        s
    }

    pub fn with_shape(max_angle: f64, s: &TopoShape) -> Self {
        let mut t = Self::new(max_angle);
        t.divide.init(s);
        t
    }

    pub fn init(&mut self, s: &TopoShape) {
        self.divide.init(s);
    }

    /// `InitTool` (`cxx:41-47`).
    pub fn init_tool(&mut self, max_angle: f64) {
        self.max_angle = max_angle;
        let mut tool = FaceDivide::new();
        tool.set_split_surface_tool(SplitSurfaceTool::Angle(SplitSurfaceAngle::new(max_angle)));
        tool.clear_wire_divide_tool();
        self.divide.set_split_face_tool(tool);
    }

    pub fn set_max_angle(&mut self, max_angle: f64) {
        self.init_tool(max_angle);
    }

    pub fn max_angle(&self) -> f64 {
        self.max_angle
    }

    pub fn set_max_tolerance(&mut self, t: f64) {
        self.divide.set_max_tolerance(t);
    }

    pub fn perform(&mut self) -> bool {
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
