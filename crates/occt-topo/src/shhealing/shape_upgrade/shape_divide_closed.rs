//! `ShapeUpgrade_ShapeDivideClosed`
//! (`ShapeUpgrade_ShapeDivideClosed.cxx`, ~38 lines).

use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::SharedReShape;

use super::closed_face_divide::new_closed_face_divide;
use super::shape_divide::ShapeDivide;

/// `ShapeUpgrade_ShapeDivideClosed`.
pub struct ShapeDivideClosed {
    divide: ShapeDivide,
}

impl ShapeDivideClosed {
    /// `ShapeUpgrade_ShapeDivideClosed(S)` (`cxx:24-28`).
    pub fn new(s: &TopoShape) -> Self {
        let mut d = ShapeDivide::new();
        d.init(s);
        let mut this = Self { divide: d };
        this.set_nb_split_points(1);
        this
    }

    /// `SetNbSplitPoints` (`cxx:32-38`).
    pub fn set_nb_split_points(&mut self, num: i32) {
        let tool = new_closed_face_divide(num);
        self.divide.set_split_face_tool(tool);
    }

    pub fn set_precision(&mut self, p: f64) {
        self.divide.set_precision(p);
    }

    pub fn set_max_tolerance(&mut self, t: f64) {
        self.divide.set_max_tolerance(t);
    }

    pub fn set_surface_segment_mode(&mut self, segment: bool) {
        self.divide.set_surface_segment_mode(segment);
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
