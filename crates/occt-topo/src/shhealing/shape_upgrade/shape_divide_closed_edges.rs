//! `ShapeUpgrade_ShapeDivideClosedEdges`
//! (`ShapeUpgrade_ShapeDivideClosedEdges.cxx`, ~42 lines).

use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::SharedReShape;

use super::closed_edge_divide::new_closed_edge_divide;
use super::face_divide::{FaceDivide, SplitSurfaceTool};
use super::shape_divide::ShapeDivide;
use super::wire_divide::WireDivide;

/// `ShapeUpgrade_ShapeDivideClosedEdges`.
pub struct ShapeDivideClosedEdges {
    divide: ShapeDivide,
}

impl ShapeDivideClosedEdges {
    /// `ShapeUpgrade_ShapeDivideClosedEdges(S)` (`cxx:25-29`).
    pub fn new(s: &TopoShape) -> Self {
        let mut d = ShapeDivide::new();
        d.init(s);
        let mut this = Self { divide: d };
        this.set_nb_split_points(1);
        this
    }

    /// `SetNbSplitPoints` (`cxx:33-42`); `num` unused in cxx.
    pub fn set_nb_split_points(&mut self, _num: i32) {
        let etool = new_closed_edge_divide();
        let mut wtool = WireDivide::new();
        wtool.set_edge_divide_tool(etool);
        let mut ftool = FaceDivide::new();
        ftool.set_wire_divide_tool(wtool);
        ftool.set_split_surface_tool(SplitSurfaceTool::None);
        self.divide.set_split_face_tool(ftool);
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
