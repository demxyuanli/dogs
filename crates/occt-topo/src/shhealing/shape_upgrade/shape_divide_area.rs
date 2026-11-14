//! `ShapeUpgrade_ShapeDivideArea`
//! (`ShapeUpgrade_ShapeDivideArea.cxx`, ~53 lines).

use occt_core::precision::INFINITE;

use crate::shape::TopoShape;
use crate::shape_fix_compose_shell::SharedReShape;

use super::face_divide_area::{configure_area, new_face_divide_area};
use super::shape_divide::ShapeDivide;

/// `ShapeUpgrade_ShapeDivideArea`.
pub struct ShapeDivideArea {
    divide: ShapeDivide,
    max_area: f64,
    nb_parts: i32,
    unb_split: i32,
    vnb_split: i32,
    splitting_by_number: bool,
}

impl Default for ShapeDivideArea {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeDivideArea {
    /// `ShapeUpgrade_ShapeDivideArea()` (`cxx:22-29`).
    pub fn new() -> Self {
        Self {
            divide: ShapeDivide::new(),
            max_area: INFINITE,
            nb_parts: 0,
            unb_split: -1,
            vnb_split: -1,
            splitting_by_number: false,
        }
    }

    pub fn with_shape(s: &TopoShape) -> Self {
        let mut t = Self::new();
        t.divide.init(s);
        t
    }

    pub fn init(&mut self, s: &TopoShape) {
        self.divide.init(s);
    }

    pub fn max_area_mut(&mut self) -> &mut f64 {
        &mut self.max_area
    }

    pub fn nb_parts_mut(&mut self) -> &mut i32 {
        &mut self.nb_parts
    }

    pub fn set_numbers_uv_splits(&mut self, nu: i32, nv: i32) {
        self.unb_split = nu;
        self.vnb_split = nv;
    }

    pub fn set_splitting_by_number(&mut self, on: bool) {
        self.splitting_by_number = on;
    }

    /// `GetSplitFaceTool` (`cxx:45-53`).
    fn install(&mut self) {
        let mut tool = new_face_divide_area();
        configure_area(
            &mut tool,
            self.max_area,
            self.nb_parts,
            self.unb_split,
            self.vnb_split,
            self.splitting_by_number,
        );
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
