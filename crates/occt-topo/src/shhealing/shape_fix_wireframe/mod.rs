//! ShapeFix_Wireframe (ShapeFix_Wireframe.cxx, ~1934 lines).

mod prelude {
    pub(crate) use std::collections::{HashMap, HashSet};

    pub(crate) use occt_core::precision::CONFUSION;
    pub(crate) use occt_core::toploc::TopLocLocation;

    pub(crate) use crate::abs::{Orientation, ShapeType};
    pub(crate) use crate::brep_tool::BRepTool;
    pub(crate) use crate::builder::TopoBuilder;
    pub(crate) use crate::iterator::cumulated_children;
    pub(crate) use crate::shape::{Edge, Face, TopoShape, Wire};
    pub(crate) use crate::shape_extend::{
        decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_FAIL1,
        SHAPEEXTEND_FAIL2, SHAPEEXTEND_OK,
    };
    pub(crate) use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
    pub(crate) use crate::topo_tools::{
        edges_of, explorer_shapes, explorer_shapes_avoiding, faces_of, is_same, shape_map_key,
        ShapeMapKey,
    };

    pub(crate) use super::super::shape_fix_same_parameter::shape_fix_same_parameter;
    pub(crate) use super::super::shape_fix_wireframe_join::merge_small_edges_impl;
    pub(crate) use super::super::wire_fix::{
        fix_gaps2d, fix_gaps3d, fix_reorder_wire_3d, fix_vertex_tolerance_edge, need_fix,
        WireFixModes,
    };
    pub(crate) use super::super::wire_self_inter_fix::fix_self_intersection;
}

use prelude::*;

/// ShapeFix_Wireframe.
pub struct ShapeFixWireframe {
    pub(crate) shape: Option<TopoShape>,
    pub(crate) status_wire_gaps: i32,
    pub(crate) status_small_edges: i32,
    pub(crate) mode_drop_small_edges: bool,
    pub(crate) limit_angle: f64,
    pub(crate) context: SharedReShape,
    pub(crate) precision: f64,
}

impl Default for ShapeFixWireframe {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixWireframe {
    pub fn new() -> Self {
        Self {
            shape: None,
            status_wire_gaps: SHAPEEXTEND_OK,
            status_small_edges: SHAPEEXTEND_OK,
            mode_drop_small_edges: false,
            limit_angle: -1.0,
            context: SharedReShape::new(),
            precision: CONFUSION,
        }
    }
    pub fn load(&mut self, shape: &TopoShape) {
        self.shape = Some(shape.clone());
        self.status_wire_gaps = SHAPEEXTEND_OK;
        self.status_small_edges = SHAPEEXTEND_OK;
        let _ = self.context.apply(shape);
    }
    pub fn set_precision(&mut self, p: f64) {
        self.precision = if p > 0.0 { p } else { CONFUSION };
    }
    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }
    pub fn status_wire_gaps(&self, s: i32) -> bool {
        decode_status(self.status_wire_gaps, s)
    }
    pub fn status_small_edges(&self, s: i32) -> bool {
        decode_status(self.status_small_edges, s)
    }
    pub fn mode_drop_small_edges(&mut self) -> &mut bool {
        &mut self.mode_drop_small_edges
    }
}

mod wire_gaps;
mod small_edges;
mod cxx_setup;
mod cxx_wire_gaps;
mod cxx_small_edges;
