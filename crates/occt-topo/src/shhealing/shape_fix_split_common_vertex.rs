//! `ShapeFix_SplitCommonVertex` (`ShapeFix_SplitCommonVertex.cxx`, ~155 lines).

use std::collections::HashMap;

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::builder::TopoBuilder;
use crate::shape::{Edge, Face, TopoShape, Vertex, Wire};
use crate::shape_extend::SHAPEEXTEND_OK;
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::shhealing::wire_fix::{first_vertex, last_vertex};
use crate::shhealing::copy_replace_vertices_with;
use crate::topo_tools::{
    edges_of_wire, explorer_shapes, is_same, shape_map_key, vertices_of, wires_of_face, ShapeMapKey,
};

/// `ShapeFix_SplitCommonVertex` (`ShapeFix_SplitCommonVertex.hxx`).
pub struct ShapeFixSplitCommonVertex {
    shape: Option<TopoShape>,
    result: Option<TopoShape>,
    context: SharedReShape,
    status: i32,
    precision: f64,
}

impl Default for ShapeFixSplitCommonVertex {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeFixSplitCommonVertex {
    /// `ShapeFix_SplitCommonVertex()` (`cxx:41-45`).
    pub fn new() -> Self {
        Self {
            shape: None,
            result: None,
            context: SharedReShape::new(),
            status: SHAPEEXTEND_OK,
            precision: occt_core::precision::CONFUSION,
        }
    }

    /// `Init` (`cxx:49-58`).
    pub fn init(&mut self, s: &TopoShape) {
        self.shape = Some(s.clone());
        self.result = Some(s.clone());
        let _ = self.context.apply(s);
    }

    pub fn set_context(&mut self, ctx: SharedReShape) {
        self.context = ctx;
    }

    pub fn set_precision(&mut self, preci: f64) {
        self.precision = preci;
    }

    /// `Perform` (`cxx:62-160`).
    pub fn perform(&mut self) {
        let Some(shape) = self.shape.clone() else {
            return;
        };
        if shape.shape_type() as i32 > ShapeType::Face as i32 {
            return;
        }
        for face_s in explorer_shapes(&shape, ShapeType::Face) {
            let applied = self.context.apply(&face_s);
            let Some(f) = Face::wrap(applied) else {
                continue;
            };
            let wires = wires_of_face(&f);
            if wires.len() < 2 {
                continue;
            }
            let mut map_vv: HashMap<ShapeMapKey, Vertex> = HashMap::new();
            for nw1 in 0..wires.len() {
                let w1 = &wires[nw1];
                for nw2 in (nw1 + 1)..wires.len() {
                    let w2 = &wires[nw2];
                    for v1 in vertices_of(&w1.0) {
                        for v2 in vertices_of(&w2.0) {
                            if !is_same(&v1.0, &v2.0) {
                                continue;
                            }
                            let v2_key = shape_map_key(&v2.0);
                            let vnew = if let Some(v) = map_vv.get(&v2_key) {
                                v.clone()
                            } else {
                                let p = BRepTool::vertex_point(&v2);
                                let tol = BRepTool::vertex_tolerance(&v2);
                                let vnew = TopoBuilder::new().make_vertex(p, tol);
                                map_vv.insert(v2_key, vnew.clone());
                                vnew
                            };
                            for e in edges_of_wire(w2) {
                                let fv = first_vertex(&e);
                                let lv = last_vertex(&e);
                                let mut new_fv = fv.clone();
                                let mut new_lv = lv.clone();
                                let mut coinc = false;
                                if let Some(ref fv) = fv {
                                    if is_same(&fv.0, &v2.0) {
                                        new_fv = Some(vnew.clone());
                                        coinc = true;
                                    }
                                }
                                if let Some(ref lv) = lv {
                                    if is_same(&lv.0, &v2.0) {
                                        new_lv = Some(vnew.clone());
                                        coinc = true;
                                    }
                                }
                                if coinc {
                                    let new_e = copy_replace_vertices_with(
                                        &e,
                                        new_fv.as_ref(),
                                        new_lv.as_ref(),
                                    );
                                    self.context.replace(&e.0, &new_e.0);
                                }
                            }
                        }
                    }
                }
            }
            let _ = map_vv;
            // UNPORTED: SendWarning(Message_Msg("Fix.SplitCommonVertex.MSG0")).
        }
        let applied = self.context.apply(&shape);
        self.shape = Some(applied.clone());
        self.result = Some(applied);
        let _ = self.precision;
    }

    /// `Shape` (`cxx:164-167`).
    pub fn shape(&self) -> TopoShape {
        self.shape
            .clone()
            .or_else(|| self.result.clone())
            .unwrap_or_else(|| TopoShape::new(ShapeType::Shape))
    }
}
