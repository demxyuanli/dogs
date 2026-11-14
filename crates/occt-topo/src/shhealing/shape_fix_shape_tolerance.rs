//! `ShapeFix_ShapeTolerance` (`ShapeFix_ShapeTolerance.cxx`).

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, TopoShape, Vertex};
use crate::tgeometry::GeometryRegistry;
use crate::topo_tools::{edge_vertices, edges_of, explorer_shapes, faces_of, vertices_of};

/// `ShapeFix_ShapeTolerance` (`ShapeFix_ShapeTolerance.hxx`).
#[derive(Debug, Default, Clone, Copy)]
pub struct ShapeFixShapeTolerance;

impl ShapeFixShapeTolerance {
    pub fn new() -> Self {
        Self
    }

    /// `LimitTolerance(shape, tmin, tmax, styp)` (`cxx:35-138`).
    pub fn limit_tolerance(
        &self,
        shape: &TopoShape,
        tmin: f64,
        tmax: f64,
        styp: ShapeType,
    ) -> bool {
        if shape.is_null() || tmin < 0.0 {
            return false;
        }
        let iamax = tmax >= tmin;
        let reg = GeometryRegistry::global();
        let mut fait = false;

        if styp == ShapeType::Vertex || styp == ShapeType::Edge || styp == ShapeType::Face {
            for sh in explorer_shapes(shape, styp) {
                let mut newtol = 0i32;
                match styp {
                    ShapeType::Vertex => {
                        let v = Vertex(sh);
                        let prec = BRepTool::vertex_tolerance(&v);
                        if iamax && prec > tmax {
                            newtol = 1;
                        } else if prec < tmin {
                            newtol = -1;
                        }
                        if newtol != 0 {
                            reg.set_vertex_tolerance(&v.0, if newtol > 0 { tmax } else { tmin });
                            fait = true;
                        }
                    }
                    ShapeType::Edge => {
                        let e = Edge(sh);
                        let prec = BRepTool::edge_tolerance(&e);
                        if iamax && prec > tmax {
                            newtol = 1;
                        } else if prec < tmin {
                            newtol = -1;
                        }
                        if newtol != 0 {
                            reg.set_edge_tolerance(&e.0, if newtol > 0 { tmax } else { tmin });
                            fait = true;
                        }
                    }
                    ShapeType::Face => {
                        let f = Face(sh);
                        let prec = BRepTool::face_tolerance(&f);
                        if iamax && prec > tmax {
                            newtol = 1;
                        } else if prec < tmin {
                            newtol = -1;
                        }
                        if newtol != 0 {
                            reg.set_face_tolerance(&f.0, if newtol > 0 { tmax } else { tmin });
                            fait = true;
                        }
                    }
                    _ => {}
                }
            }
        } else if styp == ShapeType::Wire {
            for e in edges_of(shape) {
                self.limit_tolerance(&e.0, tmin, tmax, ShapeType::Edge);
                let (v1, v2) = edge_vertices(&e);
                if let Some(v) = v1 {
                    fait |= self.limit_tolerance(&v.0, tmin, tmax, ShapeType::Vertex);
                }
                if let Some(v) = v2 {
                    fait |= self.limit_tolerance(&v.0, tmin, tmax, ShapeType::Vertex);
                }
            }
        } else {
            fait |= self.limit_tolerance(shape, tmin, tmax, ShapeType::Vertex);
            fait |= self.limit_tolerance(shape, tmin, tmax, ShapeType::Edge);
            fait |= self.limit_tolerance(shape, tmin, tmax, ShapeType::Face);
        }
        fait
    }

    /// `SetTolerance(shape, preci, styp)` (`cxx:142-212`).
    pub fn set_tolerance(&self, shape: &TopoShape, preci: f64, styp: ShapeType) {
        if shape.is_null() || preci <= 0.0 {
            return;
        }
        let reg = GeometryRegistry::global();
        if styp == ShapeType::Vertex || styp == ShapeType::Edge || styp == ShapeType::Face {
            for sh in explorer_shapes(shape, styp) {
                match styp {
                    ShapeType::Vertex => reg.set_vertex_tolerance(&sh, preci),
                    ShapeType::Edge => reg.set_edge_tolerance(&sh, preci),
                    ShapeType::Face => reg.set_face_tolerance(&sh, preci),
                    _ => {}
                }
            }
        } else if styp == ShapeType::Wire {
            for e in edges_of(shape) {
                reg.set_edge_tolerance(&e.0, preci);
                let (v1, v2) = edge_vertices(&e);
                if let Some(v) = v1 {
                    reg.set_vertex_tolerance(&v.0, preci);
                }
                if let Some(v) = v2 {
                    reg.set_vertex_tolerance(&v.0, preci);
                }
            }
        } else {
            self.set_tolerance(shape, preci, ShapeType::Vertex);
            self.set_tolerance(shape, preci, ShapeType::Edge);
            self.set_tolerance(shape, preci, ShapeType::Face);
        }
        let _ = (faces_of, vertices_of);
    }
}
