//! `ShapeAnalysis_ShapeTolerance` (`ShapeAnalysis_ShapeTolerance.cxx`).

use crate::abs::ShapeType;
use crate::brep_tool::BRepTool;
use crate::shape::{Edge, Face, TopoShape, Vertex};
use crate::topo_tools::{
    edges_of, explorer_shapes, explorer_shapes_avoiding, faces_of, is_same, vertices_of,
};

/// `ShapeAnalysis_ShapeTolerance` (`ShapeAnalysis_ShapeTolerance.hxx`).
#[derive(Debug, Clone)]
pub struct ShapeAnalysisShapeTolerance {
    /// `myTols[3]`: min / sum-for-average / max.
    tols: [f64; 3],
    /// `myNbTol`.
    nb_tol: i32,
}

impl Default for ShapeAnalysisShapeTolerance {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeAnalysisShapeTolerance {
    /// `ShapeAnalysis_ShapeTolerance()` (`cxx:27-30`).
    pub fn new() -> Self {
        Self {
            tols: [0.0; 3],
            nb_tol: 0,
        }
    }

    /// `Tolerance(shape, mode, type)` (`cxx:69-76`).
    pub fn tolerance(&mut self, shape: &TopoShape, mode: i32, ty: ShapeType) -> f64 {
        self.init_tolerance();
        self.add_tolerance(shape, ty);
        self.global_tolerance(mode)
    }

    /// `OverTolerance(shape, value, type)` (`cxx:80-93`).
    pub fn over_tolerance(&self, shape: &TopoShape, value: f64, ty: ShapeType) -> Vec<TopoShape> {
        if value >= 0.0 {
            self.in_tolerance(shape, value, 0.0, ty)
        } else {
            self.in_tolerance(shape, 0.0, value, ty)
        }
    }

    /// `InTolerance(shape, valmin, valmax, type)` (`cxx:97-226`).
    pub fn in_tolerance(
        &self,
        shape: &TopoShape,
        valmin: f64,
        valmax: f64,
        ty: ShapeType,
    ) -> Vec<TopoShape> {
        let over = valmax < valmin;
        let mut sl = Vec::new();

        if ty == ShapeType::Face || ty == ShapeType::Shape {
            for f in faces_of(shape) {
                let tol = BRepTool::face_tolerance(&f);
                if tol >= valmin && (over || tol <= valmax) {
                    sl.push(f.0);
                }
            }
        }

        if ty == ShapeType::Edge || ty == ShapeType::Shape {
            for e in edges_of(shape) {
                let tol = BRepTool::edge_tolerance(&e);
                if tol >= valmin && (over || tol <= valmax) {
                    sl.push(e.0);
                }
            }
        }

        if ty == ShapeType::Vertex || ty == ShapeType::Shape {
            for v in vertices_of(shape) {
                let tol = BRepTool::vertex_tolerance(&v);
                // OCCT `cxx:149`: `over || (tol >= valmax)` (not `<=`).
                if tol >= valmin && (over || tol >= valmax) {
                    sl.push(v.0);
                }
            }
        }

        if ty == ShapeType::Shell {
            let mut mapface: Vec<TopoShape> = Vec::new();
            for ash in explorer_shapes(shape, ShapeType::Shell) {
                let mut iashell = false;
                for face in faces_of(&ash) {
                    push_unique(&mut mapface, &face.0);
                    let fc = self.in_tolerance(&face.0, valmin, valmax, ty);
                    if !fc.is_empty() {
                        sl.extend(fc);
                        iashell = true;
                    }
                }
                if iashell {
                    sl.push(ash);
                }
            }

            for face_s in faces_of(shape) {
                if mapface.iter().any(|m| is_same(m, &face_s.0)) {
                    continue;
                }
                let mut iaface = false;
                let tol = BRepTool::face_tolerance(&face_s);
                if tol >= valmin && (over || tol <= valmax) {
                    iaface = true;
                } else {
                    let fl = self.in_tolerance(&face_s.0, valmin, valmax, ShapeType::Edge);
                    if !fl.is_empty() {
                        iaface = true;
                    } else {
                        let fl = self.in_tolerance(&face_s.0, valmin, valmax, ShapeType::Vertex);
                        if !fl.is_empty() {
                            iaface = true;
                        }
                    }
                }
                if iaface {
                    sl.push(face_s.0);
                }
            }
        }

        let _ = explorer_shapes_avoiding;
        sl
    }

    /// `InitTolerance()` (`cxx:230-234`).
    pub fn init_tolerance(&mut self) {
        self.nb_tol = 0;
        self.tols[1] = 0.0;
    }

    /// `AddTolerance(shape, type)` (`cxx:238-300`).
    ///
    /// `cxx:250,263,278` iterate with `TopExp_Explorer`, which yields one entry
    /// per *occurrence* in the shape tree, not per distinct sub-shape: an edge
    /// shared by two faces is counted twice, a vertex once per incident edge.
    /// That multiplicity is what `GlobalTolerance(0)` averages, so it has to use
    /// `explorer_shapes` and not the distinct-shape helpers (`faces_of` etc.),
    /// which would change the written `UNCERTAINTY_MEASURE_WITH_UNIT`.
    pub fn add_tolerance(&mut self, shape: &TopoShape, ty: ShapeType) {
        let mut nbt = 0i32;
        let mut cmin = 0.0;
        let mut cmoy = 0.0;
        let mut cmax = 0.0;

        if ty == ShapeType::Face || ty == ShapeType::Shape {
            for sh in explorer_shapes(shape, ShapeType::Face) {
                add_tol(
                    BRepTool::face_tolerance(&Face(sh)),
                    &mut nbt,
                    &mut cmin,
                    &mut cmoy,
                    &mut cmax,
                );
            }
        }
        if ty == ShapeType::Edge || ty == ShapeType::Shape {
            for sh in explorer_shapes(shape, ShapeType::Edge) {
                add_tol(
                    BRepTool::edge_tolerance(&Edge(sh)),
                    &mut nbt,
                    &mut cmin,
                    &mut cmoy,
                    &mut cmax,
                );
            }
        }
        if ty == ShapeType::Vertex || ty == ShapeType::Shape {
            for sh in explorer_shapes(shape, ShapeType::Vertex) {
                add_tol(
                    BRepTool::vertex_tolerance(&Vertex(sh)),
                    &mut nbt,
                    &mut cmin,
                    &mut cmoy,
                    &mut cmax,
                );
            }
        }

        if nbt == 0 {
            return;
        }
        if self.nb_tol == 0 || self.tols[0] > cmin {
            self.tols[0] = cmin;
        }
        if self.nb_tol == 0 || self.tols[2] < cmax {
            self.tols[2] = cmax;
        }
        self.tols[1] += cmoy;
        self.nb_tol += nbt;
    }

    /// `GlobalTolerance(mode)` (`cxx:304-331`).
    pub fn global_tolerance(&self, mode: i32) -> f64 {
        if self.nb_tol == 0 {
            return 0.0;
        }
        if mode < 0 {
            self.tols[0]
        } else if mode == 0 {
            if self.tols[0] == self.tols[2] {
                self.tols[0]
            } else {
                self.tols[1] / self.nb_tol as f64
            }
        } else {
            self.tols[2]
        }
    }
}

/// `AddTol` (`cxx:32-65`).
fn add_tol(tol: f64, nbt: &mut i32, cmin: &mut f64, cmoy: &mut f64, cmax: &mut f64) {
    *nbt += 1;
    if *nbt == 1 {
        *cmin = tol;
        *cmoy = tol;
        *cmax = tol;
    } else {
        if *cmin > tol {
            *cmin = tol;
        }
        if *cmax < tol {
            *cmax = tol;
        }
        let mult = 1;
        *nbt += mult - 1;
        *cmoy += tol * mult as f64;
    }
}

fn push_unique(map: &mut Vec<TopoShape>, s: &TopoShape) {
    if !map.iter().any(|m| is_same(m, s)) {
        map.push(s.clone());
    }
}

/// Convenience aliases used by callers that already hold typed wrappers.
#[allow(dead_code)]
pub fn face_tolerance_sample(face: &Face) -> f64 {
    BRepTool::face_tolerance(face)
}

#[allow(dead_code)]
pub fn edge_tolerance_sample(edge: &Edge) -> f64 {
    BRepTool::edge_tolerance(edge)
}

#[allow(dead_code)]
pub fn vertex_tolerance_sample(vertex: &Vertex) -> f64 {
    BRepTool::vertex_tolerance(vertex)
}
