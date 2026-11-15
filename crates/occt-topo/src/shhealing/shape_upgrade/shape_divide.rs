//! `ShapeUpgrade_ShapeDivide` (`ShapeUpgrade_ShapeDivide.cxx`, ~402 lines).

use crate::abs::{Orientation, ShapeType};
use crate::builder::TopoBuilder;
use crate::shape::{Compound, Edge, Face, TopoShape, Wire};
use crate::shape_extend::{
    decode_status, SHAPEEXTEND_DONE, SHAPEEXTEND_DONE1, SHAPEEXTEND_DONE2, SHAPEEXTEND_FAIL1,
    SHAPEEXTEND_FAIL2, SHAPEEXTEND_FAIL3, SHAPEEXTEND_OK,
};
use crate::shape_fix_compose_shell::{ReShape, SharedReShape};
use crate::topo_tools::{explorer_shapes, explorer_shapes_avoiding, is_same};
use occt_core::toploc::TopLocLocation;

use super::face_divide::FaceDivide;
use super::tool::ShapeUpgradeTool;

/// `TopoDS_Iterator(S, /*cumOri=*/false)` (`TopoDS_Iterator.cxx:26-82` with
/// default `cumLoc=true`): stored children, moved by the parent location, with
/// no orientation composition — matches `ShapeUpgrade_ShapeDivide.cxx:134`.
fn compound_iterator_children(s: &TopoShape) -> Vec<TopoShape> {
    let stored = s.tshape.read().expect("poisoned TShape lock").children.clone();
    let parent_loc = s.location().clone();
    if parent_loc.is_identity() {
        return stored;
    }
    stored
        .into_iter()
        .map(|mut child| {
            child.move_location(&parent_loc);
            child
        })
        .collect()
}

/// `ShapeUpgrade_ShapeDivide`.
pub struct ShapeDivide {
    tool: ShapeUpgradeTool,
    status: i32,
    shape: Option<TopoShape>,
    result: Option<TopoShape>,
    segment_mode: bool,
    edge_mode: i32,
    split_face: FaceDivide,
}

impl Default for ShapeDivide {
    fn default() -> Self {
        Self::new()
    }
}

impl ShapeDivide {
    /// `ShapeUpgrade_ShapeDivide()` (`cxx:44-54`).
    pub fn new() -> Self {
        Self {
            tool: ShapeUpgradeTool::new(),
            status: 0,
            shape: None,
            result: None,
            segment_mode: true,
            edge_mode: 2,
            split_face: FaceDivide::new(),
        }
    }

    /// `Init` (`cxx:72-75`).
    pub fn init(&mut self, s: &TopoShape) {
        self.shape = Some(s.clone());
    }

    pub fn set_precision(&mut self, prec: f64) {
        self.tool.set_precision(prec);
    }

    pub fn set_max_tolerance(&mut self, maxtol: f64) {
        self.tool.set_max_tolerance(maxtol);
    }

    pub fn set_min_tolerance(&mut self, mintol: f64) {
        self.tool.set_min_tolerance(mintol);
    }

    pub fn set_surface_segment_mode(&mut self, segment: bool) {
        self.segment_mode = segment;
    }

    pub fn set_edge_mode(&mut self, mode: i32) {
        self.edge_mode = mode;
    }

    pub fn set_context(&mut self, ctx: SharedReShape) {
        self.tool.set_context(ctx);
    }

    pub fn context(&self) -> &SharedReShape {
        self.tool.context()
    }

    pub fn context_mut(&mut self) -> &mut SharedReShape {
        self.tool.context_mut()
    }

    pub fn set_split_face_tool(&mut self, tool: FaceDivide) {
        self.split_face = tool;
    }

    pub fn split_face_tool_mut(&mut self) -> &mut FaceDivide {
        &mut self.split_face
    }

    pub fn result(&self) -> Option<&TopoShape> {
        self.result.as_ref()
    }

    pub fn status(&self, status: i32) -> bool {
        decode_status(self.status, status)
    }

    /// Raw `myStatus` bitfield.
    pub fn status_bits(&self) -> i32 {
        self.status
    }

    pub fn precision(&self) -> f64 {
        self.tool.precision()
    }

    /// Replace the owned shape (used by ShapeConvertToBezier two-pass).
    pub fn set_shape(&mut self, s: TopoShape) {
        self.shape = Some(s);
    }

    pub fn shape(&self) -> Option<&TopoShape> {
        self.shape.as_ref()
    }

    /// `Perform` (`cxx:111-309`).
    pub fn perform(&mut self, new_context: bool) -> bool {
        self.status = SHAPEEXTEND_OK;
        let Some(my_shape) = self.shape.clone() else {
            self.status |= SHAPEEXTEND_FAIL1;
            return false;
        };

        if new_context {
            self.tool.set_context(SharedReShape::new());
        }

        // Compound walk (`cxx:127-164`): sharing in assemblies; when
        // `ModeConsiderLocation` is on, nullify each child's location before
        // Apply/Perform and restore it on `myResult` (`cxx:137-148`).
        if my_shape.is_compound() {
            let mut loc_status = self.status;
            let builder = TopoBuilder::new();
            let mut compound = Compound::new();
            let sav_shape = my_shape.clone();
            let consider_loc = self.tool.context().mode_consider_location();
            for child in compound_iterator_children(&sav_shape) {
                let mut shape = child;
                let loc = shape.location().clone();
                if consider_loc {
                    shape.set_location(&TopLocLocation::identity());
                }
                // `myContext->Apply(shape)` then recursive Perform(false).
                let applied = {
                    let mut ctx = self.tool.context().clone();
                    ctx.apply(&shape)
                };
                self.shape = Some(applied);
                self.perform(false);
                if let Some(mut res) = self.result.clone() {
                    if consider_loc {
                        res.set_location(&loc);
                    }
                    res.set_orientation(Orientation::compose(
                        res.orientation(),
                        sav_shape.orientation(),
                    ));
                    builder.add_compound(&mut compound, &res);
                }
                loc_status |= self.status;
            }
            self.shape = Some(sav_shape.clone());
            self.status = loc_status;
            if self.status(SHAPEEXTEND_DONE) {
                let mut ctx = self.tool.context().clone();
                let applied = ctx.apply(&compound.0);
                self.result = Some(applied.clone());
                self.tool.context_mut().replace(&sav_shape, &applied);
                return true;
            }
            self.result = Some(sav_shape);
            return false;
        }

        // Faces (`cxx:166-233`).
        {
            self.split_face.set_precision(self.tool.precision());
            self.split_face
                .set_max_tolerance(self.tool.max_tolerance());
            self.split_face
                .set_surface_segment_mode(self.segment_mode);
            if let Some(wd) = self.split_face.wire_divide_tool_opt_mut() {
                wd.set_min_tolerance(self.tool.min_tolerance());
                wd.set_edge_mode(self.edge_mode);
            }

            for face_sh in explorer_shapes(&my_shape, ShapeType::Face) {
                let mut tmp = face_sh.clone();
                tmp.set_orientation(Orientation::Forward);
                let face = Face(tmp);
                let mut ctx = self.tool.context().clone();
                let sh = ctx.apply(&face.0);
                for face2 in explorer_shapes(&sh, ShapeType::Face) {
                    let f = Face(face2.clone());
                    self.split_face.init(&f);
                    self.split_face
                        .set_context(self.tool.context().clone());
                    self.split_face.perform(0.0);
                    if self
                        .split_face
                        .status(crate::shape_extend::SHAPEEXTEND_FAIL)
                    {
                        self.status |= SHAPEEXTEND_FAIL2;
                    }
                    if self.split_face.status(SHAPEEXTEND_DONE) {
                        if let Some(r) = self.split_face.result() {
                            self.tool.context_mut().replace(&face2, r);
                        }
                        if self.split_face.status(SHAPEEXTEND_DONE1) {
                            self.status |= SHAPEEXTEND_DONE1;
                        }
                        if self.split_face.status(SHAPEEXTEND_DONE2) {
                            self.status |= SHAPEEXTEND_DONE2;
                        }
                    }
                }
            }
        }

        // Free wires (`cxx:235-270`) and free edges (`cxx:272-305`).
        if self.split_face.has_wire_divide_tool() {
            if let Some(wd) = self.split_face.wire_divide_tool_opt_mut() {
                wd.set_face(None);
                wd.set_precision(self.tool.precision());
                wd.set_max_tolerance(self.tool.max_tolerance());
                wd.set_min_tolerance(self.tool.min_tolerance());
                wd.set_edge_mode(self.edge_mode);
            }

            let free_wires =
                explorer_shapes_avoiding(&my_shape, ShapeType::Wire, ShapeType::Face);
            for wire_sh in free_wires {
                let mut tmp = wire_sh.clone();
                tmp.set_orientation(Orientation::Forward);
                let wire = Wire(tmp);
                let sh = {
                    let mut ctx = self.tool.context().clone();
                    ctx.apply(&wire.0)
                };
                for w2 in explorer_shapes(&sh, ShapeType::Wire) {
                    let w = Wire(w2.clone());
                    let ctx = self.tool.context().clone();
                    let (fail, done, new_wire) = {
                        let Some(wd) = self.split_face.wire_divide_tool_opt_mut() else {
                            break;
                        };
                        wd.load_wire(&w);
                        wd.set_context(ctx);
                        wd.perform();
                        (
                            wd.status(crate::shape_extend::SHAPEEXTEND_FAIL),
                            wd.status(SHAPEEXTEND_DONE),
                            wd.wire().map(|w| w.0.clone()),
                        )
                    };
                    if fail {
                        self.status |= SHAPEEXTEND_FAIL3;
                    }
                    if done {
                        if let Some(nw) = new_wire {
                            self.tool.context_mut().replace(&w2, &nw);
                        }
                        self.status |= SHAPEEXTEND_DONE1;
                    }
                }
            }

            let free_edges =
                explorer_shapes_avoiding(&my_shape, ShapeType::Edge, ShapeType::Wire);
            for edge_sh in free_edges {
                let mut tmp = edge_sh.clone();
                tmp.set_orientation(Orientation::Forward);
                let edge = Edge(tmp);
                let verts = explorer_shapes(&edge.0, ShapeType::Vertex);
                if verts.is_empty() {
                    continue;
                }
                let sh = {
                    let mut ctx = self.tool.context().clone();
                    ctx.apply(&edge.0)
                };
                for e2 in explorer_shapes(&sh, ShapeType::Edge) {
                    let e = Edge(e2.clone());
                    let ctx = self.tool.context().clone();
                    let (fail, done, new_wire) = {
                        let Some(wd) = self.split_face.wire_divide_tool_opt_mut() else {
                            break;
                        };
                        wd.load_edge(&e);
                        wd.set_context(ctx);
                        wd.perform();
                        (
                            wd.status(crate::shape_extend::SHAPEEXTEND_FAIL),
                            wd.status(SHAPEEXTEND_DONE),
                            wd.wire().map(|w| w.0.clone()),
                        )
                    };
                    if fail {
                        self.status |= SHAPEEXTEND_FAIL3;
                    }
                    if done {
                        if let Some(nw) = new_wire {
                            self.tool.context_mut().replace(&e2, &nw);
                        }
                        self.status |= SHAPEEXTEND_DONE1;
                    }
                }
            }
        }

        let mut ctx = self.tool.context().clone();
        let applied = ctx.apply(&my_shape);
        self.result = Some(applied.clone());
        !is_same(&applied, &my_shape)
    }
}

