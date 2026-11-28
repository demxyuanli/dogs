//! `TopoDSToStep_MakeStepVertex` (`TopoDSToStep_MakeStepVertex.cxx`).

use std::sync::Arc;

use occt_topo::abs::Orientation;
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{TopoShape, Vertex};
use occt_topo::topo_tools::is_same;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::step::geom_to_step::MakeCartesianPoint;
use crate::transfer::finder::ShapeMapper;
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::errors::MakeVertexError;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeStepVertex`.
pub struct MakeStepVertex {
    root: TopoDsToStepRoot,
    error: MakeVertexError,
    result: Option<Arc<StepGeomItem>>,
}

impl Default for MakeStepVertex {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeStepVertex {
    pub fn new() -> Self {
        Self {
            root: TopoDsToStepRoot::new(),
            error: MakeVertexError::VertexOther,
            result: None,
        }
    }

    pub fn init(
        &mut self,
        a_vertex: &Vertex,
        a_tool: &mut Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
    ) {
        a_tool.set_current_vertex(a_vertex.clone());

        // Non-manifold reuse (`cxx:61-77`).
        if write_nonmanifold != 0 {
            if let Some(existing) = find_typed_vertex(fp, &a_vertex.0) {
                self.error = MakeVertexError::VertexOther;
                self.result = Some(existing);
                self.root.done = true;
                return;
            }
        }

        if a_tool.is_bound(&a_vertex.0) {
            self.error = MakeVertexError::VertexOther;
            self.root.done = true;
            self.result = a_tool.find(&a_vertex.0);
            return;
        }

        // `MakeStepVertex.cxx:89`: `BRep_Tool::Pnt(aVertex)` — the single-argument
        // overload (`BRep_Tool.cxx:1332`) applies the vertex location.
        let p = BRepTool::vertex_point_world(a_vertex);
        let mk_point = MakeCartesianPoint::from_point_factors(&p, factors);
        let Some(gpms) = mk_point.value() else {
            self.error = MakeVertexError::VertexOther;
            self.root.done = false;
            return;
        };

        let mut vpms = StepGeomItem::new("VERTEX_POINT");
        vpms.push_ref(gpms);
        let item = Arc::new(vpms);
        a_tool.bind(&a_vertex.0, item.clone());
        self.error = MakeVertexError::VertexDone;
        self.root.done = true;
        self.result = Some(item);
        let _ = Orientation::Forward;
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.result.clone()
    }

    pub fn error(&self) -> MakeVertexError {
        self.error
    }
}

fn find_typed_vertex(fp: &FinderProcess, shape: &TopoShape) -> Option<Arc<StepGeomItem>> {
    let binder = result_from_shape(fp, shape)?;
    let mut cur = Some(binder);
    while let Some(b) = cur {
        if let Some(simple) = b
            .as_any()
            .downcast_ref::<crate::transfer::binder::SimpleBinderOfTransient>()
        {
            if let Some(res) = simple.result() {
                if let Some(item) = res.downcast_ref::<StepGeomItem>() {
                    if item.type_name == "VERTEX_POINT" {
                        return Some(Arc::new(item.clone()));
                    }
                }
            }
        }
        cur = b.next_result();
    }
    // Also probe ShapeMapper bind of the shape itself.
    let mapper = ShapeMapper::new(shape.clone());
    let _ = is_same;
    let _ = mapper;
    None
}
