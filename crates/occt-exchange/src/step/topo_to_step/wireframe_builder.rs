//! `TopoDSToStep_WireframeBuilder` (`TopoDSToStep_WireframeBuilder.cxx`).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::shape::{Edge, TopoShape, Vertex};
use occt_topo::topo_tools::{explorer_shapes, shapes_of};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;

use super::make_step_edge::MakeStepEdge;
use super::make_step_vertex::MakeStepVertex;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_WireframeBuilder` — collect curve / vertex items from a shape.
pub struct WireframeBuilder {
    root: TopoDsToStepRoot,
    items: Vec<Arc<StepGeomItem>>,
}

impl WireframeBuilder {
    pub fn from_shape(
        a_shape: &TopoShape,
        tool: &mut Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
    ) -> Self {
        let mut items: Vec<Arc<StepGeomItem>> = Vec::new();

        // Edges -> EDGE_CURVE / curve geometry.
        let mut mk_edge = MakeStepEdge::new();
        for esh in explorer_shapes(a_shape, ShapeType::Edge) {
            let Some(edge) = Edge::wrap(esh) else {
                continue;
            };
            mk_edge.init(&edge, tool, fp, factors, write_nonmanifold);
            if let Some(ec) = mk_edge.value() {
                // GeometricCurveSet wants geometric items; prefer nested curve.
                if let Some(curve) = ec.refs.get(2) {
                    items.push(curve.clone());
                } else {
                    items.push(ec);
                }
            }
        }

        // Free vertices (not already covered) -> VERTEX_POINT / point.
        let mut mk_vertex = MakeStepVertex::new();
        for vsh in shapes_of(a_shape, ShapeType::Vertex) {
            let Some(v) = Vertex::wrap(vsh) else {
                continue;
            };
            mk_vertex.init(&v, tool, fp, factors, write_nonmanifold);
            if let Some(vp) = mk_vertex.value() {
                if let Some(p) = vp.refs.first() {
                    items.push(p.clone());
                } else {
                    items.push(vp);
                }
            }
        }

        let done = !items.is_empty();
        Self {
            root: TopoDsToStepRoot {
                done,
                toler: 0.0,
            },
            items,
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Vec<Arc<StepGeomItem>> {
        self.items.clone()
    }
}
