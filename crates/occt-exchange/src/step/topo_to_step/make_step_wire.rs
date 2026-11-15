//! `TopoDSToStep_MakeStepWire` (`TopoDSToStep_MakeStepWire.cxx`).

use std::sync::Arc;

use occt_topo::abs::{Orientation, ShapeType};
use occt_topo::shape::{Edge, TopoShape, Wire};
use occt_topo::topo_tools::{edges_of_wire, is_same};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::errors::MakeWireError;
use super::make_step_edge::MakeStepEdge;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeStepWire`.
pub struct MakeStepWire {
    root: TopoDsToStepRoot,
    error: MakeWireError,
    result: Option<Arc<StepGeomItem>>,
}

impl Default for MakeStepWire {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeStepWire {
    pub fn new() -> Self {
        Self {
            root: TopoDsToStepRoot::new(),
            error: MakeWireError::WireOther,
            result: None,
        }
    }

    /// `Init` — explore FORWARD wire edges, emit EDGE_LOOP of ORIENTED_EDGE.
    pub fn init(
        &mut self,
        a_wire: &Wire,
        a_tool: &mut Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
    ) {
        a_tool.set_current_wire(a_wire.clone());

        if a_tool.is_bound(&a_wire.0) {
            self.error = MakeWireError::WireDone;
            self.root.done = true;
            self.result = a_tool.find(&a_wire.0);
            return;
        }

        if matches!(
            a_wire.0.orientation(),
            Orientation::Internal | Orientation::External
        ) {
            if let Some(b) = result_from_shape(fp, &a_wire.0) {
                b.add_warning(" Wire from Non Manifold Topology");
            }
            self.error = MakeWireError::NonManifoldWire;
            self.root.done = false;
            return;
        }

        // Explore in FORWARD (`cxx` wire exploration).
        let mut forward = a_wire.0.clone();
        forward = forward.oriented(Orientation::Forward);
        let edges = edges_of_wire(&Wire(forward));

        let mut oriented: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut mk_edge = MakeStepEdge::new();
        for e in &edges {
            mk_edge.init(e, a_tool, fp, factors, write_nonmanifold);
            if !mk_edge.is_done() {
                continue;
            }
            let Some(ec) = mk_edge.value() else {
                continue;
            };
            let sense = e.0.orientation() == Orientation::Forward;
            let mut oe = StepGeomItem::new("ORIENTED_EDGE");
            oe.push_ref(ec);
            oe.reals.push(if sense { 1.0 } else { 0.0 });
            oriented.push(Arc::new(oe));
        }

        if oriented.is_empty() {
            self.error = MakeWireError::WireOther;
            self.root.done = false;
            return;
        }

        let mut loop_item = StepGeomItem::new("EDGE_LOOP");
        for oe in oriented {
            loop_item.push_ref(oe);
        }
        let item = Arc::new(loop_item);
        a_tool.bind(&a_wire.0, item.clone());
        self.error = MakeWireError::WireDone;
        self.root.done = true;
        self.result = Some(item);
        let _ = (ShapeType::Wire, is_same, Edge::wrap, TopoShape::new);
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.result.clone()
    }

    pub fn error(&self) -> MakeWireError {
        self.error
    }
}
