//! `TopoDSToStep_MakeStepWire` (`TopoDSToStep_MakeStepWire.cxx`).

use std::sync::Arc;

use occt_topo::abs::{Orientation, ShapeType};
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Edge, TopoShape, Wire};
use occt_topo::topo_tools::{edge_vertices, edges_of_wire, is_same};
use occt_topo::brep_tools_wire_explorer::WireExplorer;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::errors::MakeWireError;
use super::make_step_edge::MakeStepEdge;
use super::make_step_vertex::MakeStepVertex;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// The `ShapeExtend_WireData::SetLast(num)` rotation
/// (`ShapeExtend_WireData.cxx`): move edges `num+1..nb` in front of `1..num`,
/// i.e. put the originally `num`-th edge last while preserving both blocks.
fn set_last(edges: &mut [Edge], num: usize) {
    if num == 0 || num >= edges.len() {
        return;
    }
    edges.rotate_left(num);
}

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

    /// `Init` — build the `EDGE_LOOP` / `VERTEX_LOOP` of a wire
    /// (`TopoDSToStep_MakeStepWire.cxx:68-292`).
    pub fn init(
        &mut self,
        a_wire: &Wire,
        a_tool: &mut Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
    ) {
        a_tool.set_current_wire(a_wire.clone());
        if std::env::var_os("DOGS_WRITE").is_some() {
            eprintln!(
                "DOGS_WRITE wire begin edges={}",
                edges_of_wire(a_wire).len()
            );
        }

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

        if a_tool.faceted() {
            // `TopoDSToStep_MakeStepWire.cxx:96-162`: PolyLoop. Walk in the
            // current face so seam and reversed edge occurrences follow the
            // face's connected wire order, then write each edge's start point.
            let mut polygon = Vec::new();
            let mut explorer = if let Some(face) = a_tool.current_face() {
                WireExplorer::of_wire_on_face(a_wire, face)
            } else {
                WireExplorer::of_wire(a_wire)
            };
            while explorer.more() {
                let Some(edge) = explorer.current_edge() else {
                    self.error = MakeWireError::WireOther;
                    self.root.done = false;
                    return;
                };
                let (mut v1, _) = edge_vertices(&edge);
                if edge.0.orientation() != Orientation::Forward {
                    let (_, v2) = edge_vertices(&edge);
                    v1 = v2;
                }
                let Some(vertex) = v1 else {
                    self.error = MakeWireError::WireOther;
                    self.root.done = false;
                    return;
                };
                let mut mk_vertex = MakeStepVertex::new();
                mk_vertex.init(&vertex, a_tool, fp, factors, write_nonmanifold);
                let point = mk_vertex
                    .value()
                    .and_then(|vp| vp.refs.first().cloned());
                let Some(point) = point.filter(|_| mk_vertex.is_done()) else {
                    if let Some(b) = result_from_shape(fp, &vertex.0) {
                        b.add_warning(" a Vertex Point not mapped");
                    }
                    self.error = MakeWireError::WireOther;
                    self.root.done = false;
                    return;
                };
                polygon.push(point);
                explorer.next();
            }

            if polygon.len() < 3 {
                if let Some(b) = result_from_shape(fp, &a_wire.0) {
                    b.add_warning(" PolyLoop: Wire has less than 3 points");
                }
                self.error = MakeWireError::WireOther;
                self.root.done = false;
                return;
            }
            let mut item = StepGeomItem::new("POLY_LOOP");
            item.refs = polygon;
            let item = Arc::new(item);
            a_tool.bind(&a_wire.0, item.clone());
            self.error = MakeWireError::WireDone;
            self.root.done = true;
            self.result = Some(item);
            return;
        }

        // --------
        // EdgeLoop
        // --------
        // `cxx:175-180`: `ShapeFix_Wire STW(ForwardWire, aTool.CurrentFace(),
        // Precision::Confusion()); STW->FixReorder(true);`. The wire order is
        // not consumed below, so the reorder only affects the emitted sequence
        // and not the loop membership; the bi-periodic both-mode arm of
        // `ShapeFix_Wire::FixReorder` (`ShapeFix_Wire.cxx:497-506`) is not
        // ported.
        let mut forward = a_wire.0.clone();
        forward.set_orientation(Orientation::Forward);
        let edges = edges_of_wire(&Wire(forward));

        // `cxx:186-196`: collect the not degenerated edges.
        let non_degenerated: Vec<Edge> = edges
            .iter()
            .filter(|e| !BRepTool::is_degenerated(e))
            .cloned()
            .collect();

        // `cxx:197-237`: a wire that is entirely seam pairs (a closed surface
        // such as a complete sphere) collapses to a single `VERTEX_LOOP`.
        let nb = non_degenerated.len();
        if nb > 0 && nb % 2 == 0 {
            let mut ie = 1usize;
            while ie < nb {
                if is_same(&non_degenerated[ie - 1].0, &non_degenerated[ie].0) {
                    break;
                }
                ie += 1;
            }
            if ie < nb {
                // `cxx:212`: `anExtWire2->SetLast(ie);`
                let mut ordered = non_degenerated.clone();
                set_last(&mut ordered, ie);
                let mut symmetric = true;
                for idx in (nb / 2 + 1)..=nb {
                    if !is_same(&ordered[idx - 1].0, &ordered[nb - idx].0) {
                        symmetric = false;
                        break;
                    }
                }
                if symmetric {
                    // `cxx:221-232`: `ShapeAnalysis_Edge sae;
                    // V = sae.FirstVertex(anExtWire2->Edge(1));` then a
                    // `StepShape_VertexLoop` over that vertex.
                    let (Some(v), _) = edge_vertices(&ordered[0]) else {
                        self.error = MakeWireError::WireOther;
                        self.root.done = false;
                        return;
                    };
                    let mut mk_vertex = MakeStepVertex::new();
                    mk_vertex.init(&v, a_tool, fp, factors, write_nonmanifold);
                    let Some(vertex_item) = mk_vertex.value() else {
                        self.error = MakeWireError::WireOther;
                        self.root.done = false;
                        return;
                    };
                    let mut vloop = StepGeomItem::new("VERTEX_LOOP");
                    vloop.push_ref(vertex_item);
                    let item = Arc::new(vloop);
                    a_tool.bind(&a_wire.0, item.clone());
                    self.error = MakeWireError::WireDone;
                    self.root.done = true;
                    self.result = Some(item);
                    return;
                }
            }
        }

        // `cxx:239-272`: one `ORIENTED_EDGE` per non degenerated edge.
        let mut oriented: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut mk_edge = MakeStepEdge::new();
        for e in &edges {
            // `cxx:246-252`: a degenerated edge never becomes an
            // `EDGE_CURVE`; it is dropped from the loop with a warning.
            if BRepTool::is_degenerated(e) {
                if let Some(b) = result_from_shape(fp, &a_wire.0) {
                    b.add_warning(" EdgeLoop: Degenerated Pcurve not mapped");
                }
                continue;
            }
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
        let _ = (ShapeType::Wire, TopoShape::new);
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
