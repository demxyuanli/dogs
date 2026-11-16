//! `TopoDSToStep_MakeStepEdge` (`TopoDSToStep_MakeStepEdge.cxx`).

use std::sync::Arc;

use occt_topo::abs::Orientation;
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Edge, Face, TopoShape, Vertex};
use occt_topo::topo_tools::{edge_vertices, explorer_shapes, is_same};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::step::geom_to_step::MakeCurve;
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::errors::MakeEdgeError;
use super::make_step_vertex::MakeStepVertex;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeStepEdge`.
pub struct MakeStepEdge {
    root: TopoDsToStepRoot,
    error: MakeEdgeError,
    result: Option<Arc<StepGeomItem>>,
}

impl Default for MakeStepEdge {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeStepEdge {
    pub fn new() -> Self {
        Self {
            root: TopoDsToStepRoot::new(),
            error: MakeEdgeError::EdgeOther,
            result: None,
        }
    }

    /// `Init` (`cxx:75-`).
    pub fn init(
        &mut self,
        a_edge: &Edge,
        a_tool: &mut Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
    ) {
        a_tool.set_current_edge(a_edge.clone());

        if write_nonmanifold != 0 {
            if let Some(existing) = find_typed_edge(fp, &a_edge.0) {
                self.error = MakeEdgeError::EdgeDone;
                self.result = Some(existing);
                self.root.done = true;
                return;
            }
        }

        if a_tool.is_bound(&a_edge.0) {
            self.error = MakeEdgeError::EdgeDone;
            self.root.done = true;
            self.result = a_tool.find(&a_edge.0);
            return;
        }

        let mut is_seam = false;
        if let Some(face) = a_tool.current_face() {
            // `BRep_Tool::IsClosed(E, F)` stand-in via seam occurrence count.
            let mut count = 0;
            for e in explorer_shapes(&face.0, occt_topo::abs::ShapeType::Edge) {
                if is_same(&a_edge.0, &e) {
                    count += 1;
                }
            }
            is_seam = count >= 2;
        }

        if matches!(
            a_edge.0.orientation(),
            Orientation::Internal | Orientation::External
        ) {
            if let Some(b) = result_from_shape(fp, &a_edge.0) {
                b.add_warning(" Edge(internal/external) from Non Manifold Topology");
            }
            self.error = MakeEdgeError::NonManifoldEdge;
            self.root.done = false;
            return;
        }

        let (vfirst, vlast) = edge_vertices(a_edge);
        let Some(vfirst) = vfirst else {
            self.error = MakeEdgeError::EdgeOther;
            self.root.done = false;
            return;
        };
        let Some(vlast) = vlast else {
            self.error = MakeEdgeError::EdgeOther;
            self.root.done = false;
            return;
        };

        let mut mk_vertex = MakeStepVertex::new();
        mk_vertex.init(&vfirst, a_tool, fp, factors, write_nonmanifold);
        let Some(v1) = mk_vertex.value() else {
            if let Some(b) = result_from_shape(fp, &a_edge.0) {
                b.add_warning(" First Vertex of Edge not mapped");
            }
            self.error = MakeEdgeError::EdgeOther;
            self.root.done = false;
            return;
        };
        mk_vertex.init(&vlast, a_tool, fp, factors, write_nonmanifold);
        let Some(v2) = mk_vertex.value() else {
            if let Some(b) = result_from_shape(fp, &a_edge.0) {
                b.add_warning(" Last Vertex of Edge not mapped");
            }
            self.error = MakeEdgeError::EdgeOther;
            self.root.done = false;
            return;
        };

        // GeomToStep_MakeCurve (`cxx:260-261`): null geometry when not done.
        let curve_item = emit_edge_curve_geom(a_edge, factors);

        let mut ec = StepGeomItem::new("EDGE_CURVE");
        ec.push_ref(v1);
        ec.push_ref(v2);
        if let Some(c) = curve_item {
            ec.push_ref(c);
        }
        ec.reals.push(1.0); // same_sense .T.

        // Seam edges stay `EDGE_CURVE` in the physical file. OCCT's
        // `StepGeom_SeamCurve` is a SELECT enrichment with two pcurves; emitting
        // a bare `SEAM_CURVE(...)` with EDGE_CURVE arity is not valid STEP and
        // breaks cone/cylinder viewers. Full SeamCurve OwnParams is UNPORTED.
        let _ = is_seam;

        let item = Arc::new(ec);
        a_tool.bind(&a_edge.0, item.clone());
        self.error = MakeEdgeError::EdgeDone;
        self.root.done = true;
        self.result = Some(item);
        let _ = Face::wrap;
        let _ = Vertex::wrap;
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.result.clone()
    }

    pub fn error(&self) -> MakeEdgeError {
        self.error
    }
}

fn emit_edge_curve_geom(edge: &Edge, factors: &StepDataFactors) -> Option<Arc<StepGeomItem>> {
    if BRepTool::is_degenerated(edge) {
        return None;
    }
    let curve = BRepTool::edge_curve(edge)?;
    let mk = MakeCurve::from_curve(curve.as_ref(), factors);
    mk.value()
}

fn find_typed_edge(fp: &FinderProcess, shape: &TopoShape) -> Option<Arc<StepGeomItem>> {
    let binder = result_from_shape(fp, shape)?;
    let mut cur = Some(binder);
    while let Some(b) = cur {
        if let Some(simple) = b
            .as_any()
            .downcast_ref::<crate::transfer::binder::SimpleBinderOfTransient>()
        {
            if let Some(res) = simple.result() {
                if let Some(item) = res.downcast_ref::<StepGeomItem>() {
                    if item.type_name == "EDGE_CURVE" || item.type_name == "SEAM_CURVE" {
                        return Some(Arc::new(item.clone()));
                    }
                }
            }
        }
        cur = b.next_result();
    }
    None
}
