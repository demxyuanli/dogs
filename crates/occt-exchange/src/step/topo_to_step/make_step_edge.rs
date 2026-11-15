//! `TopoDSToStep_MakeStepEdge` (`TopoDSToStep_MakeStepEdge.cxx`).

use std::sync::Arc;

use occt_topo::abs::Orientation;
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Edge, Face, TopoShape, Vertex};
use occt_topo::topo_tools::{edge_vertices, explorer_shapes, is_same};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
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

        // Geometry: GeomToStep_MakeCurve residual — bind curve draft when present.
        let curve_item = emit_edge_curve_geom(a_edge, factors);

        let mut ec = StepGeomItem::new("EDGE_CURVE");
        ec.push_ref(v1);
        ec.push_ref(v2);
        if let Some(c) = curve_item {
            ec.push_ref(c);
        }
        ec.reals.push(1.0); // same_sense .T.

        // SeamCurve residual (`cxx` seam branch): mark via type when seam.
        if is_seam {
            let mut seam = StepGeomItem::new("SEAM_CURVE");
            for r in &ec.refs {
                seam.push_ref(r.clone());
            }
            seam.reals = ec.reals.clone();
            let item = Arc::new(seam);
            a_tool.bind(&a_edge.0, item.clone());
            self.error = MakeEdgeError::EdgeDone;
            self.root.done = true;
            self.result = Some(item);
            return;
        }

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
    let _ = factors;
    if BRepTool::is_degenerated(edge) {
        return None;
    }
    let curve = BRepTool::edge_curve(edge)?;
    // Prefer analytic LINE when present; else generic CURVE draft.
    if curve.is_line() {
        let mut line = StepGeomItem::new("LINE");
        if let Some(l) = curve.gp_line() {
            let mut p = StepGeomItem::new("CARTESIAN_POINT");
            p.reals = vec![l.location().x(), l.location().y(), l.location().z()];
            let mut d = StepGeomItem::new("DIRECTION");
            d.reals = vec![l.direction().x(), l.direction().y(), l.direction().z()];
            let mut vec = StepGeomItem::new("VECTOR");
            vec.push_ref(Arc::new(d));
            vec.reals.push(1.0);
            line.push_ref(Arc::new(p));
            line.push_ref(Arc::new(vec));
        }
        return Some(Arc::new(line));
    }
    Some(Arc::new(StepGeomItem::new("CURVE")))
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
