//! `TopoDSToStep_MakeStepEdge` (`TopoDSToStep_MakeStepEdge.cxx`).

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

use occt_topo::abs::Orientation;

// Diagnostic only (DOGS_WRITE): first slow edges, sampled for stage ratios.
static SLOW_N: AtomicU64 = AtomicU64::new(0);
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
        let trace = std::env::var_os("DOGS_WRITE").is_some();
        let t0 = std::time::Instant::now();
        if trace {
            let (f, l) = BRepTool::edge_parameters(a_edge);
            eprintln!("DOGS_WRITE edge begin range=({f:.6},{l:.6})");
        }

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

        let t_seam = std::time::Instant::now();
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
        let d_seam = t_seam.elapsed().as_secs_f64();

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

        let t_vert = std::time::Instant::now();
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

        let d_vert = t_vert.elapsed().as_secs_f64();
        // GeomToStep_MakeCurve (`cxx:260-261`): null geometry when not done;
        // `cxx:263-309` synthesizes from pcurve when 3d is absent.
        let curve_kind = BRepTool::edge_curve(a_edge)
            .map(|c| {
                if c.is_line() {
                    ("line", 0usize)
                } else if c.gp_circ().is_some() {
                    ("circle", 0)
                } else if let Some(p) = c.bspline_poles() {
                    ("bspline", p.len())
                } else {
                    ("other", 0)
                }
            })
            .unwrap_or(("none", 0));
        let t_curve = std::time::Instant::now();
        let mut curve_item = emit_edge_curve_geom(a_edge, a_tool, factors);
        let d_curve = t_curve.elapsed().as_secs_f64();

        // `MakeStepEdge.cxx:332-353`: when `PCurveMode() != 0`, wrap the 3d
        // curve in `SURFACE_CURVE` / `SEAM_CURVE` with an empty associated
        // geometry array (filled later by MakeStepFace). Master is
        // `pscrPcurveS1`.
        if a_tool.pcurve_mode() != 0 {
            if let Some(c3d) = curve_item.take() {
                let ty = if is_seam {
                    "SEAM_CURVE"
                } else {
                    "SURFACE_CURVE"
                };
                // Refs only: format_step_geom_entity pads associated_geometry
                // to `($,$)`; MakeStepFace pushes PCURVE refs into slots.
                let mut sc = StepGeomItem::new(ty);
                sc.push_ref(c3d);
                curve_item = Some(Arc::new(sc));
            }
        }

        let mut ec = StepGeomItem::new("EDGE_CURVE");
        ec.push_ref(v1);
        ec.push_ref(v2);
        if let Some(c) = curve_item {
            ec.push_ref(c);
        }
        ec.reals.push(1.0); // same_sense .T.

        if trace {
            let total = t0.elapsed().as_secs_f64();
            if total > 0.005
                && SLOW_N.fetch_add(1, Ordering::Relaxed) < 20
            {
                eprintln!(
                    "DOGS_WRITE edge slow seam={:.3}s vert={:.3}s curve={:.3}s total={:.3}s kind={}({})",
                    d_seam, d_vert, d_curve, total, curve_kind.0, curve_kind.1
                );
            }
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

fn emit_edge_curve_geom(
    edge: &Edge,
    a_tool: &Tool,
    factors: &StepDataFactors,
) -> Option<Arc<StepGeomItem>> {
    if BRepTool::is_degenerated(edge) {
        return None;
    }
    // `MakeStepEdge.cxx:191-198`: `BRepAdaptor_Curve(aEdge)` then
    // `C = CA.Curve().Curve()` + `C->Transform(CA.Trsf())` — the 3D curve is
    // written with the edge placement applied.
    if let Some(curve) = BRepTool::edge_curve_world(edge) {
        let mk = MakeCurve::from_curve(curve.as_ref(), factors);
        return mk.value();
    }
    // `MakeStepEdge.cxx:263-309`: synthesize from pcurve on CurrentFace.
    emit_curve_from_pcurve(edge, a_tool, factors)
}

/// `MakeStepEdge.cxx:274-308` — plane+line → LINE; else degree-1 BSpline Nbpt=21.
fn emit_curve_from_pcurve(
    edge: &Edge,
    a_tool: &Tool,
    factors: &StepDataFactors,
) -> Option<Arc<StepGeomItem>> {
    use occt_geom::bspline_curve::GeomBSplineCurve;
    use occt_topo::boptools_2d::curve_on_surface_oriented;

    const NBPT: usize = 21;
    let face = a_tool.current_face()?;
    // `MakeStepEdge.cxx:275`: the sampled 3D points come from
    // `CA.Value(U)` on `BRepAdaptor_Curve(aEdge)`, i.e. placed coordinates,
    // so the pcurve is evaluated on the placed surface.
    let surf = BRepTool::face_surface_world(face)?;
    let (c2d, u1, u2) = curve_on_surface_oriented(edge, face, false)?;
    // `MakeStepEdge.cxx:274-278` tests the *3D adaptor* type, `SA.GetType() ==
    // GeomAbs_Plane && CA.GetType() == GeomAbs_Line`, where `CA` is the
    // `BRepAdaptor_Curve(aEdge)` built at `cxx:194`. It must not be tested on
    // the pcurve: this arm is only reachable when `C = CA.Curve().Curve()` was
    // null (`cxx:197`), and `BRepAdaptor_Curve::Initialize(E)` then loads only
    // `myConSurf`, leaving `myCurve` default-constructed so that `GetType()`
    // answers the initial `GeomAbs_OtherCurve` (`GeomAdaptor_Curve.hxx:95`,
    // `:179`). OCCT's plane+line shortcut is therefore unreachable on this
    // path and always falls through to the 21-point spline below; testing
    // `c2d` instead would emit a LINE where OCCT emits the spline.
    let ca_is_line = BRepTool::edge_curve_world(edge)
        .map(|c| c.gp_line().is_some())
        .unwrap_or(false);
    if surf.gp_pln().is_some() && ca_is_line {
        let p1 = {
            let uv = c2d.d0(u1);
            surf.value(uv.x(), uv.y())
        };
        let p2 = {
            let uv = c2d.d0(u2);
            surf.value(uv.x(), uv.y())
        };
        let dir = occt_core::gp::GpDir::from_vec(&occt_core::gp::GpVec::from_pnts(&p1, &p2))
            .unwrap_or_else(|_| occt_core::gp::GpDir::default_dir());
        let line = occt_geom::line::GeomLine::new(occt_core::gp::GpLin::from_pnt_dir(p1, dir));
        return MakeCurve::from_curve(&line, factors).value();
    }
    let mut poles = Vec::with_capacity(NBPT);
    let mut knots = Vec::with_capacity(NBPT);
    let mut mults = vec![1i32; NBPT];
    for i in 0..NBPT {
        let u = u1 + (i as f64) * (u2 - u1) / ((NBPT - 1) as f64);
        let uv = c2d.d0(u);
        poles.push(surf.value(uv.x(), uv.y()));
        knots.push(u);
    }
    mults[0] = 2;
    mults[NBPT - 1] = 2;
    let bs = GeomBSplineCurve::from_poles_knots_mults(poles, knots, mults, 1).ok()?;
    MakeCurve::from_curve(&bs, factors).value()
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
