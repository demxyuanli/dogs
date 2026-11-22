//! `TopoDSToStep_MakeStepFace` (`TopoDSToStep_MakeStepFace.cxx`).

use std::sync::Arc;

use occt_topo::abs::{Orientation, ShapeType};
use occt_topo::boptools_2d::curve_on_surface_oriented;
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Edge, Face, TopoShape, Wire};
use occt_topo::topo_tools::{explorer_shapes, wires_of_face};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::step::geom_to_step::{
    make_pcurve, prepare_pcurve_for_step, radian_to_degree, MakeCurve2d, MakeSurface,
};
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::errors::MakeFaceError;
use super::make_step_wire::MakeStepWire;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeStepFace`.
pub struct MakeStepFace {
    root: TopoDsToStepRoot,
    error: MakeFaceError,
    result: Option<Arc<StepGeomItem>>,
}

impl Default for MakeStepFace {
    fn default() -> Self {
        Self::new()
    }
}

impl MakeStepFace {
    pub fn new() -> Self {
        Self {
            root: TopoDsToStepRoot::new(),
            error: MakeFaceError::FaceOther,
            result: None,
        }
    }

    /// `Init` (`cxx:99-`).
    pub fn init(
        &mut self,
        a_face: &Face,
        a_tool: &mut Tool,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_nonmanifold: i32,
    ) {
        // Face given with relative orientation; work on FORWARD (`cxx:109-111`).
        let mut sh = a_face.0.clone();
        sh = sh.oriented(Orientation::Forward);
        let Some(forward_face) = Face::wrap(sh) else {
            self.error = MakeFaceError::FaceOther;
            self.root.done = false;
            return;
        };
        a_tool.set_current_face(forward_face.clone());

        // Non-manifold linking (`cxx:116-131`).
        if write_nonmanifold != 0 {
            if let Some(an_af) = find_typed_face(fp, &a_face.0) {
                let mut linking = StepGeomItem::new("ADVANCED_FACE");
                for r in &an_af.refs {
                    linking.push_ref(r.clone());
                }
                // Flip same_sense.
                let sense = an_af.reals.first().copied().unwrap_or(1.0);
                linking.reals.push(if sense > 0.5 { 0.0 } else { 1.0 });
                self.error = MakeFaceError::FaceDone;
                self.result = Some(Arc::new(linking));
                self.root.done = true;
                return;
            }
        }

        if a_tool.is_bound(&a_face.0) {
            self.error = MakeFaceError::FaceDone;
            self.root.done = true;
            self.result = a_tool.find(&a_face.0);
            return;
        }

        if matches!(
            a_face.0.orientation(),
            Orientation::Internal | Orientation::External
        ) {
            if let Some(b) = result_from_shape(fp, &a_face.0) {
                b.add_warning(" Face from Non Manifold Topology");
            }
            self.error = MakeFaceError::NonManifoldFace;
            self.root.done = false;
            return;
        }

        let wires = wires_of_face(&forward_face);
        if wires.is_empty() {
            if let Some(b) = result_from_shape(fp, &a_face.0) {
                b.add_warning(" Face without wire not mapped");
            }
            self.error = MakeFaceError::InfiniteFace;
            self.root.done = false;
            return;
        }

        let Some(surf) = BRepTool::face_surface(&forward_face) else {
            if let Some(b) = result_from_shape(fp, &a_face.0) {
                b.add_warning(" Face without geometry not mapped");
            }
            self.error = MakeFaceError::FaceOther;
            self.root.done = false;
            return;
        };
        // `MakeStepFace.cxx:176-184`: peel RectangularTrimmedSurface to basis —
        // a STEP face must not carry RECTANGULAR_TRIMMED_SURFACE.
        let surf = match surf.rectangular_trimmed_basis() {
            Some(b) => b,
            None => surf,
        };
        a_tool.set_surface_reversed(false);

        // GeomToStep_MakeSurface (`MakeStepFace.cxx` surface Init).
        let Some(surface_item) = emit_surface(surf.as_ref(), factors) else {
            if let Some(b) = result_from_shape(fp, &a_face.0) {
                b.add_warning(" Face without Step surface not mapped");
            }
            self.error = MakeFaceError::FaceOther;
            self.root.done = false;
            return;
        };

        let mut bounds: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut mk_wire = MakeStepWire::new();
        // TopoDSToStep_MakeStepFace.cxx:297-327 — always FaceBound (not OuterBound).
        // Wires were explored on the FORWARD face above, so `w.Orientation()` is
        // the stored relative orientation. cxx:319-325:
        //   face FORWARD  -> (wire == FORWARD)
        //   face REVERSED -> (wire == REVERSED)
        // i.e. `wire_fwd == face_forward`. A further negation on the REVERSED
        // arm inverted FACE_BOUND vs OCCT / WriteCtx (Shape-1: 42/21 vs 32/31).
        let face_forward = a_face.0.orientation().is_forward();
        for w in wires.iter() {
            mk_wire.init(w, a_tool, fp, factors, write_nonmanifold);
            if !mk_wire.is_done() {
                continue;
            }
            let Some(loop_item) = mk_wire.value() else {
                continue;
            };
            let bound_forward = w.0.orientation().is_forward() == face_forward;
            let mut fb = StepGeomItem::new("FACE_BOUND");
            fb.push_ref(loop_item);
            fb.reals.push(if bound_forward { 1.0 } else { 0.0 });
            bounds.push(Arc::new(fb));
        }

        if bounds.is_empty() {
            self.error = MakeFaceError::NoWireMapped;
            self.root.done = false;
            return;
        }

        // `MakeStepFace.cxx:329-460`: attach PCURVEs to SURFACE_CURVE / SEAM_CURVE.
        if !a_tool.faceted() && a_tool.pcurve_mode() != 0 {
            attach_pcurves(
                &forward_face,
                &surface_item,
                a_tool,
                factors,
            );
        }

        let same_sense = a_face.0.orientation() == Orientation::Forward;
        let mut af = StepGeomItem::new("ADVANCED_FACE");
        for b in bounds {
            af.push_ref(b);
        }
        af.push_ref(surface_item);
        af.reals.push(if same_sense { 1.0 } else { 0.0 });

        let item = Arc::new(af);
        a_tool.bind(&a_face.0, item.clone());
        self.error = MakeFaceError::FaceDone;
        self.root.done = true;
        self.result = Some(item);
        let _ = (ShapeType::Face, TopoShape::new, Wire::new, factors);
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.result.clone()
    }

    pub fn error(&self) -> MakeFaceError {
        self.error
    }
}

fn emit_surface(
    surf: &dyn occt_geom::Surface,
    factors: &StepDataFactors,
) -> Option<Arc<StepGeomItem>> {
    MakeSurface::from_surface(surf, factors).value()
}

/// `MakeStepFace.cxx:329-460` — fill `associated_geometry` on surface/seam curves.
fn attach_pcurves(
    forward_face: &Face,
    surface_item: &Arc<StepGeomItem>,
    a_tool: &mut Tool,
    factors: &StepDataFactors,
) {
    for sh in explorer_shapes(&forward_face.0, ShapeType::Edge) {
        let Some(edge) = Edge::wrap(sh) else {
            continue;
        };
        if BRepTool::is_degenerated(&edge) {
            continue;
        }
        let Some((c2d, cf, cl)) = curve_on_surface_oriented(&edge, forward_face, false) else {
            continue;
        };
        if !a_tool.is_bound(&edge.0) {
            continue;
        }
        let Some(ec_arc) = a_tool.find(&edge.0) else {
            continue;
        };
        if ec_arc.type_name != "EDGE_CURVE" || ec_arc.refs.len() < 3 {
            continue;
        }
        let sc_arc = &ec_arc.refs[2];
        if sc_arc.type_name != "SURFACE_CURVE" && sc_arc.type_name != "SEAM_CURVE" {
            continue;
        }
        // `MakeStepFace.cxx:370-408`: trim/convert then `RadianToDegree`.
        let Some(surf) = BRepTool::face_surface(forward_face) else {
            continue;
        };
        let c2d = prepare_pcurve_for_step(c2d, surf.as_ref(), cf, cl);
        let c2d = radian_to_degree(c2d.as_ref(), surf.as_ref(), factors);
        let mk = MakeCurve2d::from_curve2d(c2d.as_ref(), factors);
        let Some(c2d_item) = mk.value() else {
            continue;
        };
        let pc = make_pcurve(surface_item.clone(), c2d_item);
        // Mutate the same SURFACE_CURVE Arc EdgeCurve already references.
        let n = sc_arc.assoc_len();
        if n == 0 {
            sc_arc.push_assoc(pc.clone());
            if sc_arc.type_name == "SEAM_CURVE" {
                // `cxx:451-454`: seed both slots with the first pcurve.
                sc_arc.push_assoc(pc);
            }
        } else if n == 1 {
            sc_arc.push_assoc(pc);
        } else if sc_arc.type_name == "SEAM_CURVE" {
            // Second distinct pcurve on the seam (`cxx:455-458`).
            sc_arc.set_assoc(1, pc);
        }
    }
}

fn find_typed_face(fp: &FinderProcess, shape: &TopoShape) -> Option<StepGeomItem> {
    let binder = result_from_shape(fp, shape)?;
    let mut cur = Some(binder);
    while let Some(b) = cur {
        if let Some(simple) = b
            .as_any()
            .downcast_ref::<crate::transfer::binder::SimpleBinderOfTransient>()
        {
            if let Some(res) = simple.result() {
                if let Some(item) = res.downcast_ref::<StepGeomItem>() {
                    if item.type_name == "ADVANCED_FACE" {
                        return Some(item.clone());
                    }
                }
            }
        }
        cur = b.next_result();
    }
    None
}
