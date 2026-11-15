//! `TopoDSToStep_MakeStepFace` (`TopoDSToStep_MakeStepFace.cxx`).

use std::sync::Arc;

use occt_topo::abs::{Orientation, ShapeType};
use occt_topo::brep_tool::BRepTool;
use occt_topo::shape::{Face, TopoShape, Wire};
use occt_topo::topo_tools::{is_same, wires_of_face};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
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
        a_tool.set_surface_reversed(false);

        // GeomToStep_MakeSurface residual — emit typed surface draft.
        let surface_item = emit_surface(surf.as_ref());

        let mut bounds: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut mk_wire = MakeStepWire::new();
        let outer = wires.first().cloned();
        for (i, w) in wires.iter().enumerate() {
            mk_wire.init(w, a_tool, fp, factors, write_nonmanifold);
            if !mk_wire.is_done() {
                continue;
            }
            let Some(loop_item) = mk_wire.value() else {
                continue;
            };
            let is_outer = i == 0
                || outer
                    .as_ref()
                    .map(|o| is_same(&o.0, &w.0))
                    .unwrap_or(false);
            let mut fb = StepGeomItem::new(if is_outer {
                "FACE_OUTER_BOUND"
            } else {
                "FACE_BOUND"
            });
            fb.push_ref(loop_item);
            fb.reals.push(1.0); // orientation
            bounds.push(Arc::new(fb));
        }

        if bounds.is_empty() {
            self.error = MakeFaceError::NoWireMapped;
            self.root.done = false;
            return;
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

fn emit_surface(surf: &dyn occt_geom::Surface) -> Arc<StepGeomItem> {
    if surf.gp_pln().is_some() {
        return Arc::new(StepGeomItem::new("PLANE"));
    }
    if surf.gp_cylinder().is_some() {
        return Arc::new(StepGeomItem::new("CYLINDRICAL_SURFACE"));
    }
    if surf.gp_cone().is_some() {
        return Arc::new(StepGeomItem::new("CONICAL_SURFACE"));
    }
    if surf.gp_sphere().is_some() {
        return Arc::new(StepGeomItem::new("SPHERICAL_SURFACE"));
    }
    if surf.gp_torus().is_some() {
        return Arc::new(StepGeomItem::new("TOROIDAL_SURFACE"));
    }
    if surf.is_bspline_surface() {
        return Arc::new(StepGeomItem::new("B_SPLINE_SURFACE_WITH_KNOTS"));
    }
    Arc::new(StepGeomItem::new("SURFACE"))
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
