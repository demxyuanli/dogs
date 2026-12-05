//! `TopoDSToStep_MakeFacetedBrepAndBrepWithVoids`
//! (`TopoDSToStep_MakeFacetedBrepAndBrepWithVoids.cxx`).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::brep_class3d::outer_shell;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{is_same, shapes_of};

use occt_core::message::{ProgressRange, ProgressScope};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::add_result::add_tool_map;
use super::builder::Builder;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeFacetedBrepAndBrepWithVoids`.
pub struct MakeFacetedBrepAndBrepWithVoids {
    root: TopoDsToStepRoot,
    value: Option<Arc<StepGeomItem>>,
    tessellated: Option<Arc<StepGeomItem>>,
}

impl MakeFacetedBrepAndBrepWithVoids {
    /// `cxx:52-193`.
    pub fn from_solid(
        a_solid: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        // `cxx:70`: `aOutShell = BRepClass3d::OuterShell(aSolid)`.
        let Some(out_shell) = outer_shell(a_solid) else {
            if let Some(b) = result_from_shape(fp, a_solid) {
                b.add_warning(" Solid contains no Shell to be mapped to FacetedBrepAndBrepWithVoids");
            }
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        };

        let shells = shapes_of(a_solid, ShapeType::Shell);
        // `cxx:86`: `Message_ProgressScope aPS(theProgress, nullptr, nbshapes)`.
        let a_ps = ProgressScope::new(the_progress, None, shells.len() as f64, false);

        let mut outer: Option<Arc<StepGeomItem>> = None;
        let mut voids: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut tess_shells: Vec<Arc<StepGeomItem>> = Vec::new();

        // `cxx:87`: `It.More() && aPS.More()`.
        for shell in &shells {
            if !a_ps.more() {
                break;
            }
            // `cxx:91`: `Message_ProgressRange aRange = aPS.Next()`.
            let a_range = a_ps.next_step();
            if !shell.is_closed() {
                // `cxx:125-131`: non-closed shell is a failure for this maker.
                if let Some(b) = result_from_shape(fp, shell) {
                    b.add_warning(
                        " Shell from Solid not closed; not mapped to FacetedBrepAndBrepWithVoids",
                    );
                }
                continue;
            }
            // `cxx:96-97`: `aTool.Init(aMap, false, ...)` then
            // `StepB.Init(CurrentShell, aTool, FP, false, theLocalFactors, aRange)` -
            // tessellation is always off for this maker.
            let mut tool = Tool::new(false, write_surface_curve_mode);
            let mut step_b = Builder::new();
            step_b.init_with_progress(shell, &mut tool, fp, 0, factors, 0, &a_range);
            // `cxx:98`: `TopoDSToStep::AddResult(FP, aTool)`.
            add_tool_map(fp, &tool);
            if !step_b.is_done() {
                if let Some(b) = result_from_shape(fp, shell) {
                    b.add_warning(
                        " Shell from Solid not mapped to FacetedBrepAndBrepWithVoids",
                    );
                }
                continue;
            }
            let Some(val) = step_b.value() else {
                continue;
            };
            let closed = if val.type_name == "CLOSED_SHELL" {
                val
            } else {
                let mut c = StepGeomItem::new("CLOSED_SHELL");
                for r in &val.refs {
                    c.push_ref(r.clone());
                }
                Arc::new(c)
            };
            // `cxx:103-110`: the outer shell is the one `OuterShell` returned.
            if is_same(&out_shell, shell) {
                outer = Some(closed);
            } else {
                voids.push(closed);
            }
            // `cxx:111-115`: every tessellated shell of the solid is collected.
            if let Some(t) = step_b.tessellated_value() {
                tess_shells.push(t);
            }
        }

        // `cxx:135-138`: `if (!aPS.More()) return;`.
        if !a_ps.more() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        }

        let Some(outer) = outer else {
            // `cxx:186-191`: no void list is built without an outer shell.
            if let Some(b) = result_from_shape(fp, a_solid) {
                b.add_warning(" Solid contains no Shell to be mapped to FacetedBrepAndBrepWithVoids");
            }
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        };

        // `cxx:139-151`: `OrientedClosedShell(..., true)` per void.
        let mut item = StepGeomItem::new("FACETED_BREP_AND_BREP_WITH_VOIDS");
        item.push_ref(outer);
        for closed in voids {
            let mut ocs = StepGeomItem::new("ORIENTED_CLOSED_SHELL");
            ocs.push_ref(closed);
            // `cxx:147`: `aOCShell->Init(aName, S.Value(i), true)`.
            ocs.reals.push(1.0);
            item.push_ref(Arc::new(ocs));
        }
        let item = Arc::new(item);

        // `cxx:152-183`: TessellatedSolid over the concatenated shell items when
        // any tessellated shell was produced.
        let tessellated = if tess_shells.is_empty() {
            None
        } else {
            let mut solid_tess = StepGeomItem::new("TESSELLATED_SOLID");
            for t in &tess_shells {
                for r in &t.refs {
                    solid_tess.push_ref(r.clone());
                }
            }
            // `cxx:179-180`: has geom link + the FacetedBrepAndBrepWithVoids.
            solid_tess.push_ref(item.clone());
            solid_tess.reals.push(1.0);
            Some(Arc::new(solid_tess))
        };

        // `cxx:182-184`: `done = true` and the item is returned; the binding is
        // the actor's job (`ActorWrite.cxx:1287-1294`), so no `AddResult` here.
        Self {
            root: TopoDsToStepRoot {
                done: true,
                toler: 0.0,
            },
            value: Some(item),
            tessellated,
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.value.clone()
    }

    pub fn tessellated_value(&self) -> Option<Arc<StepGeomItem>> {
        self.tessellated.clone()
    }
}
