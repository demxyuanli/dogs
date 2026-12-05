//! `TopoDSToStep_MakeBrepWithVoids` (`TopoDSToStep_MakeBrepWithVoids.cxx`).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::brep_class3d::outer_shell;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::{is_same, shapes_of};

use occt_core::message::{ProgressRange, ProgressScope};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;

use super::add_result::add_tool_map;
use super::builder::Builder;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeBrepWithVoids`.
pub struct MakeBrepWithVoids {
    root: TopoDsToStepRoot,
    value: Option<Arc<StepGeomItem>>,
    tessellated: Option<Arc<StepGeomItem>>,
}

impl MakeBrepWithVoids {
    /// `cxx:59-212`: OuterShell, reverse voids, CLOSED_SHELL + ORIENTED_CLOSED_SHELL(.F.).
    pub fn from_solid(
        a_solid: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tessellated: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        let shells = shapes_of(a_solid, ShapeType::Shell);
        if shells.is_empty() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        }

        // `cxx:82-84`: `BRepClass3d::OuterShell`; fall back to first shell.
        let out_shell = outer_shell(a_solid).or_else(|| shells.first().cloned());

        // `cxx:100`: `Message_ProgressScope aPS(theProgress, nullptr, nbshapes)`.
        let a_ps = ProgressScope::new(the_progress, None, shells.len() as f64, false);

        let mut outer: Option<Arc<StepGeomItem>> = None;
        let mut void_shells: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut tess: Option<Arc<StepGeomItem>> = None;

        // `cxx:101`: `It.More() && aPS.More()`.
        for shell in &shells {
            if !a_ps.more() {
                break;
            }
            // `cxx:114`: `StepB.Init(..., aPS.Next())`.
            let a_range = a_ps.next_step();
            let mut current = shell.clone();
            // `cxx:106-110`: voids are reversed before Builder (`:e0`).
            let is_outer = out_shell
                .as_ref()
                .is_some_and(|o| is_same(o, shell));
            if !is_outer {
                current.reverse();
            }

            // `cxx:113`: `aTool.Init(aMap, false, WriteSurfaceCurMode)` before
            // every shell, with `aMap` never filled - `AddResult(FP, aTool)`
            // (`TopoDSToStep.cxx:167-178`) only reads `Tool.Map()`. Each shell
            // therefore starts from an empty map, so an edge shared by the
            // outer shell and a void is written once per shell instead of being
            // reused across them.
            let mut tool = Tool::new(false, write_surface_curve_mode);
            let mut step_b = Builder::new();
            step_b.init_with_progress(
                &current,
                &mut tool,
                fp,
                write_tessellated,
                factors,
                0,
                &a_range,
            );
            // `cxx:114`: `TopoDSToStep::AddResult(FP, aTool)` per shell.
            add_tool_map(fp, &tool);
            if !step_b.is_done() {
                continue;
            }
            let Some(val) = step_b.value() else {
                continue;
            };
            // `cxx:118-132`: force OPEN → CLOSED.
            let closed = if val.type_name == "CLOSED_SHELL" {
                val
            } else {
                let mut c = StepGeomItem::new("CLOSED_SHELL");
                for r in &val.refs {
                    c.push_ref(r.clone());
                }
                Arc::new(c)
            };
            if is_outer {
                outer = Some(closed);
            } else {
                void_shells.push(closed);
            }
            if tess.is_none() {
                tess = step_b.tessellated_value();
            }
        }

        let Some(outer) = outer else {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: tess,
            };
        };

        // `cxx:190-209`: when there is at least one void, wrap each as
        // `OrientedClosedShell(..., false)`. Explicit `BrepWithVoids` mode on a
        // single-shell solid still emits `BREP_WITH_VOIDS` with an empty void
        // list (port R3 / WriteCtx ManifoldSolidBrep multi-shell gate).
        let mut bwv = StepGeomItem::new("BREP_WITH_VOIDS");
        bwv.push_ref(outer);
        for closed in void_shells {
            let mut ocs = StepGeomItem::new("ORIENTED_CLOSED_SHELL");
            ocs.push_ref(closed);
            // `cxx:202-203`: orientation false.
            ocs.reals.push(0.0);
            bwv.push_ref(Arc::new(ocs));
        }
        Self {
            root: TopoDsToStepRoot {
                done: true,
                toler: 0.0,
            },
            value: Some(Arc::new(bwv)),
            tessellated: tess,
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
