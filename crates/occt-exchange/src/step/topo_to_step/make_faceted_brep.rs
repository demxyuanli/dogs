//! `TopoDSToStep_MakeFacetedBrep` (`TopoDSToStep_MakeFacetedBrep.cxx`).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::shapes_of;

use occt_core::message::ProgressRange;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;

use super::add_result::add_tool_map;
use super::builder::Builder;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeFacetedBrep`.
pub struct MakeFacetedBrep {
    root: TopoDsToStepRoot,
    value: Option<Arc<StepGeomItem>>,
    tessellated: Option<Arc<StepGeomItem>>,
}

impl MakeFacetedBrep {
    pub fn from_solid(
        a_solid: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tessellated: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        let shells = shapes_of(a_solid, ShapeType::Shell);
        let Some(outer) = shells
            .iter()
            .find(|s| s.is_closed())
            .cloned()
            .or_else(|| shells.first().cloned())
        else {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        };
        let mut tool = Tool::new(true, write_surface_curve_mode);
        let mut step_b = Builder::new();
        // `cxx:116-122` (Solid ctor) / `cxx:56-60` (Shell ctor): `StepB(..., theProgress)`
        // then `if (theProgress.UserBreak()) return;`.
        step_b.init_with_progress(
            &outer,
            &mut tool,
            fp,
            write_tessellated,
            factors,
            0,
            the_progress,
        );
        if the_progress.user_break() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: step_b.tessellated_value(),
            };
        }
        add_tool_map(fp, &tool);
        if !step_b.is_done() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: step_b.tessellated_value(),
            };
        }
        let tess = step_b.tessellated_value();
        let Some(shell) = step_b.value() else {
            return Self {
                root: TopoDsToStepRoot {
                    done: tess.is_some(),
                    toler: 0.0,
                },
                value: None,
                tessellated: tess,
            };
        };
        let closed = if shell.type_name == "CLOSED_SHELL" {
            shell
        } else {
            let mut c = StepGeomItem::new("CLOSED_SHELL");
            for r in &shell.refs {
                c.push_ref(r.clone());
            }
            Arc::new(c)
        };
        let mut fb = StepGeomItem::new("FACETED_BREP");
        fb.push_ref(closed);
        Self {
            root: TopoDsToStepRoot {
                done: true,
                toler: 0.0,
            },
            value: Some(Arc::new(fb)),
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
