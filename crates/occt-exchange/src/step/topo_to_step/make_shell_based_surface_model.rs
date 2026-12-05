//! `TopoDSToStep_MakeShellBasedSurfaceModel`
//! (`TopoDSToStep_MakeShellBasedSurfaceModel.cxx`).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::shapes_of;

use occt_core::message::{ProgressRange, ProgressScope};

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::add_result::{add_result, add_tool_map};
use super::builder::Builder;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeShellBasedSurfaceModel`.
pub struct MakeShellBasedSurfaceModel {
    root: TopoDsToStepRoot,
    value: Option<Arc<StepGeomItem>>,
    tessellated: Option<Arc<StepGeomItem>>,
}

impl MakeShellBasedSurfaceModel {
    pub fn from_shape(
        a_shape: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tessellated: i32,
        write_schema: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        let mut write_tess = write_tessellated;
        if write_schema != 5 {
            write_tess = 0;
            if write_tessellated != 0 {
                if let Some(b) = result_from_shape(fp, a_shape) {
                    b.add_warning(" Tessellation can not be exported into not AP242");
                }
            }
        }

        match a_shape.shape_type() {
            ShapeType::Face => Self::from_face(
                a_shape,
                fp,
                factors,
                write_surface_curve_mode,
                write_tess,
                the_progress,
            ),
            ShapeType::Shell => Self::from_shell(
                a_shape,
                fp,
                factors,
                write_surface_curve_mode,
                write_tess,
                the_progress,
            ),
            ShapeType::Solid => Self::from_solid(
                a_shape,
                fp,
                factors,
                write_surface_curve_mode,
                write_tess,
                the_progress,
            ),
            _ => Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            },
        }
    }

    fn from_face(
        a_face: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tess: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        let mut tool = Tool::new(false, write_surface_curve_mode);
        let mut step_b = Builder::new();
        // `cxx:75-76`: `StepB(aFace, ..., theProgress)` then `if (theProgress.UserBreak()) return;`.
        step_b.init_with_progress(a_face, &mut tool, fp, write_tess, factors, 0, the_progress);
        if the_progress.user_break() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: step_b.tessellated_value(),
            };
        }
        add_tool_map(fp, &tool);
        if !step_b.is_done() {
            if let Some(b) = result_from_shape(fp, a_face) {
                b.add_warning(" Single Face not mapped to ShellBasedSurfaceModel");
            }
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: step_b.tessellated_value(),
            };
        }
        let tess = step_b.tessellated_value();
        let Some(fs) = step_b.value() else {
            return Self {
                root: TopoDsToStepRoot {
                    done: tess.is_some(),
                    toler: 0.0,
                },
                value: None,
                tessellated: tess,
            };
        };
        let mut open = StepGeomItem::new("OPEN_SHELL");
        open.push_ref(fs);
        let mut sbsm = StepGeomItem::new("SHELL_BASED_SURFACE_MODEL");
        sbsm.push_ref(Arc::new(open));
        Self {
            root: TopoDsToStepRoot {
                done: true,
                toler: 0.0,
            },
            value: Some(Arc::new(sbsm)),
            tessellated: tess,
        }
    }

    fn from_shell(
        a_shell: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tess: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        let mut tool = Tool::new(false, write_surface_curve_mode);
        let mut step_b = Builder::new();
        // `cxx:140-141`: `StepB(aShell, ..., theProgress)` then `UserBreak` return.
        step_b.init_with_progress(a_shell, &mut tool, fp, write_tess, factors, 0, the_progress);
        if the_progress.user_break() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: step_b.tessellated_value(),
            };
        }
        if !step_b.is_done() {
            add_tool_map(fp, &tool);
            if let Some(b) = result_from_shape(fp, a_shell) {
                b.add_warning(" Shell not mapped to ShellBasedSurfaceModel");
            }
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: step_b.tessellated_value(),
            };
        }
        let tess = step_b.tessellated_value();
        let sbsm = step_b.value().map(|shell_item| {
            let mut sbsm = StepGeomItem::new("SHELL_BASED_SURFACE_MODEL");
            sbsm.push_ref(shell_item);
            let item = Arc::new(sbsm);
            add_result(fp, a_shell, item.clone());
            item
        });
        add_tool_map(fp, &tool);
        Self {
            root: TopoDsToStepRoot {
                done: sbsm.is_some() || tess.is_some(),
                toler: 0.0,
            },
            value: sbsm,
            tessellated: tess,
        }
    }

    fn from_solid(
        a_solid: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tess: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        let shells = shapes_of(a_solid, ShapeType::Shell);
        // `cxx:220`: `Message_ProgressScope aPS(theProgress, nullptr, nbshapes)`.
        let a_ps = ProgressScope::new(the_progress, None, shells.len() as f64, false);
        let mut tool = Tool::new(false, write_surface_curve_mode);
        let mut boundary: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut tess_items: Vec<Arc<StepGeomItem>> = Vec::new();
        // `cxx:221`: `It.More() && aPS.More()`.
        for shell in &shells {
            if !a_ps.more() {
                break;
            }
            // `cxx:228`: `StepB(aShell, ..., aPS.Next())`.
            let a_range = a_ps.next_step();
            let mut step_b = Builder::new();
            step_b.init_with_progress(shell, &mut tool, fp, write_tess, factors, 0, &a_range);
            if let Some(v) = step_b.value() {
                boundary.push(v);
            }
            if let Some(t) = step_b.tessellated_value() {
                tess_items.push(t);
            }
        }
        add_tool_map(fp, &tool);
        // `cxx:250-253`: `if (!aPS.More()) return;` — user break drops the result.
        if !a_ps.more() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        }
        if boundary.is_empty() && tess_items.is_empty() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        }
        let mut sbsm = StepGeomItem::new("SHELL_BASED_SURFACE_MODEL");
        for b in boundary {
            sbsm.push_ref(b);
        }
        let tess = if tess_items.len() == 1 {
            tess_items.pop()
        } else if !tess_items.is_empty() {
            let mut set = StepGeomItem::new("TESSELLATED_GEOMETRIC_SET");
            for t in tess_items {
                set.push_ref(t);
            }
            Some(Arc::new(set))
        } else {
            None
        };
        Self {
            root: TopoDsToStepRoot {
                done: true,
                toler: 0.0,
            },
            value: Some(Arc::new(sbsm)),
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
