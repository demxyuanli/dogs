//! `TopoDSToStep_MakeManifoldSolidBrep` (`TopoDSToStep_MakeManifoldSolidBrep.cxx`).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::shape::{Shell, TopoShape};
use occt_topo::topo_tools::shapes_of;

use occt_core::message::ProgressRange;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::add_result::add_tool_map;
use super::builder::Builder;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;

/// `TopoDSToStep_MakeManifoldSolidBrep`.
pub struct MakeManifoldSolidBrep {
    root: TopoDsToStepRoot,
    value: Option<Arc<StepGeomItem>>,
    tessellated: Option<Arc<StepGeomItem>>,
}

impl MakeManifoldSolidBrep {
    /// From shell (`cxx:93-112`).
    pub fn from_shell(
        a_shell: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tessellated: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        let (msb, tess) = make_manifold_solid_brep(
            a_shell,
            fp,
            factors,
            write_surface_curve_mode,
            write_tessellated,
            the_progress,
        );
        let done = msb.is_some() || tess.is_some();
        // `cxx:107`: `if (!done && !theProgress.UserBreak())`.
        if !done && !the_progress.user_break() {
            if let Some(b) = result_from_shape(fp, a_shell) {
                b.add_warning(" Closed Shell not mapped to ManifoldSolidBrep");
            }
        }
        Self {
            root: TopoDsToStepRoot { done, toler: 0.0 },
            value: msb,
            tessellated: tess,
        }
    }

    /// From solid (`cxx:119-165`) — outer shell via first closed shell / first shell.
    pub fn from_solid(
        a_solid: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tessellated: i32,
        the_progress: &ProgressRange,
    ) -> Self {
        let shells = shapes_of(a_solid, ShapeType::Shell);
        // `BRepClass3d::OuterShell` residual: prefer a closed shell.
        let outer = shells
            .iter()
            .find(|s| s.is_closed())
            .cloned()
            .or_else(|| shells.first().cloned());
        let Some(outer) = outer else {
            if let Some(b) = result_from_shape(fp, a_solid) {
                b.add_warning(" Outer Shell is null; not mapped to ManifoldSolidBrep ");
            }
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        };
        let (msb, tess) = make_manifold_solid_brep(
            &outer,
            fp,
            factors,
            write_surface_curve_mode,
            write_tessellated,
            the_progress,
        );
        let done = msb.is_some() || tess.is_some();
        // `cxx:153`: `if (!done && !theProgress.UserBreak())`.
        if !done && !the_progress.user_break() {
            if let Some(b) = result_from_shape(fp, &outer) {
                b.add_warning(" Outer Shell of Solid not mapped to ManifoldSolidBrep");
            }
        }
        // TessellatedSolid wrap residual when tess shell present (`cxx:134-151`).
        let tessellated = tess.map(|t| {
            if t.type_name == "TESSELLATED_SHELL" {
                let mut solid_tess = StepGeomItem::new("TESSELLATED_SOLID");
                for r in &t.refs {
                    solid_tess.push_ref(r.clone());
                }
                if let Some(ref m) = msb {
                    solid_tess.push_ref(m.clone());
                    solid_tess.reals.push(1.0); // has geom link
                } else {
                    solid_tess.reals.push(0.0);
                }
                Arc::new(solid_tess)
            } else {
                t
            }
        });
        Self {
            root: TopoDsToStepRoot { done, toler: 0.0 },
            value: msb,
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

fn make_manifold_solid_brep(
    a_shell: &TopoShape,
    fp: &FinderProcess,
    factors: &StepDataFactors,
    write_surface_curve_mode: i32,
    write_tessellated: i32,
    the_progress: &ProgressRange,
) -> (Option<Arc<StepGeomItem>>, Option<Arc<StepGeomItem>>) {
    let mut tool = Tool::new(false, write_surface_curve_mode);
    let mut step_b = Builder::new();
    // `cxx:54`: `TopoDSToStep_Builder StepB(..., theLocalFactors, theProgress)`.
    step_b.init_with_progress(
        a_shell,
        &mut tool,
        fp,
        write_tessellated,
        factors,
        0,
        the_progress,
    );
    add_tool_map(fp, &tool);
    // `cxx:55`: `if (theProgress.UserBreak()) return ...;`.
    if the_progress.user_break() {
        return (None, step_b.tessellated_value());
    }

    if !step_b.is_done() {
        return (None, step_b.tessellated_value());
    }
    let tess = step_b.tessellated_value();
    let Some(val) = step_b.value() else {
        return (None, tess);
    };

    // Force OPEN to CLOSED when needed (`cxx:68-79`).
    let c_shell = if val.type_name == "CLOSED_SHELL" {
        val
    } else if val.type_name == "OPEN_SHELL" {
        let mut closed = StepGeomItem::new("CLOSED_SHELL");
        for r in &val.refs {
            closed.push_ref(r.clone());
        }
        Arc::new(closed)
    } else {
        return (None, tess);
    };

    let mut msb = StepGeomItem::new("MANIFOLD_SOLID_BREP");
    msb.push_ref(c_shell);
    let _ = Shell::wrap;
    (Some(Arc::new(msb)), tess)
}
