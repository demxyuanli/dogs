//! `TopoDSToStep_MakeBrepWithVoids` (`TopoDSToStep_MakeBrepWithVoids.cxx`).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::shapes_of;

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
    pub fn from_solid(
        a_solid: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tessellated: i32,
    ) -> Self {
        let shells = shapes_of(a_solid, ShapeType::Shell);
        if shells.is_empty() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: None,
            };
        }

        let mut tool = Tool::new(false, write_surface_curve_mode);
        let mut outer: Option<Arc<StepGeomItem>> = None;
        let mut voids: Vec<Arc<StepGeomItem>> = Vec::new();
        let mut tess: Option<Arc<StepGeomItem>> = None;

        for (i, shell) in shells.iter().enumerate() {
            let mut step_b = Builder::new();
            step_b.init(shell, &mut tool, fp, write_tessellated, factors, 0);
            if !step_b.is_done() {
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
            if i == 0 || shell.is_closed() && outer.is_none() {
                if outer.is_none() {
                    outer = Some(closed);
                } else {
                    voids.push(closed);
                }
            } else {
                voids.push(closed);
            }
            if tess.is_none() {
                tess = step_b.tessellated_value();
            }
        }
        add_tool_map(fp, &tool);

        let Some(outer) = outer else {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: tess,
            };
        };

        let mut bwv = StepGeomItem::new("BREP_WITH_VOIDS");
        bwv.push_ref(outer);
        for v in voids {
            bwv.push_ref(v);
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
