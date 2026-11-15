//! `TopoDSToStep_MakeGeometricCurveSet` (`TopoDSToStep_MakeGeometricCurveSet.cxx`).

use std::sync::Arc;

use occt_topo::shape::TopoShape;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;

use super::add_result::add_tool_map;
use super::root::TopoDsToStepRoot;
use super::tool::Tool;
use super::wireframe_builder::WireframeBuilder;

/// `TopoDSToStep_MakeGeometricCurveSet`.
pub struct MakeGeometricCurveSet {
    root: TopoDsToStepRoot,
    value: Option<Arc<StepGeomItem>>,
}

impl MakeGeometricCurveSet {
    pub fn from_shape(
        a_shape: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_nonmanifold: i32,
    ) -> Self {
        let mut tool = Tool::new(false, write_surface_curve_mode);
        let wiref = WireframeBuilder::from_shape(a_shape, &mut tool, fp, factors, write_nonmanifold);
        add_tool_map(fp, &tool);

        if !wiref.is_done() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
            };
        }
        let items = wiref.value();
        if items.is_empty() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
            };
        }
        let mut gcs = StepGeomItem::new("GEOMETRIC_CURVE_SET");
        for it in items {
            gcs.push_ref(it);
        }
        Self {
            root: TopoDsToStepRoot {
                done: true,
                toler: 0.0,
            },
            value: Some(Arc::new(gcs)),
        }
    }

    pub fn is_done(&self) -> bool {
        self.root.is_done()
    }

    pub fn value(&self) -> Option<Arc<StepGeomItem>> {
        self.value.clone()
    }
}
