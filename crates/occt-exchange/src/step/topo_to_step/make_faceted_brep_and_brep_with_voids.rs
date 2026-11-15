//! `TopoDSToStep_MakeFacetedBrepAndBrepWithVoids`
//! (`TopoDSToStep_MakeFacetedBrepAndBrepWithVoids.cxx`).

use std::sync::Arc;

use occt_topo::shape::TopoShape;

use crate::step::control::actor_write::helpers::StepGeomItem;
use crate::step::control::write_params::StepDataFactors;
use crate::transfer::process::FinderProcess;

use super::make_brep_with_voids::MakeBrepWithVoids;
use super::root::TopoDsToStepRoot;

/// `TopoDSToStep_MakeFacetedBrepAndBrepWithVoids`.
pub struct MakeFacetedBrepAndBrepWithVoids {
    root: TopoDsToStepRoot,
    value: Option<Arc<StepGeomItem>>,
    tessellated: Option<Arc<StepGeomItem>>,
}

impl MakeFacetedBrepAndBrepWithVoids {
    pub fn from_solid(
        a_solid: &TopoShape,
        fp: &FinderProcess,
        factors: &StepDataFactors,
        write_surface_curve_mode: i32,
        write_tessellated: i32,
    ) -> Self {
        // Build via BrepWithVoids path then retag as faceted complex type.
        let bwv = MakeBrepWithVoids::from_solid(
            a_solid,
            fp,
            factors,
            write_surface_curve_mode,
            write_tessellated,
        );
        if !bwv.is_done() {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: bwv.tessellated_value(),
            };
        }
        let Some(src) = bwv.value() else {
            return Self {
                root: TopoDsToStepRoot::new(),
                value: None,
                tessellated: bwv.tessellated_value(),
            };
        };
        let mut item = StepGeomItem::new("FACETED_BREP_AND_BREP_WITH_VOIDS");
        for r in &src.refs {
            item.push_ref(r.clone());
        }
        Self {
            root: TopoDsToStepRoot {
                done: true,
                toler: 0.0,
            },
            value: Some(Arc::new(item)),
            tessellated: bwv.tessellated_value(),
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
