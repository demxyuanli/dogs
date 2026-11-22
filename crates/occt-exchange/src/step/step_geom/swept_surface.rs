//! `StepGeom_SurfaceOfLinearExtrusion` / `SurfaceOfRevolution`
//! (`StepGeom_SurfaceOfLinearExtrusion.cxx`, `StepGeom_SurfaceOfRevolution.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_ref, parse_str, Record};

use super::{Axis1Placement, StepGeomHandle, Vector};

/// `StepGeom_SurfaceOfLinearExtrusion`.
#[derive(Debug, Clone)]
pub struct SurfaceOfLinearExtrusion {
    pub entity_id: usize,
    pub name: String,
    pub swept_curve: Arc<StepGeomHandle>,
    pub extrusion_axis: Arc<Vector>,
}

impl SurfaceOfLinearExtrusion {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("SURFACE_OF_LINEAR_EXTRUSION") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let curve_ref = parse_ref(rec.args.get(1)?)?;
        let axis_ref = parse_ref(rec.args.get(2)?)?;
        let swept_curve = typed.get(&curve_ref)?.clone();
        let extrusion_axis = typed.get(&axis_ref)?.as_vector()?.clone();
        Some(Self {
            entity_id,
            name,
            swept_curve,
            extrusion_axis,
        })
    }
}

/// `StepGeom_SurfaceOfRevolution`.
#[derive(Debug, Clone)]
pub struct SurfaceOfRevolution {
    pub entity_id: usize,
    pub name: String,
    pub swept_curve: Arc<StepGeomHandle>,
    pub axis_position: Arc<Axis1Placement>,
}

impl SurfaceOfRevolution {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("SURFACE_OF_REVOLUTION") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        // `RWStepGeom_RWSurfaceOfRevolution.cxx:44-68`: attr2=swept_curve,
        // attr3=axis_position.
        let curve_ref = parse_ref(rec.args.get(1)?)?;
        let axis_ref = parse_ref(rec.args.get(2)?)?;
        let axis_position = typed.get(&axis_ref)?.as_axis1_placement()?.clone();
        let swept_curve = typed.get(&curve_ref)?.clone();
        Some(Self {
            entity_id,
            name,
            swept_curve,
            axis_position,
        })
    }
}
