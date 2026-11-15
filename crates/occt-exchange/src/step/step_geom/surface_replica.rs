//! `StepGeom_SurfaceReplica` (`StepGeom_SurfaceReplica.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_ref, parse_str, Record};

use super::{CartesianTransformationOperator3d, StepGeomHandle};

/// `StepGeom_SurfaceReplica`.
#[derive(Debug, Clone)]
pub struct SurfaceReplica {
    pub entity_id: usize,
    pub name: String,
    pub parent_surface: Arc<StepGeomHandle>,
    pub transformation: Arc<CartesianTransformationOperator3d>,
}

impl SurfaceReplica {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("SURFACE_REPLICA") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let parent_ref = parse_ref(rec.args.get(1)?)?;
        let trsf_ref = parse_ref(rec.args.get(2)?)?;
        let parent_surface = typed.get(&parent_ref)?.clone();
        let transformation = typed
            .get(&trsf_ref)?
            .as_cartesian_transformation_operator3d()?
            .clone();
        Some(Self {
            entity_id,
            name,
            parent_surface,
            transformation,
        })
    }
}
