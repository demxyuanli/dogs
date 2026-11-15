//! `StepGeom_SurfaceCurve` / `SeamCurve` (`StepGeom_SurfaceCurve.cxx`).

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_ref, parse_ref_list, parse_str, Record};

use super::StepGeomHandle;

/// `StepGeom_SurfaceCurve` (also SEAM_CURVE).
#[derive(Debug, Clone)]
pub struct SurfaceCurve {
    pub entity_id: usize,
    pub name: String,
    pub curve_3d: Arc<StepGeomHandle>,
    /// Associated geometry refs (pcurves / surfaces); GeometricSet ignores them.
    pub associated_geometry: Vec<usize>,
}

impl SurfaceCurve {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        let ty = rec.type_name.to_ascii_uppercase();
        if ty != "SURFACE_CURVE" && ty != "SEAM_CURVE" {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let c3d_ref = parse_ref(rec.args.get(1)?)?;
        let curve_3d = typed.get(&c3d_ref)?.clone();
        let associated_geometry = rec
            .args
            .get(2)
            .map(|s| parse_ref_list(s))
            .unwrap_or_default();
        Some(Self {
            entity_id,
            name,
            curve_3d,
            associated_geometry,
        })
    }
}
