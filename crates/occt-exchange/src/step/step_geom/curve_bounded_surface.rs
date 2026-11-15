//! `StepGeom_CurveBoundedSurface` / `RectangularCompositeSurface` decode
//! (`StepGeom_CurveBoundedSurface.cxx`, `StepGeom_RectangularCompositeSurface.cxx`).
//!
//! GeometricSet uses dedicated translators; typed payloads hold the nested
//! surface / patch refs for those arms.

use std::collections::HashMap;
use std::sync::Arc;

use crate::step::transfer::{parse_logical, parse_ref, parse_ref_list, parse_str, Record};
use crate::step::{parse_nested_ref_list};

use super::StepGeomHandle;

/// `StepGeom_CurveBoundedSurface`.
#[derive(Debug, Clone)]
pub struct CurveBoundedSurface {
    pub entity_id: usize,
    pub name: String,
    pub basis_surface: Arc<StepGeomHandle>,
    pub boundaries: Vec<usize>,
    pub implicit_outer: bool,
}

impl CurveBoundedSurface {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
    ) -> Option<Self> {
        if !rec.type_name.eq_ignore_ascii_case("CURVE_BOUNDED_SURFACE") {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let basis_ref = parse_ref(rec.args.get(1)?)?;
        let basis_surface = typed.get(&basis_ref)?.clone();
        let boundaries = rec
            .args
            .get(2)
            .map(|s| parse_ref_list(s))
            .unwrap_or_default();
        let implicit_outer = parse_logical(rec.args.get(3).map(String::as_str), true);
        Some(Self {
            entity_id,
            name,
            basis_surface,
            boundaries,
            implicit_outer,
        })
    }
}

/// One rectangular patch parent surface ref.
#[derive(Debug, Clone)]
pub struct SurfacePatch {
    pub parent_surface: Arc<StepGeomHandle>,
}

/// `StepGeom_RectangularCompositeSurface`.
#[derive(Debug, Clone)]
pub struct RectangularCompositeSurface {
    pub entity_id: usize,
    pub name: String,
    /// Row-major segments[i][j] parent surfaces.
    pub segments: Vec<Vec<SurfacePatch>>,
}

impl RectangularCompositeSurface {
    pub fn from_record(
        entity_id: usize,
        rec: &Record,
        typed: &HashMap<usize, Arc<StepGeomHandle>>,
        records: &HashMap<usize, Record>,
    ) -> Option<Self> {
        if !rec
            .type_name
            .eq_ignore_ascii_case("RECTANGULAR_COMPOSITE_SURFACE")
        {
            return None;
        }
        let name = rec.args.first().map(|s| parse_str(s)).unwrap_or_default();
        let grid = parse_nested_ref_list(rec.args.get(1).map(|s| s.as_str()).unwrap_or("()"));
        let mut segments = Vec::new();
        for row in grid {
            let mut out_row = Vec::new();
            for patch_id in row {
                let Some(patch_rec) = records.get(&patch_id) else {
                    continue;
                };
                // SURFACE_PATCH(parent_surface, u_sense, v_sense, ...)
                let parent_ref = parse_ref(patch_rec.args.first()?)
                    .or_else(|| parse_ref(patch_rec.args.get(1)?))?;
                let parent_surface = typed.get(&parent_ref)?.clone();
                out_row.push(SurfacePatch { parent_surface });
            }
            segments.push(out_row);
        }
        Some(Self {
            entity_id,
            name,
            segments,
        })
    }

    pub fn nb_segments_i(&self) -> usize {
        self.segments.len()
    }

    pub fn nb_segments_j(&self) -> usize {
        self.segments.first().map(|r| r.len()).unwrap_or(0)
    }
}
