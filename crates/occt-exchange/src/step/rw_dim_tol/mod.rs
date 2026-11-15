//! `RWStepDimTol_*` WriteStep (+ ShapeAspect / GISU RW) for Part A thin entities.
//!
//! ReadStep lives on Part A `from_record` / [`GdtEntityIndex`]. This module
//! supplies the matching WriteStep bodies and a small dispatch helper so GDT
//! writer / Shareds code can round-trip without owning entity structs.

mod helpers;
mod write_aspect;
mod write_datum;
mod write_geom_tol;
mod write_zone;

use crate::step::dim_tol::GdtEntityIndex;

pub use write_aspect::*;
pub use write_datum::*;
pub use write_geom_tol::*;
pub use write_zone::*;

/// Write STEP body for an entity id known to [`GdtEntityIndex`].
///
/// Returns `None` when the id is absent or the kind is not yet covered.
pub fn write_entity_from_index(idx: &GdtEntityIndex, id: usize) -> Option<String> {
    if let Some(e) = idx.datums.get(&id) {
        return Some(write_datum(e));
    }
    if let Some(e) = idx.datum_features.get(&id) {
        return Some(write_datum_feature(e));
    }
    if let Some(e) = idx.datum_targets.get(&id) {
        return Some(write_datum_target(e));
    }
    if let Some(e) = idx.datum_systems.get(&id) {
        return Some(write_datum_system(e));
    }
    if let Some(e) = idx.datum_ref_compartments.get(&id) {
        return Some(write_datum_reference_compartment(e));
    }
    if let Some(e) = idx.datum_references.get(&id) {
        return Some(write_datum_reference(e));
    }
    if let Some(e) = idx.geometric_tolerances.get(&id) {
        return Some(write_geometric_tolerance_auto(e));
    }
    if let Some(e) = idx.tolerance_zones.get(&id) {
        return Some(write_tolerance_zone(e));
    }
    if let Some(e) = idx.tolerance_zone_defs.get(&id) {
        return Some(write_tolerance_zone_definition(e));
    }
    if let Some(e) = idx.tolerance_zone_forms.get(&id) {
        return Some(write_tolerance_zone_form(e));
    }
    if let Some(e) = idx.gisus.get(&id) {
        return Some(write_gisu(e));
    }
    if let Some(e) = idx.dmias.get(&id) {
        return Some(write_gisu(e));
    }
    if let Some(e) = idx.shape_aspect_relationships.get(&id) {
        return Some(write_shape_aspect_relationship(e));
    }
    if let Some(e) = idx.shape_aspects.get(&id) {
        // Skip when already emitted as Datum / Feature / Target / Zone above.
        let u = e.type_name.to_ascii_uppercase();
        if matches!(
            u.as_str(),
            "DATUM"
                | "DATUM_FEATURE"
                | "DATUM_TARGET"
                | "PLACED_DATUM_TARGET_FEATURE"
                | "DATUM_SYSTEM"
                | "TOLERANCE_ZONE"
                | "COMMON_DATUM"
        ) {
            return None;
        }
        return Some(write_shape_aspect(e));
    }
    None
}

/// Types covered by this RW WriteStep subset.
pub fn is_write_supported(type_name: &str) -> bool {
    let u = type_name.trim().to_ascii_uppercase();
    matches!(
        u.as_str(),
        "SHAPE_ASPECT"
            | "DATUM"
            | "DATUM_FEATURE"
            | "DATUM_TARGET"
            | "PLACED_DATUM_TARGET_FEATURE"
            | "DATUM_REFERENCE"
            | "DATUM_SYSTEM"
            | "DATUM_REFERENCE_COMPARTMENT"
            | "DATUM_REFERENCE_ELEMENT"
            | "GEOMETRIC_TOLERANCE"
            | "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE"
            | "GEOMETRIC_TOLERANCE_WITH_MODIFIERS"
            | "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE"
            | "TOLERANCE_ZONE"
            | "TOLERANCE_ZONE_FORM"
            | "TOLERANCE_ZONE_DEFINITION"
            | "GEOMETRIC_ITEM_SPECIFIC_USAGE"
            | "DRAUGHTING_MODEL_ITEM_ASSOCIATION"
            | "SHAPE_ASPECT_RELATIONSHIP"
    ) || u.ends_with("_TOLERANCE")
        || u.contains("ZONE_DEFINITION")
        || u.ends_with("_SHAPE_ASPECT")
        || u.starts_with("GEO_TOL_AND_")
}

/// Rebuild a WriteStep round-trip table: id -> STEP body string.
pub fn write_all_from_index(idx: &GdtEntityIndex) -> Vec<(usize, String)> {
    let mut ids: Vec<usize> = idx.type_of.keys().copied().collect();
    ids.sort_unstable();
    let mut out = Vec::new();
    for id in ids {
        if let Some(body) = write_entity_from_index(idx, id) {
            out.push((id, body));
        }
    }
    out
}
