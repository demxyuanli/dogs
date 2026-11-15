//! `RWStepDimTol_RWGeometricTolerance*::WriteStep`.

use crate::step::dim_tol::GeometricTolerance;

use super::helpers::{opt_quoted, quoted, ref_or_dollar, write_ref_list};

fn type_name_or<'a>(ent: &'a GeometricTolerance, fallback: &'a str) -> &'a str {
    if ent.type_name.is_empty() {
        fallback
    } else {
        ent.type_name.as_str()
    }
}

/// `RWStepDimTol_RWGeometricTolerance::WriteStep` (`cxx:64-78`) and named
/// 4-param subtypes (Flatness / Cylindricity / ...).
pub fn write_geometric_tolerance(ent: &GeometricTolerance) -> String {
    let ty = type_name_or(ent, "GEOMETRIC_TOLERANCE");
    format!(
        "{ty}({},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.magnitude),
        ref_or_dollar(ent.toleranced_shape_aspect)
    )
}

/// `RWStepDimTol_RWGeometricToleranceWithDatumReference::WriteStep`
/// (`cxx:98-122`) and 5-param datum-referenced subtypes.
pub fn write_geometric_tolerance_with_dat_ref(ent: &GeometricTolerance) -> String {
    let ty = type_name_or(ent, "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE");
    format!(
        "{ty}({},{},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.magnitude),
        ref_or_dollar(ent.toleranced_shape_aspect),
        write_ref_list(&ent.datum_system)
    )
}

/// `RWStepDimTol_RWGeometricToleranceWithModifiers::WriteStep` (`cxx:163-233`).
///
/// Part A stores modifier entity refs (not enum tokens); emit as `#N` list.
pub fn write_geometric_tolerance_with_modifiers(ent: &GeometricTolerance) -> String {
    let ty = type_name_or(ent, "GEOMETRIC_TOLERANCE_WITH_MODIFIERS");
    format!(
        "{ty}({},{},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.magnitude),
        ref_or_dollar(ent.toleranced_shape_aspect),
        write_ref_list(&ent.modifiers)
    )
}

/// Choose WriteStep arm from populated fields / type name.
pub fn write_geometric_tolerance_auto(ent: &GeometricTolerance) -> String {
    let u = ent.type_name.to_ascii_uppercase();
    if ent.maximum_upper_tolerance.is_some() || u.contains("MAXIMUM_TOLERANCE") || u.contains("MAX_TOL")
    {
        return write_geometric_tolerance_with_max_tol(ent);
    }
    if !ent.modifiers.is_empty() || u.contains("WITH_MODIFIERS") || u.contains("WTH_MOD") {
        if !ent.datum_system.is_empty() {
            return write_geom_tol_dat_ref_and_mod(ent);
        }
        return write_geometric_tolerance_with_modifiers(ent);
    }
    if !ent.datum_system.is_empty()
        || u.contains("WITH_DATUM_REFERENCE")
        || u.contains("WTH_DAT_REF")
        || is_dat_ref_subtype(&u)
    {
        return write_geometric_tolerance_with_dat_ref(ent);
    }
    write_geometric_tolerance(ent)
}

fn is_dat_ref_subtype(u: &str) -> bool {
    matches!(
        u,
        "ANGULARITY_TOLERANCE"
            | "CIRCULAR_RUNOUT_TOLERANCE"
            | "COAXIALITY_TOLERANCE"
            | "CONCENTRICITY_TOLERANCE"
            | "PARALLELISM_TOLERANCE"
            | "PERPENDICULARITY_TOLERANCE"
            | "POSITION_TOLERANCE"
            | "SYMMETRY_TOLERANCE"
            | "TOTAL_RUNOUT_TOLERANCE"
    )
}

fn write_geometric_tolerance_with_max_tol(ent: &GeometricTolerance) -> String {
    let ty = type_name_or(ent, "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE");
    format!(
        "{ty}({},{},{},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.magnitude),
        ref_or_dollar(ent.toleranced_shape_aspect),
        write_ref_list(&ent.modifiers),
        ref_or_dollar(ent.maximum_upper_tolerance)
    )
}

fn write_geom_tol_dat_ref_and_mod(ent: &GeometricTolerance) -> String {
    let ty = type_name_or(ent, "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE");
    format!(
        "{ty}({},{},{},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.magnitude),
        ref_or_dollar(ent.toleranced_shape_aspect),
        write_ref_list(&ent.datum_system),
        write_ref_list(&ent.modifiers)
    )
}
