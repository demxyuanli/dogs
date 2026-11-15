//! `RWStepDimTol_RWGeometricTolerance*::WriteStep` + complex GeoTolAnd* deepen.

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
    if u.contains("_AND_") || u.starts_with("GEO_TOL_AND_") || !ent.type_name.is_empty() && ent.type_name.contains("_AND_")
    {
        if let Some(complex) = write_complex_geo_tol(ent) {
            return complex;
        }
    }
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
    if ent.unequally_disposed_value.is_some() || u.contains("UNEQUALLY_DISPOSED") {
        return write_unequally_disposed(ent);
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

fn write_unequally_disposed(ent: &GeometricTolerance) -> String {
    format!(
        "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE({},{},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.magnitude),
        ref_or_dollar(ent.toleranced_shape_aspect),
        ref_or_dollar(ent.unequally_disposed_value)
    )
}

/// Complex `GeoTolAndGeoTolWthDatRef*` WriteStep
/// (`RWStepDimTol_RWGeoTolAndGeoTolWthDatRef.cxx:154-237` and siblings).
///
/// Emits `( TYPE() GEOMETRIC_TOLERANCE(...) GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE((...)) ... )`
/// member order matching OCCT `StartEntity` sequence.
pub fn write_complex_geo_tol(ent: &GeometricTolerance) -> Option<String> {
    let members: Vec<&str> = if ent.type_name.contains("_AND_") {
        ent.type_name.split("_AND_").collect()
    } else {
        return None;
    };
    if members.len() < 2 {
        return None;
    }

    let specific = pick_specific_tol_type(&members);
    let has_dat_ref = members.iter().any(|m| {
        let u = m.to_ascii_uppercase();
        u.contains("DATUM_REFERENCE") || u.contains("WTH_DAT_REF") || u.contains("GTWDR")
    }) || !ent.datum_system.is_empty();
    let has_mod = members.iter().any(|m| {
        let u = m.to_ascii_uppercase();
        u.contains("MODIFIER") || u.contains("WTH_MOD") || u.contains("MOD_GEO_TOL")
    }) || !ent.modifiers.is_empty();
    let has_max = members.iter().any(|m| {
        let u = m.to_ascii_uppercase();
        u.contains("MAXIMUM") || u.contains("MAX_TOL") || u.contains("WTH_MAX")
    }) || ent.maximum_upper_tolerance.is_some();
    let has_uneq = members.iter().any(|m| {
        let u = m.to_ascii_uppercase();
        u.contains("UNEQUALLY") || u.contains("UNEQ_DIS")
    }) || ent.unequally_disposed_value.is_some();

    let mut parts: Vec<String> = Vec::new();

    // Leading specific type when it precedes GEOMETRIC_TOLERANCE (`cxx:159-182`).
    if let Some(spec) = specific {
        if is_leading_specific(spec) {
            parts.push(format!("{spec}()"));
        }
    }

    parts.push(format!(
        "GEOMETRIC_TOLERANCE({},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.magnitude),
        ref_or_dollar(ent.toleranced_shape_aspect)
    ));

    if has_dat_ref {
        parts.push(format!(
            "GEOMETRIC_TOLERANCE_WITH_DATUM_REFERENCE({})",
            write_ref_list(&ent.datum_system)
        ));
    }
    if has_mod {
        parts.push(format!(
            "GEOMETRIC_TOLERANCE_WITH_MODIFIERS({})",
            write_ref_list(&ent.modifiers)
        ));
    }
    if has_max {
        parts.push(format!(
            "GEOMETRIC_TOLERANCE_WITH_MAXIMUM_TOLERANCE({})",
            ref_or_dollar(ent.maximum_upper_tolerance)
        ));
    }
    if has_uneq {
        parts.push(format!(
            "UNEQUALLY_DISPOSED_GEOMETRIC_TOLERANCE({})",
            ref_or_dollar(ent.unequally_disposed_value)
        ));
    }

    // Trailing specific type (`cxx:201-236`).
    if let Some(spec) = specific {
        if !is_leading_specific(spec) {
            parts.push(format!("{spec}()"));
        }
    }

    Some(format!("({})", parts.join("")))
}

fn pick_specific_tol_type<'a>(members: &[&'a str]) -> Option<&'a str> {
    const SPECIFICS: &[&str] = &[
        "ANGULARITY_TOLERANCE",
        "CIRCULAR_RUNOUT_TOLERANCE",
        "COAXIALITY_TOLERANCE",
        "CONCENTRICITY_TOLERANCE",
        "CYLINDRICITY_TOLERANCE",
        "FLATNESS_TOLERANCE",
        "LINE_PROFILE_TOLERANCE",
        "PARALLELISM_TOLERANCE",
        "PERPENDICULARITY_TOLERANCE",
        "POSITION_TOLERANCE",
        "ROUNDNESS_TOLERANCE",
        "STRAIGHTNESS_TOLERANCE",
        "SURFACE_PROFILE_TOLERANCE",
        "SYMMETRY_TOLERANCE",
        "TOTAL_RUNOUT_TOLERANCE",
    ];
    for m in members {
        let u = m.to_ascii_uppercase();
        for s in SPECIFICS {
            if u == *s || u.ends_with(s) {
                return Some(*s);
            }
        }
    }
    None
}

fn is_leading_specific(spec: &str) -> bool {
    // OCCT writes Angularity..Flatness before GEOMETRIC_TOLERANCE,
    // and LineProfile..TotalRunout after (`cxx:159-236`).
    matches!(
        spec,
        "ANGULARITY_TOLERANCE"
            | "CIRCULAR_RUNOUT_TOLERANCE"
            | "COAXIALITY_TOLERANCE"
            | "CONCENTRICITY_TOLERANCE"
            | "CYLINDRICITY_TOLERANCE"
            | "FLATNESS_TOLERANCE"
    )
}
