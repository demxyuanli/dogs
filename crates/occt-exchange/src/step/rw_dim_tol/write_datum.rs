//! `RWStepDimTol_RWDatum*::WriteStep` against Part A thin datum structs.

use crate::step::dim_tol::{
    Datum, DatumFeature, DatumReference, DatumReferenceCompartment, DatumSystem, DatumTarget,
};

use super::helpers::{
    quoted, ref_or_dollar, write_ref_list, write_sa_fields,
};

/// `RWStepDimTol_RWDatum::WriteStep` (`cxx:83-100`).
pub fn write_datum(ent: &Datum) -> String {
    format!(
        "DATUM({},{})",
        write_sa_fields(
            &ent.name,
            &ent.description,
            ent.of_shape,
            &ent.product_definitional
        ),
        quoted(&ent.identification)
    )
}

/// `RWStepDimTol_RWDatumFeature::WriteStep` (`cxx:77-90`).
pub fn write_datum_feature(ent: &DatumFeature) -> String {
    format!(
        "DATUM_FEATURE({})",
        write_sa_fields(
            &ent.name,
            &ent.description,
            ent.of_shape,
            &ent.product_definitional
        )
    )
}

/// `RWStepDimTol_RWDatumTarget::WriteStep` (`cxx:83-100`).
pub fn write_datum_target(ent: &DatumTarget) -> String {
    let ty = if ent.is_placed() {
        "PLACED_DATUM_TARGET_FEATURE"
    } else {
        "DATUM_TARGET"
    };
    format!(
        "{ty}({},{})",
        write_sa_fields(
            &ent.name,
            &ent.description,
            ent.of_shape,
            &ent.product_definitional
        ),
        quoted(&ent.target_id)
    )
}

/// `RWStepDimTol_RWDatumReference::WriteStep` — Part A layout is
/// `referenced_datum` then optional modifier (`datum.rs` from_record).
pub fn write_datum_reference(ent: &DatumReference) -> String {
    format!(
        "DATUM_REFERENCE({},{})",
        ref_or_dollar(ent.referenced_datum),
        ref_or_dollar(ent.modifier)
    )
}

/// `RWStepDimTol_RWDatumSystem::WriteStep` (`cxx:101-123`).
pub fn write_datum_system(ent: &DatumSystem) -> String {
    format!(
        "DATUM_SYSTEM({},{})",
        write_sa_fields(
            &ent.name,
            &ent.description,
            ent.of_shape,
            &ent.product_definitional
        ),
        write_ref_list(&ent.constituents)
    )
}

/// `RWStepDimTol_RWDatumReferenceCompartment` / Element WriteStep.
pub fn write_datum_reference_compartment(ent: &DatumReferenceCompartment) -> String {
    let ty = if ent.type_name.is_empty() {
        "DATUM_REFERENCE_COMPARTMENT"
    } else {
        ent.type_name.as_str()
    };
    let mods = if ent.modifiers.is_empty() {
        "$".to_string()
    } else {
        write_ref_list(&ent.modifiers)
    };
    format!(
        "{ty}({},{},{})",
        write_sa_fields(
            &ent.name,
            &ent.description,
            ent.of_shape,
            &ent.product_definitional
        ),
        ref_or_dollar(ent.base),
        mods
    )
}
