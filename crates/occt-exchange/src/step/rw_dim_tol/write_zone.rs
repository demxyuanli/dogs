//! `RWStepDimTol_RWToleranceZone*::WriteStep`.

use crate::step::dim_tol::{ToleranceZone, ToleranceZoneDefinition, ToleranceZoneForm};

use super::helpers::{quoted, ref_or_dollar, write_ref_list, write_sa_fields};

/// `RWStepDimTol_RWToleranceZoneForm::WriteStep`.
pub fn write_tolerance_zone_form(ent: &ToleranceZoneForm) -> String {
    format!("TOLERANCE_ZONE_FORM({})", quoted(&ent.name))
}

/// `RWStepDimTol_RWToleranceZone::WriteStep` (`cxx:101-125`).
pub fn write_tolerance_zone(ent: &ToleranceZone) -> String {
    format!(
        "TOLERANCE_ZONE({},{},{})",
        write_sa_fields(
            &ent.name,
            &ent.description,
            ent.of_shape,
            &ent.product_definitional
        ),
        write_ref_list(&ent.defining_tolerance),
        ref_or_dollar(ent.form)
    )
}

/// `RWStepDimTol_RWToleranceZoneDefinition` / Projected / Runout WriteStep.
pub fn write_tolerance_zone_definition(ent: &ToleranceZoneDefinition) -> String {
    let ty = if ent.type_name.is_empty() {
        "TOLERANCE_ZONE_DEFINITION"
    } else {
        ent.type_name.as_str()
    };
    let mut body = format!(
        "{},{}",
        ref_or_dollar(ent.zone),
        write_ref_list(&ent.boundaries)
    );
    if let Some(p) = ent.projection_end {
        body.push_str(&format!(",#{p}"));
    } else if let Some(o) = ent.orientation {
        body.push_str(&format!(",#{o}"));
    }
    format!("{ty}({body})")
}
