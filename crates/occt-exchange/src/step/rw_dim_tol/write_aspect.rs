//! `RWStepRepr_RWShapeAspect` / `RWStepAP242_RWGeometricItemSpecificUsage` WriteStep.

use crate::step::ap242::GeometricItemSpecificUsage;
use crate::step::repr_aspect::{ShapeAspect, ShapeAspectRelationship};

use super::helpers::{
    opt_quoted, quoted, ref_or_dollar, write_ref_list, write_sa_fields,
};

/// `RWStepRepr_RWShapeAspect::WriteStep` (`cxx:70-89`).
pub fn write_shape_aspect(ent: &ShapeAspect) -> String {
    let ty = if ent.type_name.is_empty() {
        "SHAPE_ASPECT"
    } else {
        ent.type_name.as_str()
    };
    format!(
        "{ty}({})",
        write_sa_fields(
            &ent.name,
            &ent.description,
            ent.of_shape,
            &ent.product_definitional
        )
    )
}

/// `RWStepRepr_RWShapeAspectRelationship::WriteStep`.
pub fn write_shape_aspect_relationship(ent: &ShapeAspectRelationship) -> String {
    let ty = if ent.type_name.is_empty() {
        "SHAPE_ASPECT_RELATIONSHIP"
    } else {
        ent.type_name.as_str()
    };
    format!(
        "{ty}({},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.relating_shape_aspect),
        ref_or_dollar(ent.related_shape_aspect)
    )
}

/// `RWStepAP242_RWGeometricItemSpecificUsage::WriteStep` (`cxx:106-133`).
pub fn write_gisu(ent: &GeometricItemSpecificUsage) -> String {
    let ty = if ent.type_name.is_empty() {
        "GEOMETRIC_ITEM_SPECIFIC_USAGE"
    } else {
        ent.type_name.as_str()
    };
    let items = if ent.identified_item.len() == 1 {
        ref_or_dollar(ent.identified_item.first().copied())
    } else {
        write_ref_list(&ent.identified_item)
    };
    format!(
        "{ty}({},{},{},{},{})",
        quoted(&ent.name),
        opt_quoted(&ent.description),
        ref_or_dollar(ent.definition),
        ref_or_dollar(ent.used_representation),
        items
    )
}
