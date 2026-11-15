//! `STEPControl_ActorRead::Recognize` (`STEPControl_ActorRead.cxx:228-357`).

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Static;

use super::ActorRead;

/// `Recognize` (`cxx:228-357`).
pub(crate) fn recognize(actor: &ActorRead, start: EntityId) -> bool {
    if start <= 0 {
        return false;
    }
    let Some(model) = actor.model() else {
        return false;
    };
    let ty = model.type_name(start).to_ascii_uppercase();
    if ty.is_empty() {
        return false;
    }

    if ty.contains("PRODUCT_DEFINITION") && !ty.contains("SHAPE") && !ty.contains("RELATIONSHIP")
    {
        // StepBasic_ProductDefinition (and subtypes without Shape in the name).
        if ty == "PRODUCT_DEFINITION"
            || ty.starts_with("PRODUCT_DEFINITION_")
                && !ty.contains("SHAPE")
                && !ty.contains("RELATIONSHIP")
        {
            return true;
        }
    }
    if ty == "PRODUCT_DEFINITION" {
        return true;
    }
    if ty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
        return true;
    }

    let prod_mode = Static::ival("read.step.product.mode");
    let a_prod_mode = prod_mode != 0
        || Static::cval("read.step.product.mode")
            .eq_ignore_ascii_case("ON");
    if !a_prod_mode && ty.contains("SHAPE_DEFINITION_REPRESENTATION") {
        return true;
    }

    if ty.contains("SHAPE_REPRESENTATION")
        && !ty.contains("RELATIONSHIP")
        && !ty.contains("CONTEXT_DEPENDENT")
    {
        // Items of ShapeRepresentation — without item list on InterfaceModel,
        // accept the representation itself when product mode is off or as
        // container (cxx loops ItemsValue + Recognize).
        return true;
    }

    let can_read_tess = Static::ival("read.step.tessellated") != 0
        || Static::cval("read.step.tessellated")
            .eq_ignore_ascii_case("ON");

    const GEOM_TYPES: &[&str] = &[
        "FACETED_BREP",
        "BREP_WITH_VOIDS",
        "MANIFOLD_SOLID_BREP",
        "SHELL_BASED_SURFACE_MODEL",
        "FACETED_BREP_AND_BREP_WITH_VOIDS",
        "GEOMETRIC_SET",
        "GEOMETRIC_CURVE_SET",
        "MAPPED_ITEM",
        "FACE_SURFACE",
        "ADVANCED_FACE",
        "EDGE_BASED_WIREFRAME_MODEL",
        "FACE_BASED_SURFACE_MODEL",
    ];
    for g in GEOM_TYPES {
        if ty.contains(g) {
            return true;
        }
    }
    if can_read_tess {
        const TESS: &[&str] = &[
            "TESSELLATED_FACE",
            "TESSELLATED_SURFACE_SET",
            "TESSELLATED_SHELL",
            "TESSELLATED_SOLID",
            "TESSELLATED_SHAPE_REPRESENTATION",
        ];
        for g in TESS {
            if ty.contains(g) {
                return true;
            }
        }
    }

    if ty.contains("SHAPE_REPRESENTATION_RELATIONSHIP") {
        return true;
    }
    if ty.contains("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
        return true;
    }

    false
}
