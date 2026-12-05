//! `STEPControl_ActorRead::TransferShape` (`STEPControl_ActorRead.cxx:2179-2278`).
//!
//! Split by concern; `transfer_shape` stays the only crate-visible entry point:
//!
//! * `nauo_relationship.rs`   - SRR / CDSR Rep1-Rep2 slots and the NAUO ends.
//! * `product_definition.rs`  - `TransferEntity(ProductDefinition)` and SDR
//!                              collection.
//! * `representation.rs`      - shape representation transfer and SRR walks.
//! * `cdsr.rs`                - `TransferEntity(ContextDependentShapeRepresentation)`.
//! * `geometric_item.rs`      - geometric item / mapped item / face surface.
//! * `brep_representation.rs` - manifold B-rep and constructive geometry reps.

use occt_topo::builder::TopoBuilder;
use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Static;
use crate::transfer::binder::BinderHandle;
use crate::transfer::process::TransientProcess;
use crate::transfer_brep::{shape_result_from_binder, ShapeBinder};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_model::StepInterfaceModel;
use crate::step::transfer::parse_ref;

use super::units::representation_context_file_id;
use super::ActorRead;

mod brep_representation;
mod cdsr;
mod geometric_item;
mod nauo_relationship;
mod product_definition;
mod representation;

use brep_representation::*;
use cdsr::*;
use geometric_item::*;
use nauo_relationship::*;
use product_definition::*;
use representation::*;

/// `TransferShape` (`cxx:2179-2278`).
pub(crate) fn transfer_shape(
    actor: &ActorRead,
    start: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    is_manifold: bool,
    use_trsf: bool,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    if start <= 0 {
        return None;
    }
    let ty = actor.type_name(tp, start).to_ascii_uppercase();
    if ty.is_empty() {
        return None;
    }

    let prod_mode = Static::cval("read.step.product.mode").eq_ignore_ascii_case("ON")
        || Static::ival("read.step.product.mode") != 0;

    // ShapeDefinitionRepresentation when ProductMode != ON (`cxx:2208-2212`).
    if !prod_mode && ty.contains("SHAPE_DEFINITION_REPRESENTATION") {
        return old_way(actor, start, tp, factors, the_progress);
    }

    if is_product_definition(&ty) {
        return transfer_product_definition(actor, start, tp, factors, use_trsf, the_progress);
    }
    if ty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
        return transfer_nauo(actor, start, tp, factors, the_progress);
    }
    if ty.contains("SHAPE_REPRESENTATION")
        && !ty.contains("RELATIONSHIP")
        && !ty.contains("CONTEXT_DEPENDENT")
    {
        return transfer_shape_representation(actor, start, tp, factors, use_trsf, the_progress);
    }
    if ty.contains("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
        return transfer_cdsr(actor, start, tp, factors, the_progress);
    }
    if ty.contains("SHAPE_REPRESENTATION_RELATIONSHIP") {
        // Direct TransferEntity(SRR): nbrep defaults to 0 (both reps).
        return transfer_srr(actor, start, tp, factors, 0, the_progress);
    }
    if is_geometric_item(&ty) {
        return transfer_geometric_item(actor, start, tp, factors, is_manifold, the_progress);
    }
    if ty.contains("MAPPED_ITEM") {
        return transfer_mapped_item(actor, start, tp, factors, the_progress);
    }
    if ty.contains("FACE_SURFACE") || ty.contains("ADVANCED_FACE") {
        return transfer_face_surface(actor, start, tp, factors, the_progress);
    }

    None
}

fn is_product_definition(ty: &str) -> bool {
    ty == "PRODUCT_DEFINITION"
        || (ty.starts_with("PRODUCT_DEFINITION")
            && !ty.contains("SHAPE")
            && !ty.contains("RELATIONSHIP")
            && !ty.contains("CONTEXT"))
}

fn is_geometric_item(ty: &str) -> bool {
    const KINDS: &[&str] = &[
        "FACETED_BREP",
        "BREP_WITH_VOIDS",
        "MANIFOLD_SOLID_BREP",
        "SHELL_BASED_SURFACE_MODEL",
        "FACETED_BREP_AND_BREP_WITH_VOIDS",
        "GEOMETRIC_SET",
        "GEOMETRIC_CURVE_SET",
        "EDGE_BASED_WIREFRAME_MODEL",
        "FACE_BASED_SURFACE_MODEL",
        "TESSELLATED_",
    ];
    KINDS.iter().any(|k| ty.contains(k))
}

fn shape_binder(shape: TopoShape) -> BinderHandle {
    ShapeBinder::with_shape(shape).as_binder_handle()
}
