//! `STEPControl_ActorRead::Transfer` (`STEPControl_ActorRead.cxx:365-407`).

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Static;
use crate::step::control::write_params::StepDataFactors;
use crate::step::step_model::StepInterfaceModel;
use crate::transfer::binder::BinderHandle;
use crate::transfer::process::TransientProcess;
use crate::xs_algo::{get_cascade_length_unit, ShapeProcessor};

use super::ActorRead;

/// `Transfer` (`cxx:365-407`).
pub(crate) fn transfer(
    actor: &ActorRead,
    start: EntityId,
    tp: &TransientProcess,
) -> Option<BinderHandle> {
    let mut a_local_factors = StepDataFactors::default();
    let model = tp.model().or_else(|| actor.model())?;

    // Unit init (`cxx:373-379`): SetLocalLengthUnit on StepModel + CascadeUnit.
    if let Some(step) = model.as_any().downcast_ref::<StepInterfaceModel>() {
        if !step.is_initialized_unit() {
            ShapeProcessor::prepare_for_transfer();
            let cascade = get_cascade_length_unit();
            step.set_local_length_unit(cascade);
            a_local_factors.set_cascade_unit(cascade);
        }
        a_local_factors.set_cascade_unit(step.local_length_unit());
    } else {
        // Non-STEP model: still seed CascadeUnit from UnitsMethods after prepare.
        ShapeProcessor::prepare_for_transfer();
        a_local_factors.set_cascade_unit(get_cascade_length_unit());
    }

    // I-DEAS preprocessor detection (`cxx:380-403`):
    // HeaderSection_FileName::PreprocessorVersion Search("I-DEAS").
    if let Some(step) = model.as_any().downcast_ref::<StepInterfaceModel>() {
        if let Some(pp) = step.preprocessor_version.as_deref() {
            if pp.to_ascii_uppercase().contains("I-DEAS") {
                actor.nm_tool_mut().set_ideas_case(true);
            }
        }
    } else {
        // Fallback when model is not StepInterfaceModel: scan type names.
        for i in 1..=model.nb_entities() {
            let ty = model.type_name(i).to_ascii_uppercase();
            if ty.contains("FILE_NAME") {
                if Static::cval("read.step.ideas")
                    .to_ascii_uppercase()
                    .contains("ON")
                {
                    actor.nm_tool_mut().set_ideas_case(true);
                }
            }
        }
    }

    let a_trsf_use = Static::ival("read.step.root.transformation") == 1
        || Static::cval("read.step.root.transformation")
            .eq_ignore_ascii_case("ON");

    actor.transfer_shape(start, tp, &a_local_factors, true, a_trsf_use)
}
