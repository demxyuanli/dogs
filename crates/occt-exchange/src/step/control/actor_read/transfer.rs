//! `STEPControl_ActorRead::Transfer` (`STEPControl_ActorRead.cxx:365-407`).

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Static;
use crate::step::control::write_params::StepDataFactors;
use crate::step::step_model::StepInterfaceModel;
use crate::transfer::binder::BinderHandle;
use crate::transfer::process::TransientProcess;
use crate::xs_algo::{get_cascade_length_unit, ShapeProcessor};

use occt_core::message::ProgressRange;

use super::ActorRead;

/// `Transfer` (`cxx:365-407`).
///
/// `theProgress` reaches `TransferShape` (`cxx:406`) and from there the
/// overloads that consume it: `TransferEntity(ShapeRepresentation)`
/// (`cxx:987`, scopes at `:1057-1058` / `:1139`), `TransferEntity
/// (GeometricRepresentationItem)` (`cxx:1774`, scope at `:1815`) and
/// `TransferEntity(FaceSurface)` (`cxx:2097`). The remaining overloads listed
/// in `STEPControl_ActorRead.cxx:618-622`, `:859-863`, `:1271-1275`,
/// `:1339-1343`, `:1507-1511`, `:1636-1639`, `:1972-1976`, `:2181-2185` do not
/// exist as separate functions in this port, so their scopes are UNPORTED. The
/// user-break flag is also observed one level up, in
/// `Transfer_ProcessForTransient::Transferring` (`cxx:930-933`) and
/// `TransferProduct` (`cxx:984-989`).
pub(crate) fn transfer(
    actor: &ActorRead,
    start: EntityId,
    tp: &TransientProcess,
    the_progress: &ProgressRange,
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

    actor.transfer_shape(start, tp, &a_local_factors, true, a_trsf_use, the_progress)
}
