//! `PrepareUnits` / `ResetUnits` (`STEPControl_ActorRead.cxx:2285-2403`).

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Static;
use crate::step::construct::{context_has_guac, context_has_uncertainty, UnitContext};
use crate::step::control::write_params::StepDataFactors;
use crate::step::dim_tol::parse_util::opt_ref;
use crate::step::step_model::StepInterfaceModel;
use crate::step::transfer::Record;
use crate::transfer::process::TransientProcess;

use super::ActorRead;

/// `ResetUnits` (`cxx:2397-2403`).
pub(crate) fn reset_units(actor: &ActorRead, factors: &mut StepDataFactors) {
    // InitializeFactors(1,1,1) — CascadeUnit preserved (`StepData_Factors.cxx:30-39`).
    factors.initialize_factors(1.0, 1.0, 1.0);
    let params = actor.read_params();
    let prec = Static::rval("read.precision.val").max(params.write_precision_val);
    actor.set_precision(if prec > 0.0 { prec } else { 1.0e-7 });
    let maxp = Static::rval("read.maxprecision.val").max(params.read_max_precision_val);
    actor.set_max_tol(actor.precision().max(maxp));
}

/// `PrepareUnits` (`cxx:2285-2393`).
///
/// Decodes `GlobalUnitAssignedContext` / `GlobalUncertaintyAssignedContext` on
/// the representation's `ContextOfItems` via `STEPConstruct_UnitContext`
/// (`ComputeFactors` / `ComputeTolerance`).
pub(crate) fn prepare_units(
    actor: &ActorRead,
    rep: Option<EntityId>,
    tp: &TransientProcess,
    factors: &mut StepDataFactors,
) {
    actor.set_sr_context(rep);
    let model = tp.model().or_else(|| actor.model());
    let Some(rep) = rep else {
        reset_units(actor, factors);
        return;
    };

    let Some(model) = model else {
        reset_units(actor, factors);
        return;
    };
    let Some(step) = model.as_any().downcast_ref::<StepInterfaceModel>() else {
        // Without typed records fall back to ResetUnits-equivalent defaults.
        reset_units(actor, factors);
        return;
    };
    let Some(rep_fid) = step.file_id(rep) else {
        reset_units(actor, factors);
        return;
    };
    let Some(rep_rec) = step.records.get(&rep_fid) else {
        reset_units(actor, factors);
        return;
    };

    // `rep->ContextOfItems()` (`cxx:2299-2305`).
    let Some(ctx_fid) = representation_context_file_id(rep_rec) else {
        tp.add_warning(rep, "Bad RepresentationContext, default unit taken");
        reset_units(actor, factors);
        return;
    };
    let Some(ctx_slot) = step.slot_of(ctx_fid) else {
        tp.add_warning(rep, "Bad RepresentationContext, default unit taken");
        reset_units(actor, factors);
        return;
    };
    let Some(ctx_rec) = step.records.get(&ctx_fid) else {
        tp.add_warning(rep, "Bad RepresentationContext, default unit taken");
        reset_units(actor, factors);
        return;
    };

    // Complex ENTITY detection (`cxx:2316-2338`):
    // GeometricRepresentationContext && GlobalUnitAssignedContext [&& Uncertainty].
    let has_guac = context_has_guac(ctx_rec);
    let has_tol = context_has_uncertainty(ctx_rec);

    let params = actor.read_params();
    // `theLocalFactors.CascadeUnit()` (`cxx:2347` / UnitContext.cxx:421).
    let cascade = factors.cascade_unit().max(1.0e-30);
    let mut my_unit = UnitContext::default();

    // Decoding and Setting the Values (`cxx:2345-2368`).
    if has_guac {
        let stat1 = my_unit.compute_factors_context(&step.records, ctx_fid, cascade);
        let anglemode = params.angle_unit;
        let angle_factor = match anglemode {
            0 => my_unit.plane_angle_factor(),
            1 => 1.0,
            _ => std::f64::consts::PI / 180.0,
        };
        factors.initialize_factors(
            my_unit.length_factor(),
            angle_factor,
            my_unit.solid_angle_factor(),
        );
        if stat1 != 0 {
            tp.add_warning(ctx_slot, UnitContext::status_message(stat1));
        }
    }

    if has_tol {
        let stat2 = my_unit.compute_tolerance(&step.records, ctx_fid);
        if stat2 != 0 {
            tp.add_warning(ctx_slot, UnitContext::status_message(stat2));
        }
    }

    // Precision (`cxx:2371-2384`).
    let prec_mode = Static::ival("read.precision.mode");
    if prec_mode == 1 {
        let prec = Static::rval("read.precision.val");
        actor.set_precision(if prec > 0.0 { prec } else { 1.0e-7 });
    } else if my_unit.has_uncertainty() {
        actor.set_precision(my_unit.uncertainty() * my_unit.length_factor());
    } else {
        tp.add_warning(
            ctx_slot,
            "No Length Uncertainty, value of read.precision.val is taken",
        );
        let prec = Static::rval("read.precision.val").max(params.write_precision_val);
        actor.set_precision(if prec > 0.0 { prec } else { 1.0e-7 });
    }
    let maxp = Static::rval("read.maxprecision.val").max(params.read_max_precision_val);
    actor.set_max_tol(actor.precision().max(maxp));
}

/// `StepRepr_Representation::ContextOfItems` — third attribute (`name, items, context`).
pub(crate) fn representation_context_file_id(rec: &Record) -> Option<usize> {
    if let Some(id) = opt_ref(rec.args.get(2).map(String::as_str)) {
        return Some(id);
    }
    // Fall back to last top-level `#N` when arg layout varies.
    for a in rec.args.iter().rev() {
        if let Some(id) = opt_ref(Some(a.as_str())) {
            return Some(id);
        }
    }
    for (ty, args) in &rec.members {
        let u = ty.to_ascii_uppercase();
        if u.contains("REPRESENTATION") && !u.contains("CONTEXT") {
            if let Some(id) = opt_ref(args.get(2).map(String::as_str)) {
                return Some(id);
            }
        }
    }
    None
}
