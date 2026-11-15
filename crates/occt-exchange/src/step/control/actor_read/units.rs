//! `PrepareUnits` / `ResetUnits` (`STEPControl_ActorRead.cxx:2285-2403`).

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Static;
use crate::transfer::process::TransientProcess;

use crate::step::control::write_params::StepDataFactors;

use super::ActorRead;

/// `ResetUnits` (`cxx:2397-2403`).
pub(crate) fn reset_units(actor: &ActorRead, factors: &mut StepDataFactors) {
    *factors = StepDataFactors::initialize(1.0, 1.0, 1.0);
    let params = actor.read_params();
    let prec = Static::rval("read.precision.val").max(params.write_precision_val);
    actor.set_precision(if prec > 0.0 { prec } else { 1.0e-7 });
    let maxp = Static::rval("read.maxprecision.val").max(params.read_max_precision_val);
    actor.set_max_tol(actor.precision().max(maxp));
}

/// `PrepareUnits` (`cxx:2285-2393`).
///
/// Full GlobalUnitAssignedContext decoding is residual without typed STEP
/// entity payloads on InterfaceModel; applies file statics / model defaults
/// and records the representation as SR context.
pub(crate) fn prepare_units(
    actor: &ActorRead,
    rep: Option<EntityId>,
    tp: &TransientProcess,
    factors: &mut StepDataFactors,
) {
    actor.set_sr_context(rep);
    let Some(rep) = rep else {
        reset_units(actor, factors);
        return;
    };
    let _ = (tp, rep);

    // Default length/angle factors when GUAC is absent (`cxx` ResetUnits path).
    let anglemode = Static::ival("step.angleunit.mode");
    let plane = if anglemode <= 1 {
        1.0
    } else {
        std::f64::consts::PI / 180.0
    };
    *factors = StepDataFactors::initialize(1.0, plane, 1.0);

    let params = actor.read_params();
    let prec_mode = Static::ival("read.precision.mode");
    if prec_mode == 1 {
        let prec = Static::rval("read.precision.val");
        actor.set_precision(if prec > 0.0 { prec } else { 1.0e-7 });
    } else {
        // Uncertainty from GUAC residual — fall back to read.precision.val.
        let prec = Static::rval("read.precision.val").max(params.write_precision_val);
        actor.set_precision(if prec > 0.0 { prec } else { 1.0e-7 });
    }
    let maxp = Static::rval("read.maxprecision.val").max(params.read_max_precision_val);
    actor.set_max_tol(actor.precision().max(maxp));
}
