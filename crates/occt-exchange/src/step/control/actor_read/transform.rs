//! `ComputeTransformation` / `ComputeSRRWT`
//! (`STEPControl_ActorRead.cxx:2408-2546`).

use occt_core::gp::{GpAx2, GpAx3, GpTrsf, TrsfForm};

use crate::if_select::graph::EntityId;
use crate::step::control::write_params::StepDataFactors;
use crate::step::step_geom::{Axis2Placement3d, CartesianTransformationOperator3d};
use crate::step::step_model::StepInterfaceModel;
use crate::step::step_to_geom::{axis2_from_step, trsf_from_step};
use crate::transfer::process::TransientProcess;

use super::ActorRead;

/// Complex SRRWT: `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` member present.
fn srr_members_have_transformation(
    actor: &ActorRead,
    tp: &TransientProcess,
    srr: EntityId,
) -> bool {
    let Some(model) = tp.model().or_else(|| actor.model()) else {
        return false;
    };
    let Some(step) = model.as_any().downcast_ref::<StepInterfaceModel>() else {
        return false;
    };
    let Some(fid) = step.file_id(srr) else {
        return false;
    };
    let Some(rec) = step.records.get(&fid) else {
        return false;
    };
    rec.members
        .iter()
        .any(|(n, _)| n.contains("WITH_TRANSFORMATION"))
}

/// `ComputeTransformation` (`cxx:2408-2490`).
pub(crate) fn compute_transformation(
    actor: &ActorRead,
    origin: EntityId,
    target: EntityId,
    orig_context: EntityId,
    targ_context: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
) -> Option<GpTrsf> {
    if origin <= 0 || target <= 0 {
        return None;
    }

    let mut org = origin;
    let mut trg = target;
    let mut is_ok_origin = false;
    let mut is_swap_origin = false;
    let mut is_ok_target = false;
    let mut is_swap_target = false;

    if let Some(graph) = tp.graph() {
        let mut shareds = graph.shareds(orig_context);
        shareds.start();
        while shareds.more() {
            let item = shareds.value();
            if item == org {
                is_ok_origin = true;
            } else if item == trg {
                is_swap_target = true;
            }
            shareds.next();
        }
        let mut shareds = graph.shareds(targ_context);
        shareds.start();
        while shareds.more() {
            let item = shareds.value();
            if item == trg {
                is_ok_target = true;
            } else if item == org {
                is_swap_origin = true;
            }
            shareds.next();
        }
    }

    if !is_ok_origin || !is_ok_target {
        if is_swap_origin && is_swap_target {
            std::mem::swap(&mut org, &mut trg);
            if let Some(b) = tp.find(org) {
                b.add_warning("Axis placements are swapped in SRRWT; corrected");
            }
        } else {
            let warn_ent = if is_ok_origin { trg } else { org };
            if let Some(b) = tp.find(warn_ent) {
                b.add_warning(
                    "Axis placement used by SRRWT does not belong to corresponding representation",
                );
            }
        }
    }

    let old_sr = actor.sr_context();
    let mut local = factors.clone();
    if Some(orig_context) != old_sr {
        actor.prepare_units(Some(orig_context), tp, &mut local);
    }
    let the_orig = axis_from_entity(actor, tp, org, &local);
    if targ_context != orig_context {
        actor.prepare_units(Some(targ_context), tp, &mut local);
    }
    let the_targ = axis_from_entity(actor, tp, trg, &local);
    if old_sr != Some(targ_context) {
        actor.prepare_units(old_sr, tp, &mut local);
    }

    let (Some(ax_orig), Some(ax_targ)) = (the_orig, the_targ) else {
        return None;
    };

    let ax3_orig = GpAx3::from_ax2(&ax_orig);
    let ax3_targ = GpAx3::from_ax2(&ax_targ);
    let mut trsf = GpTrsf::identity();
    // cxx: `Trsf.SetTransformation(ax3Targ, ax3Orig)` — From=Targ To=Orig naming
    // matches gp::SetTransformation(FromSystem1, ToSystem2) as (ax3Targ, ax3Orig).
    trsf.set_transformation_from_to(&ax3_targ, &ax3_orig);
    if trsf.form() != TrsfForm::Identity {
        Some(trsf)
    } else {
        None
    }
}

/// `ComputeSRRWT` (`cxx:2495-2546`).
pub(crate) fn compute_srrwt(
    actor: &ActorRead,
    srr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
) -> Option<GpTrsf> {
    let ty = actor.type_name(tp, srr).to_ascii_uppercase();
    let members_srrwt = srr_members_have_transformation(actor, tp, srr);
    if !ty.contains("WITH_TRANSFORMATION")
        && !ty.contains("SHAPE_REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
        && !ty.contains("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION")
        && !members_srrwt
    {
        // DeclareAndCast SRRWT fails when the relationship has no operator.
        // Complex AND instances often have empty `type_name` with the
        // `REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION` member only.
        return None;
    }

    let graph = tp.graph()?;
    let mut cart_op: Option<EntityId> = None;
    let mut ax1: Option<EntityId> = None;
    let mut ax2: Option<EntityId> = None;
    let mut rep1: Option<EntityId> = None;
    let mut rep2: Option<EntityId> = None;

    let mut shareds = graph.shareds(srr);
    shareds.start();
    while shareds.more() {
        let sub = shareds.value();
        let sty = actor.type_name(tp, sub).to_ascii_uppercase();
        if sty.contains("CARTESIAN_TRANSFORMATION_OPERATOR") {
            cart_op = Some(sub);
        } else if sty.contains("ITEM_DEFINED_TRANSFORMATION") {
            let mut inner = graph.shareds(sub);
            inner.start();
            while inner.more() {
                let it = inner.value();
                let ity = actor.type_name(tp, it).to_ascii_uppercase();
                if ity.contains("AXIS2_PLACEMENT") {
                    if ax1.is_none() {
                        ax1 = Some(it);
                    } else if ax2.is_none() {
                        ax2 = Some(it);
                    }
                }
                inner.next();
            }
        } else if sty.contains("AXIS2_PLACEMENT") {
            if ax1.is_none() {
                ax1 = Some(sub);
            } else if ax2.is_none() {
                ax2 = Some(sub);
            }
        } else if sty.contains("SHAPE_REPRESENTATION") || sty.contains("REPRESENTATION") {
            if rep1.is_none() {
                rep1 = Some(sub);
            } else if rep2.is_none() {
                rep2 = Some(sub);
            }
        }
        shareds.next();
    }

    if let Some(cart) = cart_op {
        let old_sr = actor.sr_context();
        let mut local = factors.clone();
        if let Some(r2) = rep2 {
            if Some(r2) != old_sr {
                actor.prepare_units(Some(r2), tp, &mut local);
            }
        }
        let trsf = transformation3d_from_entity(actor, tp, cart, &local);
        if let Some(r2) = rep2 {
            if Some(r2) != old_sr {
                actor.prepare_units(old_sr, tp, &mut local);
            }
        }
        return trsf.filter(|t| t.form() != TrsfForm::Identity);
    }

    let (Some(a1), Some(a2), Some(r1), Some(r2)) = (ax1, ax2, rep1, rep2) else {
        return None;
    };
    compute_transformation(actor, a1, a2, r1, r2, tp, factors)
}

/// `StepToGeom::MakeAxis2Placement` via typed `StepGeom_Axis2Placement3d`.
pub(crate) fn axis_from_entity(
    actor: &ActorRead,
    tp: &TransientProcess,
    ent: EntityId,
    factors: &StepDataFactors,
) -> Option<GpAx2> {
    let ty = actor.type_name(tp, ent).to_ascii_uppercase();
    if !ty.contains("AXIS2_PLACEMENT") {
        return None;
    }
    let ax = typed_axis2(actor, tp, ent)?;
    axis2_from_step(&ax, factors)
}

/// `StepToGeom::MakeTransformation3d` via typed operator payload.
fn transformation3d_from_entity(
    actor: &ActorRead,
    tp: &TransientProcess,
    ent: EntityId,
    factors: &StepDataFactors,
) -> Option<GpTrsf> {
    let ty = actor.type_name(tp, ent).to_ascii_uppercase();
    if !ty.contains("CARTESIAN_TRANSFORMATION_OPERATOR") {
        return None;
    }
    let op = typed_cart_op(actor, tp, ent)?;
    trsf_from_step(&op, factors)
}

fn typed_axis2(
    actor: &ActorRead,
    tp: &TransientProcess,
    ent: EntityId,
) -> Option<std::sync::Arc<Axis2Placement3d>> {
    let model = tp.model().or_else(|| actor.model())?;
    let step = model.as_any().downcast_ref::<StepInterfaceModel>()?;
    step.geom_handle(ent)?.as_axis2_placement3d().cloned()
}

fn typed_cart_op(
    actor: &ActorRead,
    tp: &TransientProcess,
    ent: EntityId,
) -> Option<std::sync::Arc<CartesianTransformationOperator3d>> {
    let model = tp.model().or_else(|| actor.model())?;
    let step = model.as_any().downcast_ref::<StepInterfaceModel>()?;
    step.geom_handle(ent)?
        .as_cartesian_transformation_operator3d()
        .cloned()
}
