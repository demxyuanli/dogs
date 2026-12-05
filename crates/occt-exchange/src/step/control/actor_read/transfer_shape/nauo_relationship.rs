use super::*;

/// `ShapeRepresentationRelationship` Rep1 / Rep2 entity slots
/// (`StepRepr_ShapeRepresentationRelationship::Rep1/Rep2`).
///
/// Complex SRRWT instances keep Rep1/Rep2 on the
/// `REPRESENTATION_RELATIONSHIP` member (`entity_parse` leaves `type_name`
/// empty and fills `members`).
pub(super) fn srr_rep12(
    actor: &ActorRead,
    tp: &TransientProcess,
    srr: EntityId,
) -> Option<(EntityId, EntityId)> {
    let model = tp.model().or_else(|| actor.model())?;
    let step = model.as_any().downcast_ref::<StepInterfaceModel>()?;
    let fid = step.file_id(srr)?;
    let rec = step.records.get(&fid)?;
    let (r1, r2) = if !rec.members.is_empty() {
        let (_, args) = rec
            .members
            .iter()
            .find(|(n, _)| n == "REPRESENTATION_RELATIONSHIP")?;
        (parse_ref(args.get(2)?)?, parse_ref(args.get(3)?)?)
    } else {
        (parse_ref(rec.args.get(2)?)?, parse_ref(rec.args.get(3)?)?)
    };
    Some((step.slot_of(r1)?, step.slot_of(r2)?))
}

/// CDSR `RepresentationRelation` / `RepresentedProductRelation`
/// (`StepShape_ContextDependentShapeRepresentation`: args SRR, PDS).
pub(super) fn cdsr_srr_and_pds(
    actor: &ActorRead,
    tp: &TransientProcess,
    cdsr: EntityId,
) -> Option<(EntityId, EntityId)> {
    let model = tp.model().or_else(|| actor.model())?;
    let step = model.as_any().downcast_ref::<StepInterfaceModel>()?;
    let fid = step.file_id(cdsr)?;
    let rec = step.records.get(&fid)?;
    let srr = parse_ref(rec.args.first()?)?;
    let pds = parse_ref(rec.args.get(1)?)?;
    Some((step.slot_of(srr)?, step.slot_of(pds)?))
}

/// NAUO relating / related ProductDefinition ends from a PDS that wraps the
/// NAUO (`CDSR->RepresentedProductRelation()->Definition()`).
pub(super) fn nauo_ends_from_pds(
    actor: &ActorRead,
    tp: &TransientProcess,
    pds: EntityId,
) -> Option<(EntityId, EntityId)> {
    let model = tp.model().or_else(|| actor.model())?;
    let step = model.as_any().downcast_ref::<StepInterfaceModel>()?;
    let graph = tp.graph()?;

    // Prefer the PDS definition attribute when it is a NAUO.
    if let Some(fid) = step.file_id(pds) {
        if let Some(rec) = step.records.get(&fid) {
            if let Some(def) = rec.args.get(2).and_then(|a| parse_ref(a)) {
                if let Some(nauo_slot) = step.slot_of(def) {
                    let ty = actor.type_name(tp, nauo_slot).to_ascii_uppercase();
                    if ty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
                        return nauo_relating_related(actor, tp, nauo_slot);
                    }
                }
            }
        }
    }

    // Fallback: NAUO among PDS shareds (select_instances path).
    let mut shareds = graph.shareds(pds);
    shareds.start();
    while shareds.more() {
        let sub = shareds.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if ty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
            return nauo_relating_related(actor, tp, sub);
        }
        shareds.next();
    }
    None
}

pub(super) fn nauo_relating_related(
    actor: &ActorRead,
    tp: &TransientProcess,
    nauo: EntityId,
) -> Option<(EntityId, EntityId)> {
    let model = tp.model().or_else(|| actor.model())?;
    let step = model.as_any().downcast_ref::<StepInterfaceModel>()?;
    let fid = step.file_id(nauo)?;
    let rec = step.records.get(&fid)?;
    // NAUO: name, description, id, relating_pd, related_pd
    let relating = parse_ref(rec.args.get(3)?)?;
    let related = parse_ref(rec.args.get(4)?)?;
    Some((step.slot_of(relating)?, step.slot_of(related)?))
}

/// `mySRContext.IsNull() || aRepr->ContextOfItems() != mySRContext->ContextOfItems()`
/// (`STEPControl_ActorRead.cxx:1463`, `cxx:1536`).
pub(super) fn needs_prepare_units_for_context(
    actor: &ActorRead,
    tp: &TransientProcess,
    old_sr: Option<EntityId>,
    a_repr: EntityId,
) -> bool {
    let Some(old) = old_sr else {
        return true;
    };
    let Some(model) = tp.model().or_else(|| actor.model()) else {
        return old != a_repr;
    };
    let Some(step) = model.as_any().downcast_ref::<StepInterfaceModel>() else {
        return old != a_repr;
    };
    let Some(new_fid) = step.file_id(a_repr) else {
        return old != a_repr;
    };
    let Some(old_fid) = step.file_id(old) else {
        return old != a_repr;
    };
    let Some(new_rec) = step.records.get(&new_fid) else {
        return old != a_repr;
    };
    let Some(old_rec) = step.records.get(&old_fid) else {
        return old != a_repr;
    };
    representation_context_file_id(new_rec) != representation_context_file_id(old_rec)
}

pub(super) fn transfer_nauo(
    actor: &ActorRead,
    nauo: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    // `cxx:938`: `Message_ProgressScope aPS(theProgress, nullptr, 2)`; step 1 is
    // the ProductDefinition arm, step 2 belongs to the SRR fallback arm
    // (`cxx:970`), which is not ported (see `mod.rs` note).
    let a_ps = occt_core::message::ProgressScope::new(the_progress, None, 2.0, false);
    // Find related ProductDefinition via shareds and transfer it.
    let graph = tp.graph()?;
    let mut shareds = graph.shareds(nauo);
    shareds.start();
    while shareds.more() {
        let sub = shareds.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if is_product_definition(&ty) {
            let binder = if tp.find(sub).is_none() {
                // `cxx:945`: `TransferEntity(PD, TP, theLocalFactors, false, aPS.Next())`.
                transfer_product_definition(actor, sub, tp, factors, false, &a_ps.next_step())
            } else {
                tp.find(sub)
            };
            if let Some(b) = binder {
                tp.bind(nauo, b.clone());
                return Some(b);
            }
        }
        shareds.next();
    }
    None
}
