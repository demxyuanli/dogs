use super::*;

/// `TransferEntity(MechanicalDesignAndDraughtingRelationship)` (`cxx:1507-1572`).
pub(super) fn transfer_mdadr(
    actor: &ActorRead,
    mdadr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    let graph = tp.graph()?;
    let old_sr = actor.sr_context();
    let mut local = *factors;
    let mut reset_units = false;
    let bld = TopoBuilder::new();
    let mut parts: Vec<TopoShape> = Vec::new();

    let mut reps: Vec<EntityId> = Vec::new();
    let mut shareds = graph.shareds(mdadr);
    shareds.start();
    while shareds.more() {
        let sub = shareds.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if ty.contains("SHAPE_REPRESENTATION")
            || (ty.contains("REPRESENTATION")
                && !ty.contains("RELATIONSHIP")
                && !ty.contains("CONTEXT"))
        {
            reps.push(sub);
        }
        shareds.next();
    }

    // `cxx:1526`: `Message_ProgressScope aPS(theProgress, nullptr, 2)`.
    let a_ps = occt_core::message::ProgressScope::new(the_progress, None, 2.0, false);
    for a_repr in reps.into_iter().take(2) {
        // `cxx:1529`: `Message_ProgressRange aRange = aPS.Next()` (no `More()`
        // gate in the C++ loop; an exhausted scope yields an inactive range).
        let a_range = a_ps.next_step();
        // `aRepr->ContextOfItems() != mySRContext->ContextOfItems()` (`cxx:1536`).
        if needs_prepare_units_for_context(actor, tp, old_sr, a_repr) {
            actor.prepare_units(Some(a_repr), tp, &mut local);
            reset_units = true;
        }
        let binder = if tp.find(a_repr).is_none() {
            let ty = actor.type_name(tp, a_repr).to_ascii_uppercase();
            if ty.contains("SHAPE_REPRESENTATION") {
                // `cxx:1549`: `TransferEntity(aShapeRepr, theTP, theLocalFactors,
                // isBound, false, aRange)`.
                transfer_shape_representation(actor, a_repr, tp, &local, false, &a_range)
            } else {
                None
            }
        } else {
            tp.find(a_repr)
        };
        if let Some(sh) = shape_result_from_binder(binder.as_deref()) {
            parts.push(sh);
        }
    }

    actor.set_sr_context(old_sr);
    if old_sr.is_none() || reset_units {
        actor.prepare_units(old_sr, tp, &mut local);
    }

    if parts.is_empty() {
        return None;
    }
    let shape = if parts.len() == 1 {
        parts.pop().unwrap()
    } else {
        bld.make_compound_of(&parts).0
    };
    let binder = shape_binder(shape);
    tp.bind(mdadr, binder.clone());
    Some(binder)
}

/// `TransferEntity(ConstructiveGeometryRepresentationRelationship)` (`cxx:1437-1502`).
pub(super) fn transfer_cgrr(
    actor: &ActorRead,
    cgrr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
) -> Option<BinderHandle> {
    use occt_core::gp::{GpAx3, GpPln};
    use occt_core::CONFUSION;
    use occt_geom::GeomPlane;
    use occt_topo::brep_lib_make_face::make_face_from_surface;

    let graph = tp.graph()?;
    let old_sr = actor.sr_context();
    let mut local = *factors;
    let mut reset_units = false;
    let bld = TopoBuilder::new();
    let mut parts: Vec<TopoShape> = Vec::new();

    let mut creps: Vec<EntityId> = Vec::new();
    let mut shareds = graph.shareds(cgrr);
    shareds.start();
    while shareds.more() {
        let sub = shareds.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if ty.contains("CONSTRUCTIVE_GEOMETRY_REPRESENTATION")
            || (ty.contains("REPRESENTATION")
                && !ty.contains("RELATIONSHIP")
                && !ty.contains("CONTEXT"))
        {
            creps.push(sub);
        }
        shareds.next();
    }

    for a_crepr in creps.into_iter().take(2) {
        // `aCRepr->ContextOfItems() != mySRContext->ContextOfItems()` (`cxx:1463`).
        if needs_prepare_units_for_context(actor, tp, old_sr, a_crepr) {
            actor.prepare_units(Some(a_crepr), tp, &mut local);
            reset_units = true;
        }
        let mut items = graph.shareds(a_crepr);
        items.start();
        while items.more() {
            let item = items.value();
            let ity = actor.type_name(tp, item).to_ascii_uppercase();
            if ity.contains("AXIS2_PLACEMENT") {
                if let Some(ax2) = crate::step::control::actor_read::transform::axis_from_entity(actor, tp, item, &local) {
                    let plane = GeomPlane::new(GpPln::new(GpAx3::from_ax2(&ax2)));
                    let face: TopoShape =
                        make_face_from_surface(std::sync::Arc::new(plane), CONFUSION).into();
                    let axisbinder = shape_binder(face.clone());
                    tp.bind(item, axisbinder);
                    parts.push(face);
                }
            }
            items.next();
        }
    }

    actor.set_sr_context(old_sr);
    if old_sr.is_none() || reset_units {
        actor.prepare_units(old_sr, tp, &mut local);
    }

    if parts.is_empty() {
        return None;
    }
    let shape = if parts.len() == 1 {
        parts.pop().unwrap()
    } else {
        bld.make_compound_of(&parts).0
    };
    let binder = shape_binder(shape);
    tp.bind(cgrr, binder.clone());
    Some(binder)
}

pub(super) fn old_way(
    actor: &ActorRead,
    start: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    // OldWay SDR path (`cxx:1636+`) — transfer UsedRepresentation.
    let rep = used_representation(actor, tp, start)?;
    // `cxx:1663`: `Message_ProgressScope aPSRoot(theProgress, nullptr, 2)`
    // and `cxx:1673-1675`: `aRange = aPSRoot.Next(); Transferring(rep, aRange)`.
    let a_ps_root =
        occt_core::message::ProgressScope::new(the_progress, None, 2.0, false);
    transfer_shape_representation(actor, rep, tp, factors, false, &a_ps_root.next_step())
}
