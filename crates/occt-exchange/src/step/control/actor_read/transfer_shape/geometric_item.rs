use super::*;

pub(super) fn transfer_geometric_item(
    actor: &ActorRead,
    ent: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    _is_manifold: bool,
) -> Option<BinderHandle> {
    // `TransferEntity(GeometricRepresentationItem)` (`cxx:1773-1968`):
    // StepToTopoDS_Builder Init by kind, then ShapeBinder.
    if let Some(existing) = tp.find(ent) {
        if existing.has_result() {
            return Some(existing);
        }
    }

    let model = tp.model().or_else(|| actor.model())?;
    let step = model
        .as_any()
        .downcast_ref::<crate::step::step_model::StepInterfaceModel>()?;
    let file_id = step.file_id(ent)?;
    let ty = actor.type_name(tp, ent);

    let mut builder = crate::step::step_to_topo_ds::Builder::new();
    builder.set_precision(actor.precision());
    builder.set_max_tol(actor.max_tol());
    // `ActorRead.cxx:1837-1843`: ShellBasedSurfaceModel Init receives myNMTool
    // by reference so TranslateShell RI / I-DEAS binds persist on the actor.
    let ty_up = ty.to_ascii_uppercase();
    let share_nm = ty_up.contains("SHELL_BASED_SURFACE_MODEL");
    if share_nm {
        builder.set_nm_tool(actor.nm_tool_mut().clone());
    }
    builder.init_geometric_item(file_id, &ty, &step.records, factors);
    if share_nm {
        if let Some(nm) = builder.take_nm_tool() {
            *actor.nm_tool_mut() = nm;
        }
    }

    // `ActorRead.cxx:1947-1967`: ShapeBinder from Builder value when done;
    // otherwise empty ShapeBinder (no invented residual warning).
    let binder = builder.to_shape_binder().as_binder_handle();
    tp.bind(ent, binder.clone());
    Some(binder)
}

pub(super) fn transfer_mapped_item(
    actor: &ActorRead,
    ent: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
) -> Option<BinderHandle> {
    // MappedItem: transfer mapped representation from shareds.
    let graph = tp.graph()?;
    let mut shareds = graph.shareds(ent);
    shareds.start();
    while shareds.more() {
        let sub = shareds.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if ty.contains("REPRESENTATION_MAP") || ty.contains("SHAPE_REPRESENTATION") {
            if let Some(b) = transfer_shape_representation(actor, sub, tp, factors, false) {
                tp.bind(ent, b.clone());
                return Some(b);
            }
        }
        shareds.next();
    }
    None
}

pub(super) fn transfer_face_surface(
    actor: &ActorRead,
    ent: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
) -> Option<BinderHandle> {
    transfer_geometric_item(actor, ent, tp, factors, true)
}
