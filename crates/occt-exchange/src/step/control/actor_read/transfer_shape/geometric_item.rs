use super::*;

/// `TransferEntity(GeometricRepresentationItem)` (`STEPControl_ActorRead.cxx:1773-1968`).
///
/// The `.cxx` opens `Message_ProgressScope aPS(theProgress, "Transfer stage",
/// isManifold ? 2 : 1)` (`:1815`), hands `aPS.Next()` to every
/// `myShapeBuilder.Init(...)` arm (`:1821`, `:1825` … `:1911`), checks
/// `aPS.UserBreak()` (`:1922`) and pays the ShapeFix pass with the second step
/// (`:1942`, `isManifold` only).
pub(super) fn transfer_geometric_item(
    actor: &ActorRead,
    ent: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    is_manifold: bool,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    // `cxx:1815`.
    let a_ps = occt_core::message::ProgressScope::new(
        the_progress,
        Some("Transfer stage"),
        if is_manifold { 2.0 } else { 1.0 },
        false,
    );
    // `cxx:1821`: `Message_ProgressRange aRange = aPS.Next()`.
    let a_range = a_ps.next_step();
    let binder = init_geometric_item(actor, ent, tp, factors, &a_range);

    // `cxx:1922-1925`: `if (aPS.UserBreak()) return shbinder;` - a null binder,
    // not bound to the entity.
    if a_ps.user_break() {
        return Some(crate::transfer_brep::ShapeBinder::new().as_binder_handle());
    }

    // `cxx:1942`: the second step of `aPS` pays for
    // `aShapeProcessor.ProcessShape(mappedShape, flags, aPS.Next())` when
    // `isManifold && aHasGeom`. That ShapeFix pass has no progress entry in this
    // port and the non-manifold path never runs it, so the step is left to the
    // scope destructor; only the `isManifold ? 2 : 1` max reflects the `.cxx`.
    binder
}

/// Builder init + binder bind shared by `TransferEntity(GeometricRepresentationItem)`
/// (`cxx:1821-1948`) and the `TransferEntity(FaceSurface)` residual
/// (`cxx:2097-2190`, which opens no `"Transfer stage"` scope of its own).
fn init_geometric_item(
    actor: &ActorRead,
    ent: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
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
    builder.init_geometric_item(file_id, &ty, &step.records, factors, the_progress);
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
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    // MappedItem: transfer mapped representation from shareds.
    let graph = tp.graph()?;
    let mut shareds = graph.shareds(ent);
    shareds.start();
    // `cxx:1992-1996`: `aPSRoot(theProgress, nullptr, 2)` then the mapped
    // representation is transferred with the same (now spent) range.
    let _a_ps_root = occt_core::message::ProgressScope::new(the_progress, None, 2.0, false);
    while shareds.more() {
        let sub = shareds.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if ty.contains("REPRESENTATION_MAP") || ty.contains("SHAPE_REPRESENTATION") {
            if let Some(b) = transfer_shape_representation(actor, sub, tp, factors, false, the_progress) {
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
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    // `TransferEntity(FaceSurface)` (`cxx:2097-2190`) is a `TranslateFace`
    // overload in OCCT and opens no progress scope; the port routes it through
    // the geometric-item builder, so the range is forwarded undivided.
    init_geometric_item(actor, ent, tp, factors, the_progress)
}
