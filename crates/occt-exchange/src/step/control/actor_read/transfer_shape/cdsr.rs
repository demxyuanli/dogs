use super::*;

/// `TransferEntity(ContextDependentShapeRepresentation)` (`cxx:1271-1333`).
///
/// One NAUO-side representation only; apply `Trsf` or `Trsf.Inverted()` when
/// `CheckSRRReversesNAUO` reports a reversed relationship.
pub(super) fn transfer_cdsr(
    actor: &ActorRead,
    cdsr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    let (srr, pds) = cdsr_srr_and_pds(actor, tp, cdsr)?;
    let (rep1, rep2) = srr_rep12(actor, tp, srr).or_else(|| {
        // Graph order fallback when attributes are unavailable.
        let graph = tp.graph()?;
        let mut reps: Vec<EntityId> = Vec::new();
        let mut shareds = graph.shareds(srr);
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
        let r1 = *reps.first()?;
        let r2 = *reps.get(1).unwrap_or(&r1);
        Some((r1, r2))
    })?;

    let reversed = if let Some((relating, related)) = nauo_ends_from_pds(actor, tp, pds) {
        if let Some(graph) = tp.graph() {
            crate::step::construct::Assembly::check_srr_reverses_nauo(
                &graph, cdsr, related, relating, rep1, rep2,
            )
        } else {
            false
        }
    } else {
        // `cxx:188-193`: no NAUO on CDSR -> not reversed.
        false
    };
    if reversed {
        if let Some(b) = tp.find(srr) {
            b.add_warning("SRR reverses relation defined by NAUO; NAUO definition is taken");
        }
    }

    // `cxx:1286-1288`: `rep = SRRReversed ? Rep2 : Rep1`.
    let rep = if reversed { rep2 } else { rep1 };

    let iatrsf = actor.compute_srrwt(srr, tp, factors);

    let binder = if tp.find(rep).is_none() {
        // `cxx:1305`: `TransferEntity(rep, TP, theLocalFactors, isBound, false,
        // theProgress)` — the CDSR arm opens no scope of its own.
        transfer_shape_representation(actor, rep, tp, factors, false, the_progress)
    } else {
        tp.find(rep)
    };
    let Some(mut shape) = shape_result_from_binder(binder.as_deref()) else {
        // `cxx:1328-1329`: Nullify binder when the chosen rep has no shape.
        let empty = ShapeBinder::new().as_binder_handle();
        tp.bind(cdsr, empty);
        return None;
    };

    // `cxx:1314-1324`: ApplyTransformation with Trsf or Trsf.Inverted().
    if let Some(t) = iatrsf {
        if t.form() != occt_core::gp::TrsfForm::Identity {
            let apply = if reversed {
                t.inverted().ok()
            } else {
                Some(t)
            };
            if let Some(tr) = apply {
                // `ApplyTransformation` (`cxx:412-420`): `shape.Move(TopLoc_Location(Trsf))`,
                // i.e. a location, never a geometry bake. Baking here made every
                // assembly instance a distinct unlocated TShape, so the writer
                // could no longer recognise the repeated product (port 180
                // distinct solids vs OCCT 151 on Honda) and the written file
                // read back with one extra vertex.
                shape.move_location(&occt_core::toploc::TopLocLocation::from_transformation(&tr));
            }
        }
    }

    let out = shape_binder(shape);
    tp.bind(cdsr, out.clone());
    Some(out)
}
