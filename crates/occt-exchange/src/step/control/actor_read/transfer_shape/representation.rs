use super::*;

pub(super) fn find_shape_repr_type(actor: &ActorRead, tp: &TransientProcess, start: EntityId) -> i32 {
    let ty = actor.type_name(tp, start).to_ascii_uppercase();
    if ty.contains("ADVANCED_BREP_SHAPE_REPRESENTATION") {
        2
    } else if ty.contains("MANIFOLD_SURFACE_SHAPE_REPRESENTATION") {
        3
    } else if ty.contains("GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION") {
        4
    } else if ty.contains("FACETED_BREP_SHAPE_REPRESENTATION") {
        5
    } else if ty.contains("EDGE_BASED_WIREFRAME_SHAPE_REPRESENTATION") {
        6
    } else if ty.contains("GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION") {
        7
    } else {
        8
    }
}

pub(super) fn used_representation(actor: &ActorRead, tp: &TransientProcess, sdr: EntityId) -> Option<EntityId> {
    let graph = tp.graph()?;
    let mut shareds = graph.shareds(sdr);
    shareds.start();
    while shareds.more() {
        let sub = shareds.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if ty.contains("SHAPE_REPRESENTATION") || ty.contains("REPRESENTATION") {
            return Some(sub);
        }
        shareds.next();
    }
    None
}

pub(super) fn transfer_shape_representation(
    actor: &ActorRead,
    sr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    use_trsf: bool,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    let mut local = *factors;
    actor.prepare_units(Some(sr), tp, &mut local);

    // `STEPControl_ActorRead.cxx:1022-1053`: ReadNonmanifold + NMSSR / I-DEAS.
    let is_nm_mode = Static::ival("read.step.nonmanifold") != 0
        || Static::cval("read.step.nonmanifold").eq_ignore_ascii_case("ON");
    let sr_ty = actor.type_name(tp, sr).to_ascii_uppercase();
    let mut is_manifold = true;
    if is_nm_mode && sr_ty.contains("NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION") {
        is_manifold = false;
    } else {
        // `cxx:1037-1041`: ReadIdeas && NM && IsIDEASCase.
        let read_ideas = Static::ival("read.step.ideas") != 0
            || Static::cval("read.step.ideas").eq_ignore_ascii_case("ON");
        if is_nm_mode && read_ideas && actor.nm_tool_mut().is_ideas_case() {
            is_manifold = false;
        }
    }
    {
        let mut nm = actor.nm_tool_mut();
        nm.clean_up();
        // `cxx:1053`: `SetActive(!isManifold && isNMMode)`.
        nm.set_active(!is_manifold && is_nm_mode);
    }

    let nb_tp_items = tp.nb_mapped();
    let graph = tp.graph()?;
    let bld = TopoBuilder::new();
    let mut parts: Vec<TopoShape> = Vec::new();
    // `cxx:1057-1058`:
    // `Message_ProgressScope aPSRoot(theProgress, "Sub-assembly", isManifold ? 1 : 2)`;
    // `Message_ProgressScope aPS(aPSRoot.Next(), "Transfer", nb)`.
    let a_ps_root = occt_core::message::ProgressScope::new(
        the_progress,
        Some("Sub-assembly"),
        if is_manifold { 1.0 } else { 2.0 },
        false,
    );
    let mut shareds = graph.shareds(sr);
    let nb = shareds.nb_entities();
    let a_ps = occt_core::message::ProgressScope::new(
        &a_ps_root.next_step(),
        Some("Transfer"),
        nb as f64,
        false,
    );
    shareds.start();
    // `cxx:1060`: `i <= nb && aPS.More()`.
    while shareds.more() {
        if !a_ps.more() {
            break;
        }
        // `cxx:1062`: `Message_ProgressRange aRange = aPS.Next()`.
        let a_range = a_ps.next_step();
        let item = shareds.value();
        let ty = actor.type_name(tp, item).to_ascii_uppercase();
        if ty.contains("AXIS2_PLACEMENT") {
            shareds.next();
            continue;
        }
        let binder = if tp.find(item).is_none() {
            // `cxx:1115`: `TransferShape(anitem, TP, aLocalFactors, isManifold,
            // false, aRange)`.
            actor.transfer_shape(item, tp, &local, is_manifold, use_trsf, &a_range)
        } else {
            tp.find(item)
        };
        if let Some(sh) = shape_result_from_binder(binder.as_deref()) {
            parts.push(sh);
        }
        shareds.next();
    }

    let mut shape = if parts.is_empty() {
        return None;
    } else if parts.len() == 1 {
        parts.pop().unwrap()
    } else {
        bld.make_compound_of(&parts).0
    };

    // `cxx:1136-1162`: NM ProcessShape with FixShape.NonManifold=1.
    if !is_manifold {
        // `cxx:1139`: `Message_ProgressScope aPS1(aPSRoot.Next(), "Process", 1)`.
        // `XSAlgo_ShapeProcessor::ProcessShape(comp, flags, aPS1.Next())`
        // (`cxx:1149-1150`) has no progress parameter in this port because
        // `ShapeProcess::Perform` is not a separate entry point here, so the
        // sub-range is created and released without a consumer.
        let a_ps1 =
            occt_core::message::ProgressScope::new(&a_ps_root.next_step(), Some("Process"), 1.0, false);
        let _a_ps1_range = a_ps1.next_step();
        let mut pmap = std::collections::HashMap::new();
        crate::xs_algo::ShapeProcessor::set_parameter(
            "FixShape.Tolerance3d",
            actor.precision().to_string(),
            true,
            &mut pmap,
        );
        crate::xs_algo::ShapeProcessor::set_parameter(
            "FixShape.MaxTolerance3d",
            actor.max_tol().to_string(),
            true,
            &mut pmap,
        );
        crate::xs_algo::ShapeProcessor::set_parameter(
            "FixShape.NonManifold",
            "1",
            true,
            &mut pmap,
        );
        let mut shape_processor = crate::xs_algo::ShapeProcessor::new(pmap);
        let ops = vec!["FixShape".to_string()];
        let fixed = shape_processor.process_shape(&shape, &ops);
        shape_processor.merge_transfer_info_tp(tp, nb_tp_items);
        if fixed.shape_type() == occt_topo::abs::ShapeType::Compound {
            shape = fixed;
        } else {
            shape = bld.make_compound_of(&[fixed]).0;
        }
        // `cxx:1166-1229`: I-DEAS open-shell close + reconstruct solids.
        let nm = actor.nm_tool_mut();
        shape = crate::step::control::actor_read::ideas_close::apply_ideas_close_and_reconstruct(&nm, &shape);
    }

    let binder = shape_binder(shape);
    tp.bind(sr, binder.clone());
    Some(binder)
}

/// `TransferEntity(ShapeRepresentationRelationship, …)` (`cxx:1337-1433`).
///
/// `nb_rep`: `0` transfers both Rep1 and Rep2 (`cxx:1356-1401`); `1` / `2`
/// transfer only that endpoint — set by `TransferRelatedSRR` as
/// `aNbRep = (theRep == Rep1) ? 2 : 1` (`cxx:2704-2705`).
pub(super) fn transfer_srr(
    actor: &ActorRead,
    srr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    nb_rep: i32,
    the_progress: &occt_core::message::ProgressRange,
) -> Option<BinderHandle> {
    let trsf = actor.compute_srrwt(srr, tp, factors);
    let (rep1, rep2) = match srr_rep12(actor, tp, srr) {
        Some(pair) => pair,
        None => {
            // Fallback: graph.shareds order when attributes are unavailable.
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
            (r1, r2)
        }
    };

    let bld = TopoBuilder::new();
    let mut children: Vec<TopoShape> = Vec::new();
    let mut one_result: Option<TopoShape> = None;
    // `cxx:1366`: `Message_ProgressScope aPS(theProgress, nullptr, 2)`.
    let a_ps = occt_core::message::ProgressScope::new(the_progress, None, 2.0, false);
    for i in 1..=2i32 {
        if !a_ps.more() {
            break;
        }
        // `cxx:1369`: `Message_ProgressRange aRange = aPS.Next()` is taken
        // before the `nbrep` filter at `cxx:1370`.
        let a_range = a_ps.next_step();
        if nb_rep != 0 && nb_rep != i {
            continue;
        }
        let rep = if i == 1 { rep1 } else { rep2 };
        let binder = if tp.find(rep).is_none() {
            // `cxx:1374`: `TransferEntity(rep, TP, theLocalFactors, isBound,
            // theUseTrsf, aRange)`.
            transfer_shape_representation(actor, rep, tp, factors, false, &a_range)
        } else {
            tp.find(rep)
        };
        if let Some(sh) = shape_result_from_binder(binder.as_deref()) {
            one_result = Some(sh.clone());
            children.push(sh);
        }
    }
    if children.is_empty() {
        return None;
    }
    let mut shape = if children.len() == 1 {
        one_result.unwrap()
    } else {
        bld.make_compound_of(&children).0
    };
    // `ApplyTransformation(OneResult|Cund, Trsf)` (`cxx:1408-1417`): a location,
    // as in the CDSR arm above (`cxx:412-420`).
    if let Some(t) = trsf {
        if t.form() != occt_core::gp::TrsfForm::Identity {
            shape.move_location(&occt_core::toploc::TopLocLocation::from_transformation(&t));
        }
    }
    let binder = shape_binder(shape);
    tp.bind(srr, binder.clone());
    Some(binder)
}

/// `TransferRelatedSRR` (`cxx:2679-2728`) — drives its own `thePS.More()` gate
/// (`cxx:2692`) and takes one step per related relationship (`cxx:2705`, `:2712`).
pub(super) fn transfer_related_srr(
    actor: &ActorRead,
    tp: &TransientProcess,
    rep: EntityId,
    use_trsf: bool,
    factors: &StepDataFactors,
    compound: &mut TopoShape,
    the_ps: &occt_core::message::ProgressScope,
) -> Option<TopoShape> {
    let graph = tp.graph()?;
    let bld = TopoBuilder::new();
    let mut last: Option<TopoShape> = None;
    let read_cgrr = Static::cval("read.step.constructivegeom.relationship")
        .eq_ignore_ascii_case("ON")
        || Static::ival("read.step.constructivegeom.relationship") == 1;
    let mut sharings = graph.sharings(rep);
    sharings.start();
    while sharings.more() && the_ps.more() {
        let sub = sharings.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        // Only RepresentationRelationship subtypes (`cxx:2695-2698`).
        if !ty.contains("REPRESENTATION_RELATIONSHIP")
            && !ty.contains("MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP")
        {
            sharings.next();
            continue;
        }
        let binder = if ty.contains("SHAPE_REPRESENTATION_RELATIONSHIP") {
            // `cxx:2704-2705`: `aNbRep = (theRep == aSRR->Rep1()) ? 2 : 1`.
            let nb_rep = match srr_rep12(actor, tp, sub) {
                Some((r1, _)) if r1 == rep => 2,
                Some(_) => 1,
                None => 0,
            };
            transfer_srr(actor, sub, tp, factors, nb_rep, &the_ps.next_step())
        } else if ty.contains("MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP") {
            transfer_mdadr(actor, sub, tp, factors, &the_ps.next_step())
        } else if read_cgrr
            && ty.contains("CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP")
        {
            let _ = use_trsf;
            transfer_cgrr(actor, sub, tp, factors)
        } else {
            None
        };
        if let Some(b) = binder {
            if let Some(sh) = shape_result_from_binder(Some(b.as_ref())) {
                bld.add(compound, &sh);
                last = Some(sh);
            }
        }
        sharings.next();
    }
    last
}
