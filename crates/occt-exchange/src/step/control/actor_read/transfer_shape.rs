//! `STEPControl_ActorRead::TransferShape` (`STEPControl_ActorRead.cxx:2179-2278`).

use occt_topo::builder::TopoBuilder;
use occt_topo::shape::TopoShape;

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Static;
use crate::transfer::binder::BinderHandle;
use crate::transfer::process::TransientProcess;
use crate::transfer_brep::{shape_result_from_binder, ShapeBinder};

use crate::step::control::write_params::StepDataFactors;
use crate::step::step_model::StepInterfaceModel;
use crate::step::transfer::parse_ref;

use super::units::representation_context_file_id;
use super::ActorRead;

/// `ShapeRepresentationRelationship` Rep1 / Rep2 entity slots
/// (`StepRepr_ShapeRepresentationRelationship::Rep1/Rep2`).
///
/// Complex SRRWT instances keep Rep1/Rep2 on the
/// `REPRESENTATION_RELATIONSHIP` member (`entity_parse` leaves `type_name`
/// empty and fills `members`).
fn srr_rep12(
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
fn cdsr_srr_and_pds(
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
fn nauo_ends_from_pds(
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

fn nauo_relating_related(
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
fn needs_prepare_units_for_context(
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

/// `TransferShape` (`cxx:2179-2278`).
pub(crate) fn transfer_shape(
    actor: &ActorRead,
    start: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    is_manifold: bool,
    use_trsf: bool,
) -> Option<BinderHandle> {
    if start <= 0 {
        return None;
    }
    let ty = actor.type_name(tp, start).to_ascii_uppercase();
    if ty.is_empty() {
        return None;
    }

    let prod_mode = Static::cval("read.step.product.mode").eq_ignore_ascii_case("ON")
        || Static::ival("read.step.product.mode") != 0;

    // ShapeDefinitionRepresentation when ProductMode != ON (`cxx:2208-2212`).
    if !prod_mode && ty.contains("SHAPE_DEFINITION_REPRESENTATION") {
        return old_way(actor, start, tp, factors);
    }

    if is_product_definition(&ty) {
        return transfer_product_definition(actor, start, tp, factors, use_trsf);
    }
    if ty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
        return transfer_nauo(actor, start, tp, factors);
    }
    if ty.contains("SHAPE_REPRESENTATION")
        && !ty.contains("RELATIONSHIP")
        && !ty.contains("CONTEXT_DEPENDENT")
    {
        return transfer_shape_representation(actor, start, tp, factors, use_trsf);
    }
    if ty.contains("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION") {
        return transfer_cdsr(actor, start, tp, factors);
    }
    if ty.contains("SHAPE_REPRESENTATION_RELATIONSHIP") {
        // Direct TransferEntity(SRR): nbrep defaults to 0 (both reps).
        return transfer_srr(actor, start, tp, factors, 0);
    }
    if is_geometric_item(&ty) {
        return transfer_geometric_item(actor, start, tp, factors, is_manifold);
    }
    if ty.contains("MAPPED_ITEM") {
        return transfer_mapped_item(actor, start, tp, factors);
    }
    if ty.contains("FACE_SURFACE") || ty.contains("ADVANCED_FACE") {
        return transfer_face_surface(actor, start, tp, factors);
    }

    None
}

fn is_product_definition(ty: &str) -> bool {
    ty == "PRODUCT_DEFINITION"
        || (ty.starts_with("PRODUCT_DEFINITION")
            && !ty.contains("SHAPE")
            && !ty.contains("RELATIONSHIP")
            && !ty.contains("CONTEXT"))
}

fn is_geometric_item(ty: &str) -> bool {
    const KINDS: &[&str] = &[
        "FACETED_BREP",
        "BREP_WITH_VOIDS",
        "MANIFOLD_SOLID_BREP",
        "SHELL_BASED_SURFACE_MODEL",
        "FACETED_BREP_AND_BREP_WITH_VOIDS",
        "GEOMETRIC_SET",
        "GEOMETRIC_CURVE_SET",
        "EDGE_BASED_WIREFRAME_MODEL",
        "FACE_BASED_SURFACE_MODEL",
        "TESSELLATED_",
    ];
    KINDS.iter().any(|k| ty.contains(k))
}

fn shape_binder(shape: TopoShape) -> BinderHandle {
    ShapeBinder::with_shape(shape).as_binder_handle()
}

/// ProductDefinition TransferEntity (`cxx:617-855`) — graph sharings walk.
fn transfer_product_definition(
    actor: &ActorRead,
    pd: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    use_trsf: bool,
) -> Option<BinderHandle> {
    let graph = tp.graph()?;
    let mut list_sdr: Vec<EntityId> = Vec::new();
    let mut list_nauo: Vec<EntityId> = Vec::new();
    let mut list_aspect: Vec<EntityId> = Vec::new();

    let mut sharings = graph.sharings(pd);
    sharings.start();
    while sharings.more() {
        let sub = sharings.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if ty.contains("PRODUCT_DEFINITION_SHAPE") {
            collect_sdr_from_pds(actor, tp, sub, &mut list_sdr, &mut list_nauo, &mut list_aspect);
        } else if ty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
            list_nauo.push(sub);
        }
        sharings.next();
    }

    let read_sa = Static::ival("read.step.shape.aspect") != 0
        || Static::cval("read.step.shape.aspect").eq_ignore_ascii_case("ON");
    if !read_sa {
        list_aspect.clear();
    }
    let nb_not_aspect = list_sdr.len();
    list_sdr.extend(list_aspect);

    // Enum values from `STEPControl_Controller.cxx:142-148`:
    // `all=1, assembly=2, structure=3, shape=4`. "assembly" is *structure with
    // the shapes of the final parts* (2) and "structure" is *only the structure*
    // (3); they were swapped here, which inverted the two levels.
    let read_assembly = match Static::cval("read.step.assembly.level").to_ascii_lowercase().as_str()
    {
        "assembly" => 2,
        "structure" => 3,
        "shape" => 4,
        _ => Static::ival("read.step.assembly.level").max(1),
    };
    if read_assembly == 3 || (read_assembly == 2 && !list_nauo.is_empty()) {
        list_sdr.clear();
    } else if read_assembly == 4 {
        list_nauo.clear();
    }

    if list_sdr.is_empty() && list_nauo.is_empty() {
        return None;
    }

    let bld = TopoBuilder::new();
    let mut compound = bld.make_compound_of(&[]).0;
    let mut result1: Option<TopoShape> = None;
    let mut nb_components = 0i32;

    for nauo in &list_nauo {
        let binder = if tp.find(*nauo).is_none() {
            transfer_nauo(actor, *nauo, tp, factors)
        } else {
            tp.find(*nauo)
        };
        if let Some(sh) = shape_result_from_binder(binder.as_deref()) {
            result1 = Some(sh.clone());
            bld.add(&mut compound, &sh);
            nb_components += 1;
        }
    }

    let read_srr = Static::cval("read.step.shape.relationship").eq_ignore_ascii_case("ON")
        || Static::ival("read.step.shape.relationship") != 0;

    for (i, sdr) in list_sdr.iter().enumerate() {
        let rep = used_representation(actor, tp, *sdr);
        let Some(rep) = rep else {
            continue;
        };
        let use_this_trsf = use_trsf && i < nb_not_aspect;
        let binder = if tp.find(rep).is_none() {
            transfer_shape_representation(actor, rep, tp, factors, use_this_trsf)
        } else {
            tp.find(rep)
        };
        if i >= nb_not_aspect {
            // Aspect already bound — skip hybrid SA path when bound (`cxx:791-794`).
            if binder.as_ref().is_some_and(|b| b.has_result()) {
                continue;
            }
        }
        if let Some(sh) = shape_result_from_binder(binder.as_deref()) {
            result1 = Some(sh.clone());
            bld.add(&mut compound, &sh);
        }
        if read_srr && i < nb_not_aspect {
            if let Some(new_r) =
                transfer_related_srr(actor, tp, rep, use_this_trsf, factors, &mut compound)
            {
                result1 = Some(new_r);
            }
        }
    }

    let children = occt_topo::topo_tools::children_keep_orientation(&compound);
    let shbinder = if (children.len() as i32 - nb_components) == 1 && nb_components == 0 {
        shape_binder(result1.unwrap_or(compound))
    } else {
        shape_binder(compound)
    };
    tp.bind(pd, shbinder.clone());
    Some(shbinder)
}

fn collect_sdr_from_pds(
    actor: &ActorRead,
    tp: &TransientProcess,
    pds: EntityId,
    list_sdr: &mut Vec<EntityId>,
    list_nauo: &mut Vec<EntityId>,
    list_aspect: &mut Vec<EntityId>,
) {
    let Some(graph) = tp.graph() else {
        return;
    };
    let ics = match Static::cval("read.step.shape.repr").to_ascii_lowercase().as_str() {
        "all" => 1,
        "abrepsolid" => 2,
        "manifoldsurface" => 3,
        "geometricallyboundedsurface" => 4,
        "facetedbrep" => 5,
        "edgebasedwireframe" => 6,
        "geometricallyboundedwireframe" => 7,
        _ => Static::ival("read.step.shape.repr").max(1),
    };
    let mut delta = 100i32;
    let nb0 = list_sdr.len();

    let mut sharings = graph.sharings(pds);
    sharings.start();
    while sharings.more() {
        let sub = sharings.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if ty.contains("SHAPE_DEFINITION_REPRESENTATION") {
            if ics == 1 {
                list_sdr.push(sub);
            } else {
                // `cxx`: UsedRepresentation only — no invented SDR-as-rep fallback.
                let Some(rep) = used_representation(actor, tp, sub) else {
                    sharings.next();
                    continue;
                };
                let i_diff = (find_shape_repr_type(actor, tp, rep) - ics).abs();
                if i_diff < delta {
                    list_sdr.truncate(nb0);
                    delta = i_diff;
                }
                if i_diff <= delta {
                    list_sdr.push(sub);
                }
            }
        } else if ty.contains("SHAPE_ASPECT") {
            // getListSDR residual — collect SDR via property_definition sharings.
            collect_aspect_sdr(actor, tp, sub, list_aspect);
        } else if ty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE") {
            list_nauo.push(sub);
        }
        sharings.next();
    }
}

fn collect_aspect_sdr(
    actor: &ActorRead,
    tp: &TransientProcess,
    sa: EntityId,
    list: &mut Vec<EntityId>,
) {
    let ty = actor.type_name(tp, sa).to_ascii_uppercase();
    if ty.contains("DATUM_FEATURE") {
        return;
    }
    let Some(graph) = tp.graph() else {
        return;
    };
    let mut sharings = graph.sharings(sa);
    sharings.start();
    while sharings.more() {
        let sub = sharings.value();
        let sty = actor.type_name(tp, sub).to_ascii_uppercase();
        if sty.contains("GEOMETRIC_TOLERANCE") {
            return;
        }
        sharings.next();
    }
    let mut sharings = graph.sharings(sa);
    sharings.start();
    while sharings.more() {
        let prop = sharings.value();
        let pty = actor.type_name(tp, prop).to_ascii_uppercase();
        if !pty.contains("PROPERTY_DEFINITION") {
            sharings.next();
            continue;
        }
        if let Some(g2) = tp.graph() {
            let mut s2 = g2.sharings(prop);
            s2.start();
            while s2.more() {
                let sdr = s2.value();
                if actor
                    .type_name(tp, sdr)
                    .to_ascii_uppercase()
                    .contains("SHAPE_DEFINITION_REPRESENTATION")
                {
                    list.push(sdr);
                }
                s2.next();
            }
        }
        sharings.next();
    }
}

fn find_shape_repr_type(actor: &ActorRead, tp: &TransientProcess, start: EntityId) -> i32 {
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

fn used_representation(actor: &ActorRead, tp: &TransientProcess, sdr: EntityId) -> Option<EntityId> {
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

fn transfer_nauo(
    actor: &ActorRead,
    nauo: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
) -> Option<BinderHandle> {
    // Find related ProductDefinition via shareds and transfer it.
    let graph = tp.graph()?;
    let mut shareds = graph.shareds(nauo);
    shareds.start();
    while shareds.more() {
        let sub = shareds.value();
        let ty = actor.type_name(tp, sub).to_ascii_uppercase();
        if is_product_definition(&ty) {
            let binder = if tp.find(sub).is_none() {
                transfer_product_definition(actor, sub, tp, factors, false)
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

fn transfer_shape_representation(
    actor: &ActorRead,
    sr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    use_trsf: bool,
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
    let mut shareds = graph.shareds(sr);
    shareds.start();
    while shareds.more() {
        let item = shareds.value();
        let ty = actor.type_name(tp, item).to_ascii_uppercase();
        if ty.contains("AXIS2_PLACEMENT") {
            shareds.next();
            continue;
        }
        let binder = if tp.find(item).is_none() {
            // `cxx:1115`: `TransferShape(anitem, ..., isManifold, ...)`.
            actor.transfer_shape(item, tp, &local, is_manifold, use_trsf)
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
        shape = super::ideas_close::apply_ideas_close_and_reconstruct(&nm, &shape);
    }

    let binder = shape_binder(shape);
    tp.bind(sr, binder.clone());
    Some(binder)
}

/// `TransferEntity(ContextDependentShapeRepresentation)` (`cxx:1271-1333`).
///
/// One NAUO-side representation only; apply `Trsf` or `Trsf.Inverted()` when
/// `CheckSRRReversesNAUO` reports a reversed relationship.
fn transfer_cdsr(
    actor: &ActorRead,
    cdsr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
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
        transfer_shape_representation(actor, rep, tp, factors, false)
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

/// `TransferEntity(ShapeRepresentationRelationship, …)` (`cxx:1337-1433`).
///
/// `nb_rep`: `0` transfers both Rep1 and Rep2 (`cxx:1356-1401`); `1` / `2`
/// transfer only that endpoint — set by `TransferRelatedSRR` as
/// `aNbRep = (theRep == Rep1) ? 2 : 1` (`cxx:2704-2705`).
fn transfer_srr(
    actor: &ActorRead,
    srr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
    nb_rep: i32,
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
    for i in 1..=2i32 {
        if nb_rep != 0 && nb_rep != i {
            continue;
        }
        let rep = if i == 1 { rep1 } else { rep2 };
        let binder = if tp.find(rep).is_none() {
            transfer_shape_representation(actor, rep, tp, factors, false)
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

fn transfer_geometric_item(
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

fn transfer_mapped_item(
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

fn transfer_face_surface(
    actor: &ActorRead,
    ent: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
) -> Option<BinderHandle> {
    transfer_geometric_item(actor, ent, tp, factors, true)
}

/// `TransferRelatedSRR` (`cxx:2679-2728`).
fn transfer_related_srr(
    actor: &ActorRead,
    tp: &TransientProcess,
    rep: EntityId,
    use_trsf: bool,
    factors: &StepDataFactors,
    compound: &mut TopoShape,
) -> Option<TopoShape> {
    let graph = tp.graph()?;
    let bld = TopoBuilder::new();
    let mut last: Option<TopoShape> = None;
    let read_cgrr = Static::cval("read.step.constructivegeom.relationship")
        .eq_ignore_ascii_case("ON")
        || Static::ival("read.step.constructivegeom.relationship") == 1;
    let mut sharings = graph.sharings(rep);
    sharings.start();
    while sharings.more() {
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
            transfer_srr(actor, sub, tp, factors, nb_rep)
        } else if ty.contains("MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP") {
            transfer_mdadr(actor, sub, tp, factors)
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

/// `TransferEntity(MechanicalDesignAndDraughtingRelationship)` (`cxx:1507-1572`).
fn transfer_mdadr(
    actor: &ActorRead,
    mdadr: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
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

    for a_repr in reps.into_iter().take(2) {
        // `aRepr->ContextOfItems() != mySRContext->ContextOfItems()` (`cxx:1536`).
        if needs_prepare_units_for_context(actor, tp, old_sr, a_repr) {
            actor.prepare_units(Some(a_repr), tp, &mut local);
            reset_units = true;
        }
        let binder = if tp.find(a_repr).is_none() {
            let ty = actor.type_name(tp, a_repr).to_ascii_uppercase();
            if ty.contains("SHAPE_REPRESENTATION") {
                transfer_shape_representation(actor, a_repr, tp, &local, false)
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
fn transfer_cgrr(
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
                if let Some(ax2) = super::transform::axis_from_entity(actor, tp, item, &local) {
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

fn old_way(
    actor: &ActorRead,
    start: EntityId,
    tp: &TransientProcess,
    factors: &StepDataFactors,
) -> Option<BinderHandle> {
    // OldWay SDR path (`cxx:1636+`) — transfer UsedRepresentation.
    let rep = used_representation(actor, tp, start)?;
    transfer_shape_representation(actor, rep, tp, factors, false)
}
