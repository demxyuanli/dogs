use super::*;

/// ProductDefinition TransferEntity (`cxx:617-855`) — graph sharings walk.
pub(super) fn transfer_product_definition(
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

pub(super) fn collect_sdr_from_pds(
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

pub(super) fn collect_aspect_sdr(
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
