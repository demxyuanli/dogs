//! `STEPControl_ActorWrite::TransferShape` (`ActorWrite.cxx:778-1721`).

use std::sync::Arc;

use occt_core::message::{ProgressRange, ProgressScope};
use occt_topo::abs::ShapeType;
use occt_topo::shape::TopoShape;

use crate::step::construct::Part;
use crate::transfer::binder::BinderHandle;
use crate::transfer::finder::{FinderHandle, ShapeMapper};
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::helpers::{
    collect_by_type, collect_by_type_avoiding, direct_children, get_nmssr_for_group, has_geometry,
    is_manifold_shape, make_compound_of, merge_info_for_nm, same_shape, separate_shape_to_solo_vertex,
    shape_mapper, shape_rep_with_context, shells_of_solid, transient_result, used_tolerance,
    StepGeomItem,
};
use super::ActorWrite;
use crate::step::control::step_model_type::StepModelType;
use crate::step::control::write_params::StepDataFactors;

/// `TransferShape` (`cxx:778-1721`).
pub(crate) fn transfer_shape(
    actor: &ActorWrite,
    start: FinderHandle,
    sdr0: usize,
    fp: &FinderProcess,
    factors: &StepDataFactors,
    shape_group: Option<&[TopoShape]>,
    is_manifold: bool,
    the_progress: &ProgressRange,
) -> Option<BinderHandle> {
    let mymode = actor.mode();
    let mapper = start.as_any().downcast_ref::<ShapeMapper>()?;
    let params = actor.write_params();
    let mut use_existing_nmssr = false;

    let mut the_shape = mapper.value().clone();
    if the_shape.is_null() {
        return None;
    }

    // Already transferred — may still continue (cxx:807-826).
    let mut binder = fp.find(start.as_ref());
    if let Some(ref b) = binder {
        if !b.has_result() {
            binder = None;
        }
    }

    // MODE ASSEMBLY
    if actor.is_assembly_with_params(&params, &mut the_shape) {
        return actor.transfer_compound(start, sdr0, fp, factors, the_progress);
    }

    // `Message_ProgressScope aPSRoot(theProgress, nullptr, 2)` (`cxx:833`).
    let a_ps_root = ProgressScope::new(the_progress, None, 2.0, false);

    // Non-manifold separation in group mode 0 (`cxx:835-978`).
    let mut nm_binder: Option<BinderHandle> = None;
    let is_nm_mode = params.write_nonmanifold != 0;
    if is_nm_mode && actor.group_mode() == 0 && the_shape.shape_type() == ShapeType::Compound {
        let mut nm_compound: Option<TopoShape> = None;
        let mut manifold_parts: Vec<TopoShape> = Vec::new();
        let mut is_only_nm = false;

        if !is_manifold_shape(&the_shape) {
            nm_compound = Some(the_shape.clone());
            is_only_nm = true;
        } else {
            let mut list = vec![the_shape.clone()];
            let mut i = 0;
            while i < list.len() {
                let parent = list[i].clone();
                i += 1;
                for sub in direct_children(&parent) {
                    if sub.shape_type() == ShapeType::Compound && !is_manifold_shape(&sub) {
                        nm_compound = Some(sub);
                    } else if sub.shape_type() == ShapeType::Compound {
                        list.push(sub);
                    } else {
                        manifold_parts.push(sub);
                    }
                }
            }
        }

        the_shape = if manifold_parts.is_empty() {
            make_compound_of(&[])
        } else {
            make_compound_of(&manifold_parts)
        };

        let mut rep_item_seq: Vec<TopoShape> = Vec::new();
        let mut nm_group: Vec<TopoShape> = Vec::new();
        if let Some(nm) = &nm_compound {
            for sub in direct_children(nm) {
                if sub.shape_type() == ShapeType::Solid {
                    for shell in shells_of_solid(&sub) {
                        let mut s = shell;
                        s.set_closed(true);
                        rep_item_seq.push(s.clone());
                        nm_group.push(s);
                    }
                } else if !is_manifold && sub.shape_type() == ShapeType::Shell {
                    rep_item_seq.push(sub.clone());
                    nm_group.push(sub);
                } else {
                    rep_item_seq.push(sub);
                }
            }
        }

        if !rep_item_seq.is_empty() {
            let sdr = if is_only_nm {
                sdr0
            } else {
                let mut part = Part::new();
                let name = actor.context.read().unwrap().get_product_name();
                part.make_sdr(0, &name, 1, params.write_schema);
                part.sdr_value().unwrap_or(sdr0)
            };
            nm_binder = Some(transient_result(Arc::new(StepGeomItem::with_id(
                "SHAPE_DEFINITION_REPRESENTATION",
                sdr as i32,
            ))));
            // `Message_ProgressScope aPS(aPSRoot.Next(), nullptr, aNMItemsNb)` (`cxx:964`).
            let a_ps = ProgressScope::new(
                &a_ps_root.next_step(),
                None,
                rep_item_seq.len() as f64,
                false,
            );
            // `for (i = 1; i <= aNMItemsNb && aPS.More(); i++)`, passing `aPS.Next()`
            // (`cxx:965-970`).
            for item in &rep_item_seq {
                if !a_ps.more() {
                    break;
                }
                let a_item_range = a_ps.next_step();
                let sub = shape_mapper(item.clone());
                let _ = actor.transfer_shape(
                    sub,
                    sdr,
                    fp,
                    factors,
                    Some(&nm_group),
                    false,
                    &a_item_range,
                );
            }
            if is_only_nm {
                return nm_binder;
            }
        }
    }

    // `if (aPSRoot.UserBreak()) return occ::handle<Transfer_Binder>();` (`cxx:981-984`).
    if a_ps_root.user_break() {
        return None;
    }

    // Build RepItemSeq (`cxx:986-1105`).
    let mut rep_item_seq: Vec<TopoShape> = Vec::new();
    let is_separate_vertices = params.write_vertex_mode == 0;
    let mut is_only_vertices = false;

    if the_shape.shape_type() == ShapeType::Compound && is_separate_vertices {
        let mut vertices = Vec::new();
        is_only_vertices = separate_shape_to_solo_vertex(&the_shape, &mut vertices);
        if !is_only_vertices {
            let mut kept = Vec::new();
            let mut verts = Vec::new();
            for cur in direct_children(&the_shape) {
                let mut subv = Vec::new();
                if separate_shape_to_solo_vertex(&cur, &mut subv) {
                    verts.extend(subv);
                } else {
                    kept.push(cur);
                }
            }
            the_shape = make_compound_of(&kept);
            vertices = verts;
        }
        if !vertices.is_empty() {
            rep_item_seq.push(make_compound_of(&vertices));
        }
    }

    match the_shape.shape_type() {
        ShapeType::Compound => {
            if mymode != StepModelType::GeometricCurveSet {
                rep_item_seq.extend(collect_by_type(&the_shape, ShapeType::Solid));
                rep_item_seq.extend(collect_by_type_avoiding(
                    &the_shape,
                    ShapeType::Shell,
                    ShapeType::Solid,
                ));
                rep_item_seq.extend(collect_by_type_avoiding(
                    &the_shape,
                    ShapeType::Face,
                    ShapeType::Shell,
                ));
            } else if !is_only_vertices {
                rep_item_seq.push(the_shape.clone());
            }
            if mymode == StepModelType::AsIs {
                rep_item_seq.extend(collect_by_type_avoiding(
                    &the_shape,
                    ShapeType::Wire,
                    ShapeType::Face,
                ));
                rep_item_seq.extend(collect_by_type_avoiding(
                    &the_shape,
                    ShapeType::Edge,
                    ShapeType::Wire,
                ));
            }
        }
        ShapeType::Solid | ShapeType::Shell | ShapeType::Face => {
            rep_item_seq.push(the_shape.clone());
        }
        ShapeType::CompSolid => {
            // AddFail stand-in via binder warning.
            if let Some(b) = fp.find(start.as_ref()) {
                b.add_warning("NonManifold COMPSOLID was translated like a set of SOLIDs");
            }
            if actor.group_mode() > 0 {
                // `TransferCompound(start, SDR0, FP, theLocalFactors, aPSRoot.Next())`
                // (`cxx:1085`).
                return actor.transfer_compound(
                    start,
                    sdr0,
                    fp,
                    factors,
                    &a_ps_root.next_step(),
                );
            }
            rep_item_seq.extend(collect_by_type(&the_shape, ShapeType::Solid));
        }
        _ if mymode != StepModelType::GeometricCurveSet && mymode != StepModelType::AsIs => {
            if let Some(b) = fp.find(start.as_ref()) {
                b.add_fail("The Shape is not a SOLID, nor a SHELL, nor a FACE");
            }
            return binder;
        }
        _ => {
            rep_item_seq.push(the_shape.clone());
        }
    }

    let tol = used_tolerance(&params, actor.tolerance(), &the_shape);

    // ItemSeq starts with default axis (`cxx:1120`).
    let mut item_seq: Vec<Arc<StepGeomItem>> = Vec::new();
    item_seq.push(actor.default_axis());

    let nbs = rep_item_seq.len();
    let mut trmode = mymode;
    // `Message_ProgressScope aPS(aPSRoot.Next(), nullptr, nbs)` (`cxx:1122`).
    let a_ps = ProgressScope::new(&a_ps_root.next_step(), None, nbs as f64, false);
    for x_shape in &rep_item_seq {
        // `i <= nbs && aPS.More()` (`cxx:1123`).
        if !a_ps.more() {
            break;
        }
        // `Message_ProgressScope aPS1(aPS.Next(), nullptr, 2)` (`cxx:1146`).
        let a_ps1 = ProgressScope::new(&a_ps.next_step(), None, 2.0, false);
        if mymode == StepModelType::AsIs {
            trmode = match x_shape.shape_type() {
                ShapeType::Solid => StepModelType::ManifoldSolidBrep,
                ShapeType::Shell | ShapeType::Face => StepModelType::ShellBasedSurfaceModel,
                _ => StepModelType::GeometricCurveSet,
            };
        }

        let mut a_shape = x_shape.clone();
        // XSAlgo_ShapeProcessor (`ActorWrite.cxx:1150-1170`):
        // GetShapeFixParameters() then override Tolerance3d / MaxTolerance3d.
        let mut pmap = actor.get_shape_fix_parameters();
        crate::xs_algo::ShapeProcessor::set_parameter(
            "FixShape.Tolerance3d",
            tol.to_string(),
            true,
            &mut pmap,
        );
        crate::xs_algo::ShapeProcessor::set_parameter(
            "FixShape.MaxTolerance3d",
            params.read_max_precision_val.max(tol).to_string(),
            true,
            &mut pmap,
        );
        let mut shape_processor = crate::xs_algo::ShapeProcessor::new(pmap);
        let mut a_ps1_range = None;
        if has_geometry(&a_shape) {
            let (flags, flags_set) = actor.get_shape_process_flags();
            let ops = if flags_set && !flags.is_empty() {
                flags
            } else {
                vec!["FixShape".to_string()]
            };
            // `aShapeProcessor.ProcessShape(xShape, flags, aPS1.Next())` (`cxx:1160`):
            // the first of `aPS1`'s two steps is spent on the shape processing.
            // OCCT threads that range into `ShapeProcess::Perform(context, ops,
            // theProgress)` (`XSAlgo_ShapeProcessor.cxx:73`); the topo-level
            // `ShapeProcess::Perform` entry does not exist in this port (the
            // operator loop lives in `xs_algo::shape_processor::process_shape`),
            // so the range is created and released without a consumer.
            a_ps1_range = Some(a_ps1.next_step());
            a_shape = shape_processor.process_shape(&a_shape, &ops);
            // `if (aPS1.UserBreak()) return occ::handle<Transfer_Binder>();` (`cxx:1162-1165`).
            if a_ps1.user_break() {
                return None;
            }
        }
        let _ = a_ps1_range;
        if !is_manifold {
            if let Some(ctx) = shape_processor.get_context() {
                merge_info_for_nm(fp, Some(ctx as &dyn std::any::Any));
            }
        }

        // `MkBRepWithVoids(aSolid, FP, theLocalFactors, aPS1.Next())` and the
        // other makers take the second step of `aPS1` (`cxx:1194-1198`,
        // `:1213`, `:1245`, `:1280`, `:1330`, `:1370`, `:1400`).
        let a_maker_range = a_ps1.next_step();
        let (item, item_tess) = make_topo_ds_to_step(
            trmode,
            &a_shape,
            fp,
            factors,
            tol,
            &params,
            &a_maker_range,
        );

        if item.is_none() && item_tess.is_none() {
            continue;
        }

        if let Some(it) = item {
            item_seq.push(it.clone());
            bind_sub_item(fp, start.as_ref(), mapper, x_shape, it);
        }
        if let Some(it) = item_tess {
            item_seq.push(it.clone());
            bind_sub_item(fp, start.as_ref(), mapper, x_shape, it);
        }

        // `aShapeProcessor.MergeTransferInfo(FP)` (`ActorWrite.cxx:1446`):
        // called once per child, right after its item is bound. It rebinds each
        // *pre-heal* sub-shape's mapper to the binder of the healed replacement
        // (`XSAlgo_ShapeProcessor.cxx:218-299`), which is what makes
        // `STEPConstruct::FindEntity(FP, Shape)` (`STEPConstruct.cxx:12-25`)
        // resolve a style or validation property authored on the document's own
        // sub-shape. A shape the processing pass did not touch has an empty map
        // and this is a no-op.
        shape_processor.merge_transfer_info_fp(fp);
    }

    let n_cc1 = item_seq.len();
    if n_cc1 < 1 {
        if let Some(b) = fp.find(start.as_ref()) {
            b.add_fail("The Shape has not the appropriate type");
        }
        return binder;
    }

    let (shape_rep, existing_nm) =
        make_shape_representation(actor, mymode, trmode, nbs, is_manifold, shape_group, fp);
    use_existing_nmssr = existing_nm;
    let Some(mut shape_rep) = shape_rep else {
        return None;
    };

    // `ShapeRepresentation::SetItems` + ContextOfItems (`ActorWrite.cxx` TransferShape).
    if !use_existing_nmssr {
        shape_rep = shape_rep_with_context(
            (*shape_rep).clone(),
            item_seq.clone(),
            actor.geom_rep_context(tol),
        );
    }

    // AP203 multi-item ShapeRepresentationRelationship path (`cxx:1564-1626`).
    let mut seq_bind_relation: Vec<BinderHandle> = Vec::new();
    if params.write_schema == 3 && nbs > 1 {
        for it in item_seq.iter().skip(1) {
            let srr = StepGeomItem::new("SHAPE_REPRESENTATION_RELATIONSHIP")
                .with_refs(vec![shape_rep.clone(), it.clone()]);
            seq_bind_relation.push(transient_result(Arc::new(srr)));
        }
    }

    if !use_existing_nmssr {
        let resbind = transient_result(shape_rep);
        if let Some(old) = fp.find(start.as_ref()) {
            resbind.add_next_result(old);
            fp.bind(start.clone(), resbind.clone());
        } else {
            fp.bind(start.clone(), resbind.clone());
        }
        for rel in seq_bind_relation {
            resbind.add_next_result(rel);
        }
        if let Some(nm) = nm_binder {
            resbind.add_next_result(nm);
        }
        // SDR0 SetUsedRepresentation stand-in: bind SDR id attribute.
        let _ = sdr0;
        Some(resbind)
    } else {
        fp.find(start.as_ref())
    }
}

fn bind_sub_item(
    fp: &FinderProcess,
    start: &dyn crate::transfer::finder::Finder,
    mapper: &ShapeMapper,
    x_shape: &TopoShape,
    item: Arc<StepGeomItem>,
) {
    let submapper: FinderHandle = if same_shape(x_shape, mapper.value()) {
        // Reuse start when same shape.
        if let Some(sm) = start.as_any().downcast_ref::<ShapeMapper>() {
            ShapeMapper::new(sm.value().clone())
        } else {
            shape_mapper(x_shape.clone())
        }
    } else {
        shape_mapper(x_shape.clone())
    };
    if let Some(subbind) = fp.find(submapper.as_ref()) {
        subbind.add_next_result(transient_result(item));
    } else {
        fp.bind(submapper, transient_result(item));
    }
}

/// TopoDSToStep maker dispatch (`cxx:1175-1410`).
fn make_topo_ds_to_step(
    trmode: StepModelType,
    a_shape: &TopoShape,
    fp: &FinderProcess,
    factors: &StepDataFactors,
    _tol: f64,
    params: &crate::step::control::write_params::StepWriteParams,
    the_progress: &ProgressRange,
) -> (Option<Arc<StepGeomItem>>, Option<Arc<StepGeomItem>>) {
    crate::step::topo_to_step::make_for_mode(
        trmode,
        a_shape,
        fp,
        factors,
        params.write_surface_curve_mode,
        params.write_nonmanifold,
        0, // WriteTessellated InternalParameters residual
        params.write_schema,
        the_progress,
    )
}

fn make_shape_representation(
    actor: &ActorWrite,
    mymode: StepModelType,
    trmode: StepModelType,
    nbs: usize,
    is_manifold: bool,
    shape_group: Option<&[TopoShape]>,
    fp: &FinderProcess,
) -> (Option<Arc<StepGeomItem>>, bool) {
    let mut use_existing = false;
    let type_name = match mymode {
        StepModelType::ManifoldSolidBrep => "ADVANCED_BREP_SHAPE_REPRESENTATION",
        StepModelType::FacetedBrep => "FACETED_BREP_SHAPE_REPRESENTATION",
        StepModelType::ShellBasedSurfaceModel => {
            if is_manifold {
                "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
            } else {
                let (nm, created) = get_nmssr_for_group(shape_group, fp);
                use_existing = !created;
                return (Some(nm), use_existing);
            }
        }
        StepModelType::GeometricCurveSet => {
            "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION"
        }
        StepModelType::AsIs => {
            if nbs == 1 {
                match trmode {
                    StepModelType::ManifoldSolidBrep => "ADVANCED_BREP_SHAPE_REPRESENTATION",
                    StepModelType::ShellBasedSurfaceModel => {
                        if is_manifold {
                            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
                        } else {
                            let (nm, created) = get_nmssr_for_group(shape_group, fp);
                            use_existing = !created;
                            return (Some(nm), use_existing);
                        }
                    }
                    StepModelType::GeometricCurveSet => {
                        "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION"
                    }
                    StepModelType::FacetedBrep => "FACETED_BREP_SHAPE_REPRESENTATION",
                    _ => "SHAPE_REPRESENTATION",
                }
            } else {
                "SHAPE_REPRESENTATION"
            }
        }
        _ => "SHAPE_REPRESENTATION",
    };
    let _ = actor;
    (Some(Arc::new(StepGeomItem::new(type_name))), use_existing)
}
