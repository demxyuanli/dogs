//! `STEPControl_ActorWrite::TransferShape` (`ActorWrite.cxx:778-1721`).

use std::sync::Arc;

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
    shape_mapper, shells_of_solid, transfer_vertex, transient_result, used_tolerance, StepGeomItem,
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
        return actor.transfer_compound(start, sdr0, fp, factors);
    }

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
            for item in &rep_item_seq {
                let sub = shape_mapper(item.clone());
                let _ = actor.transfer_shape(
                    sub,
                    sdr,
                    fp,
                    factors,
                    Some(&nm_group),
                    false,
                );
            }
            if is_only_nm {
                return nm_binder;
            }
        }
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
                return actor.transfer_compound(start, sdr0, fp, factors);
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
    for x_shape in &rep_item_seq {
        if mymode == StepModelType::AsIs {
            trmode = match x_shape.shape_type() {
                ShapeType::Solid => StepModelType::ManifoldSolidBrep,
                ShapeType::Shell | ShapeType::Face => StepModelType::ShellBasedSurfaceModel,
                _ => StepModelType::GeometricCurveSet,
            };
        }

        let a_shape = x_shape.clone();
        // XSAlgo_ShapeProcessor residual (`cxx:1150-1166`).
        let _ = (tol, has_geometry(&a_shape));
        if !is_manifold {
            merge_info_for_nm(fp, None);
        }

        let (item, item_tess) = make_topo_ds_to_step(trmode, &a_shape, fp, factors, tol);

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
    let Some(shape_rep) = shape_rep else {
        return None;
    };

    // AP203 multi-item ShapeRepresentationRelationship path (`cxx:1564-1626`).
    let mut seq_bind_relation: Vec<BinderHandle> = Vec::new();
    if params.write_schema == 3 && nbs > 1 {
        // Simplified: one SRR per non-axis item.
        for it in item_seq.iter().skip(1) {
            let srr = StepGeomItem::new("SHAPE_REPRESENTATION_RELATIONSHIP");
            seq_bind_relation.push(transient_result(Arc::new(srr)));
            let _ = it;
        }
    } else if !use_existing_nmssr {
        let _ = &shape_rep;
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
) -> (Option<Arc<StepGeomItem>>, Option<Arc<StepGeomItem>>) {
    let _ = (fp, factors);
    match trmode {
        StepModelType::ManifoldSolidBrep => {
            // UNPORTED: TopoDSToStep_MakeManifoldSolidBrep / MakeBrepWithVoids
            // (ActorWrite.cxx:1178-1237). Emit type draft when shape kind matches.
            match a_shape.shape_type() {
                ShapeType::Solid => {
                    let shells = shells_of_solid(a_shape);
                    if shells.len() > 1 {
                        // Prefer BrepWithVoids then fall back.
                        (
                            Some(Arc::new(StepGeomItem::new("BREP_WITH_VOIDS"))),
                            None,
                        )
                    } else {
                        (
                            Some(Arc::new(StepGeomItem::new("MANIFOLD_SOLID_BREP"))),
                            None,
                        )
                    }
                }
                ShapeType::Shell => (
                    Some(Arc::new(StepGeomItem::new("MANIFOLD_SOLID_BREP"))),
                    None,
                ),
                _ => (None, None),
            }
        }
        StepModelType::BrepWithVoids => {
            if a_shape.shape_type() == ShapeType::Solid {
                (Some(Arc::new(StepGeomItem::new("BREP_WITH_VOIDS"))), None)
            } else {
                (None, None)
            }
        }
        StepModelType::FacetedBrep => {
            // UNPORTED: TopoDSToStep_FacetedTool::CheckTopoDSShape (cxx:1254-1267).
            if a_shape.shape_type() == ShapeType::Solid {
                (Some(Arc::new(StepGeomItem::new("FACETED_BREP"))), None)
            } else {
                (None, None)
            }
        }
        StepModelType::FacetedBrepAndBrepWithVoids => {
            if a_shape.shape_type() == ShapeType::Solid {
                (
                    Some(Arc::new(StepGeomItem::new(
                        "FACETED_BREP_AND_BREP_WITH_VOIDS",
                    ))),
                    None,
                )
            } else {
                (None, None)
            }
        }
        StepModelType::ShellBasedSurfaceModel => match a_shape.shape_type() {
            ShapeType::Solid | ShapeType::Shell | ShapeType::Face => (
                Some(Arc::new(StepGeomItem::new("SHELL_BASED_SURFACE_MODEL"))),
                None,
            ),
            _ => (None, None),
        },
        StepModelType::GeometricCurveSet => {
            // UNPORTED: TopoDSToStep_MakeGeometricCurveSet (cxx:1360-1365).
            let mut item = Some(Arc::new(StepGeomItem::new("GEOMETRIC_CURVE_SET")));
            if a_shape.shape_type() == ShapeType::Compound
                || a_shape.shape_type() == ShapeType::Vertex
            {
                let verts = collect_by_type(a_shape, ShapeType::Vertex);
                if !verts.is_empty() {
                    let mut gss = Vec::new();
                    for v in &verts {
                        let _ = transfer_vertex(fp, &mut gss, v, factors);
                    }
                    item = Some(Arc::new(StepGeomItem::new("GEOMETRIC_CURVE_SET")));
                }
            }
            (item, None)
        }
        _ => (None, None),
    }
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
