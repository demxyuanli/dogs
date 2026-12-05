//! `TransferCompound` / `TransferSubShape` (`ActorWrite.cxx:1729-2071`).

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

use occt_core::message::{ProgressRange, ProgressScope};
use occt_topo::abs::ShapeType;

// Diagnostic only (DOGS_WRITE): TransferSubShape stage totals.
static SUB_N: AtomicU64 = AtomicU64::new(0);
static SUB_FIND: AtomicU64 = AtomicU64::new(0);
static SUB_PART: AtomicU64 = AtomicU64::new(0);
static SUB_TRANSFER: AtomicU64 = AtomicU64::new(0);
static SUB_ASM: AtomicU64 = AtomicU64::new(0);
static SUB_TOTAL: AtomicU64 = AtomicU64::new(0);
use occt_topo::shape::TopoShape;

use crate::step::construct::{Assembly, Part};
use crate::transfer::binder::{BinderHandle, SimpleBinderOfTransient};
use crate::transfer::finder::{FinderHandle, ShapeMapper};
use crate::transfer::process::FinderProcess;

use super::helpers::{
    direct_children, is_manifold_shape, make_assembly_cdsr_ownparams, make_compound_of,
    make_item_defined_transform, part_drafts_to_geom_items, product_definition_of_binder,
    shape_mapper, shape_rep_with_context, shape_representation_from_binder, shells_of_solid,
    transient_result, used_tolerance, StepGeomItem,
};
use super::ActorWrite;
use crate::step::control::write_params::StepDataFactors;

/// `TransferCompound` (`cxx:1729-1890`).
pub(crate) fn transfer_compound(
    actor: &ActorWrite,
    start: FinderHandle,
    sdr0: usize,
    fp: &FinderProcess,
    factors: &StepDataFactors,
    the_progress: &ProgressRange,
) -> Option<BinderHandle> {
    let mapper = start.as_any().downcast_ref::<ShapeMapper>()?;
    let the_shape = mapper.value().clone();
    let params = actor.write_params();
    let trace = std::env::var_os("DOGS_WRITE").is_some();
    if trace {
        eprintln!(
            "DOGS_WRITE transfer_compound type={:?} children={}",
            the_shape.shape_type(),
            direct_children(&the_shape).len()
        );
    }

    let is_nm_mode = params.write_nonmanifold != 0;
    let is_manifold = if is_nm_mode {
        is_manifold_shape(&the_shape)
    } else {
        true
    };

    let mut rep_item_seq: Vec<TopoShape> = Vec::new();
    let mut nm_group: Vec<TopoShape> = Vec::new();
    let is_separate_vertices = params.write_vertex_mode == 0;
    let mut free_vertices: Vec<TopoShape> = Vec::new();

    for sub in direct_children(&the_shape) {
        if sub.shape_type() != ShapeType::Vertex || !is_separate_vertices {
            if !is_manifold && sub.shape_type() == ShapeType::Solid {
                for shell in shells_of_solid(&sub) {
                    let mut s = shell;
                    s.set_closed(true);
                    rep_item_seq.push(s.clone());
                    nm_group.push(s);
                }
            } else if !is_manifold
                && (sub.shape_type() == ShapeType::Shell || sub.shape_type() == ShapeType::Face)
            {
                rep_item_seq.push(sub.clone());
                nm_group.push(sub);
            } else {
                rep_item_seq.push(sub);
            }
            continue;
        }
        free_vertices.push(sub);
    }
    if !free_vertices.is_empty() {
        rep_item_seq.push(make_compound_of(&free_vertices));
    }
    if trace {
        eprintln!(
            "DOGS_WRITE transfer_compound rep_items={} free_vertices={}",
            rep_item_seq.len(),
            free_vertices.len()
        );
    }

    let binder = transient_result(Arc::new(StepGeomItem::with_id(
        "SHAPE_DEFINITION_REPRESENTATION",
        sdr0 as i32,
    )));
    // Tail of the result chain binder builds below. Kept so each child's
    // copied results can be spliced in one link instead of calling
    // add_next_result (which walks the whole chain) per result.
    let mut parent_tail = binder.clone();

    let mut item_seq: Vec<Arc<StepGeomItem>> = Vec::new();
    item_seq.push(actor.default_axis());
    // `ActorWrite.cxx:1817-1823`: the compound's own representation exists
    // before its components are transferred, so each component's `CDSR`
    // (`STEPConstruct_Assembly` `thesr0 = SDR0->UsedRepresentation()`) names
    // this one entity. Its `Items` are only known after the loop (`cxx:1878`),
    // which is what `set_late_refs` fills in below on the same handle.
    let parent_rep = Arc::new(StepGeomItem::new("SHAPE_REPRESENTATION"));
    actor.push_parent_sr(parent_rep.clone());
    {
        let mut ctx = actor.context.write().unwrap();
        ctx.next_level();
    }

    // `Message_ProgressScope aPS(theProgress, nullptr, nbs)` (`cxx:1837`).
    let a_ps = ProgressScope::new(the_progress, None, rep_item_seq.len() as f64, false);
    for (idx, item) in rep_item_seq.iter().enumerate() {
        // `i <= nbs && aPS.More()` (`cxx:1838`).
        if !a_ps.more() {
            break;
        }
        let a_item_range = a_ps.next_step();
        let t_item = std::time::Instant::now();
        if trace && (idx % 25 == 0 || idx + 1 == rep_item_seq.len()) {
            eprintln!(
                "DOGS_WRITE compound item {}/{}",
                idx + 1,
                rep_item_seq.len()
            );
        }
        let subs = shape_mapper(item.clone());
        let mut ax1: Option<Arc<StepGeomItem>> = None;
        let bnd = actor.transfer_sub_shape(
            subs,
            sdr0,
            &mut ax1,
            fp,
            factors,
            Some(&nm_group),
            is_manifold,
            &a_item_range,
        );
        if let Some(ax) = ax1 {
            item_seq.push(ax);
        }
        // Copy binder results onto upper binder (`cxx:1857-1866`).
        let t_copy = std::time::Instant::now();
        let mut n_copy = 0usize;
        let mut local_head: Option<BinderHandle> = None;
        let mut local_tail: Option<BinderHandle> = None;
        let mut cur = bnd;
        let mut seen: Vec<BinderHandle> = Vec::new();
        while let Some(b) = cur {
            if seen.iter().any(|s| Arc::ptr_eq(s, &b)) {
                break;
            }
            seen.push(b.clone());
            n_copy += 1;
            if let Some(simple) = b.as_any().downcast_ref::<SimpleBinderOfTransient>() {
                if let Some(res) = simple.result() {
                    let nb = transient_result(res);
                    if let Some(tail) = &local_tail {
                        tail.set_next_result(Some(nb.clone()));
                    } else {
                        local_head = Some(nb.clone());
                    }
                    local_tail = Some(nb);
                }
            }
            cur = b.next_result();
        }
        if let Some(head) = local_head {
            if parent_tail.next_result().is_none() {
                parent_tail.set_next_result(Some(head));
            } else {
                // Defensive: another producer appended between items (not
                // expected in this loop) - fall back to the scan.
                parent_tail.add_next_result(head);
            }
            if let Some(tail) = local_tail {
                parent_tail = tail;
            }
        }
        let item_s = t_item.elapsed().as_secs_f64();
        let copy_s = t_copy.elapsed().as_secs_f64();
        if trace && (copy_s > 0.2 || n_copy > 1000 || item_s > 0.5) {
            eprintln!(
                "DOGS_WRITE compound item {} copy={:.3}s results={} total={:.3}s",
                idx + 1,
                copy_s,
                n_copy,
                item_s
            );
        }
    }
    {
        let mut ctx = actor.context.write().unwrap();
        ctx.prev_level();
    }

    let tol = used_tolerance(&params, actor.tolerance(), &the_shape);
    let _ = factors;
    // `ShapeRepresentation::SetItems` + `SetContextOfItems` (`ActorWrite.cxx:1878-1885`):
    // the handle created before the loop receives its items now. Replacing the
    // handle with a new `Arc` here would orphan the `CDSR`s that already name
    // it, which is exactly the per-component duplicate this avoids.
    {
        let ctx = actor.geom_rep_context(tol);
        let mut refs = item_seq;
        refs.push(ctx);
        parent_rep.set_late_refs(refs);
    }
    actor.pop_parent_sr();
    let shape_rep = parent_rep;
    // The compound's own `ShapeRepresentation` heads the result chain, so the
    // `SHAPE_DEFINITION_REPRESENTATION` of the root product points at it
    // (`ActorWrite.cxx:1860-1889`: `SDR->SetUsedRepresentation(SR)` with the SR
    // this transfer built). The child binders copied above carry their own
    // `ShapeRepresentation`s and `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION`s, and
    // those are what the assembly's components hang off.
    let mut chain = transient_result(shape_rep);
    chain.add_next_result(binder);
    Some(chain)
}

/// `TransferSubShape` (`cxx:1894-2071`).
pub(crate) fn transfer_sub_shape(
    actor: &ActorWrite,
    start: FinderHandle,
    sdr0: usize,
    ax1: &mut Option<Arc<StepGeomItem>>,
    fp: &FinderProcess,
    factors: &StepDataFactors,
    shape_group: Option<&[TopoShape]>,
    is_manifold: bool,
    the_progress: &ProgressRange,
) -> Option<BinderHandle> {
    let mapper0 = start.as_any().downcast_ref::<ShapeMapper>()?;
    let shape = mapper0.value().clone();
    let params = actor.write_params();
    let trace = std::env::var_os("DOGS_WRITE").is_some();
    let t0 = std::time::Instant::now();

    let mut sh0 = shape.clone();
    let mut is_shape_located = false;
    let mut scale = 1.0_f64;
    let mut mapper: FinderHandle = start.clone();

    if actor.group_mode() > 0 {
        let loc = shape.location();
        is_shape_located = !loc.is_identity();
        // `gp_Trsf::ScaleFactor` of the location (`ActorWrite.cxx` TransferSubShape).
        scale = loc.transformation().scale_factor();
        let ident = occt_core::toploc::TopLocLocation::identity();
        sh0 = shape.located(&ident);
        mapper = shape_mapper(sh0.clone());
        // SameAttributes residual: copy attrs from start if needed.
        let _ = start;
    }

    let resbind_existing = fp.find(mapper.as_ref());
    if trace {
        eprintln!(
            "DOGS_WRITE sub shape={:?} located={} tshape={} found={}",
            shape.shape_type(),
            is_shape_located,
            sh0.shape_addr(),
            resbind_existing.is_some()
        );
    }
    let d_find = t0.elapsed().as_secs_f64();
    let t_part = std::time::Instant::now();
    let mut sdr = sdr0;
    let mut iasdr = false;
    if let Some(ref b) = resbind_existing {
        if let Some(simple) = b.as_any().downcast_ref::<SimpleBinderOfTransient>() {
            if let Some(res) = simple.result() {
                if let Some(item) = res.downcast_ref::<StepGeomItem>() {
                    if item.type_name.contains("SHAPE_DEFINITION_REPRESENTATION") {
                        iasdr = true;
                        if let Some(id) = item.entity_id {
                            sdr = id as usize;
                        }
                    }
                }
            }
        }
    }

    let mut part = Part::new();
    if iasdr {
        part.read_sdr(sdr);
    } else {
        let name = actor.context.read().unwrap().get_product_name();
        part.make_sdr(0, &name, 1, params.write_schema);
        sdr = part.sdr_value().unwrap_or(sdr0);
    }
    // `STEPConstruct_Part` drafts of this component. Built before the transfer
    // so the `PRODUCT_DEFINITION` a component's own children relate to is the
    // same item its SDR/PDS chain carries (`cxx:86-143`, see
    // `ActorWrite::parent_pd_stack`). The SDR's used representation is patched
    // in once the transfer has produced it (`SDR0->SetUsedRepresentation`,
    // `cxx:1823`); the draft still carries the `#0` placeholder at that point.
    let mut part_items = part_drafts_to_geom_items(&part.drafts, &std::collections::HashMap::new());
    let child_pd = part_items
        .iter()
        .find(|i| i.type_name == "PRODUCT_DEFINITION")
        .cloned();

    let resprod = transient_result(Arc::new(StepGeomItem::with_id(
        "SHAPE_DEFINITION_REPRESENTATION",
        sdr as i32,
    )));
    let d_part = t_part.elapsed().as_secs_f64();
    let t_transfer = std::time::Instant::now();

    let mut is_just_transferred = false;
    let mut resbind = resbind_existing;
    if !iasdr || resbind.is_none() {
        // `TransferSubShape` hands `sdr` down as the next level's `SDR0`, so the
        // PDTool of this component is the parent product its children's NAUOs
        // relate to (`cxx:88-92`).
        if let Some(pd) = &child_pd {
            actor.push_parent_pd(pd.clone());
        }
        let transferred = actor.transfer_shape(
            mapper.clone(),
            sdr,
            fp,
            factors,
            shape_group,
            is_manifold,
            the_progress,
        );
        if child_pd.is_some() {
            actor.pop_parent_pd();
        }
        let resbind1 = transferred?;
        resbind = Some(resbind1.clone());
        if let Some(old) = fp.find(mapper.as_ref()) {
            resbind1.add_next_result(old);
        }
        is_just_transferred = true;
        let _ = resbind1;
    }
    let d_transfer = t_transfer.elapsed().as_secs_f64();
    let t_asm = std::time::Instant::now();

    // Assembly placement (`cxx:1980-2015`) via GeomToStep makers.
    let ax0 = actor.default_axis();
    let mut mkitem = Assembly::new();
    let transform = if (scale - 1.0).abs() < 1.0e-7 || !params.write_scaling_trsf {
        // Axis-pair arm: Ax0 = default; AxLoc from location when placed.
        let ax_loc = if is_shape_located {
            let trsf = shape.location().transformation();
            crate::step::geom_to_step::MakeAxis2Placement3d::from_trsf(&trsf, factors)
                .value()
                .unwrap_or_else(|| ax0.clone())
        } else {
            crate::step::geom_to_step::MakeAxis2Placement3d::default_origin(factors)
                .value()
                .unwrap_or_else(|| ax0.clone())
        };
        *ax1 = Some(ax_loc.clone());
        mkitem.init_axes(sdr, sdr0, 0, 0);
        make_item_defined_transform(ax0.clone(), ax_loc)
    } else {
        if params.write_scaling_trsf {
            if let Some(b) = fp.find(start.as_ref()) {
                b.add_warning(
                    "The shape has a scaling factor, exported as cartesian_transformation_operator",
                );
            }
        } else if let Some(b) = fp.find(start.as_ref()) {
            b.add_warning("The shape has a scaling factor, skipped");
        }
        // Scaled placement: CTO from the location transform (`cxx` TransferSubShape).
        let trsf = shape.location().transformation();
        let cto = crate::step::geom_to_step::MakeCartesianTransformationOperator::from_trsf(
            &trsf, factors,
        )
        .value()
        .unwrap_or_else(|| Arc::new(StepGeomItem::new("CARTESIAN_TRANSFORMATION_OPERATOR_3D")));
        *ax1 = Some(cto.clone());
        mkitem.init_cartesian(sdr, sdr0, 0);
        cto
    };
    mkitem.make_relationship();

    // OwnParams CDSR/IDT|CTO/SRRWT/NAUO/PDS (`MakeRelationship` cxx:85-143).
    let tol = used_tolerance(&params, actor.tolerance(), &sh0);
    let child_sr = resbind
        .as_ref()
        .and_then(|b| shape_representation_from_binder(b))
        .unwrap_or_else(|| {
            shape_rep_with_context(
                StepGeomItem::new("SHAPE_REPRESENTATION"),
                vec![ax0.clone()],
                actor.geom_rep_context(tol),
            )
        });
    // `STEPConstruct_Assembly::Init` (`cxx:45-74`): `thesr0` is
    // `SDR0->UsedRepresentation()`, the compound this component belongs to —
    // one entity per assembly level, not one per component.
    let parent_sr = actor.current_parent_sr().unwrap_or_else(|| {
        // `SDR0` carries no representation (a component transferred outside a
        // `TransferCompound`): `thesr0` would be null. Keep a stand-in so the
        // SRRWT still has both ends.
        shape_rep_with_context(
            StepGeomItem::new("SHAPE_REPRESENTATION"),
            vec![ax0.clone()],
            actor.geom_rep_context(tol),
        )
    });
    // `SDR0->SetUsedRepresentation(shapeRep)` for this component's own SDR
    // (`cxx:1823`), so points at the representation just transferred. The draft
    // is still unshared here, so the placeholder `#0` can be replaced in place.
    if !iasdr {
        if let Some(index) = part.sdr_value() {
            if let Some(item) = part_items.get_mut(index - 1) {
                if let Some(patch) = Arc::get_mut(item) {
                    if patch.refs.len() > 1 {
                        patch.refs[1] = child_sr.clone();
                    }
                }
            }
        }
    }
    let related_pd = child_pd
        .clone()
        .or_else(|| resbind.as_ref().and_then(product_definition_of_binder))
        .unwrap_or_else(|| {
            // Last resort only: `MakeRelationship` has no product to point at.
            Arc::new(StepGeomItem::new("PRODUCT_DEFINITION").with_args(vec![
                "'design'".into(),
                "''".into(),
                "$".into(),
                "$".into(),
            ]))
        });
    // The NAUO's relating product is `SDR0`'s definition (`cxx:88-92`): the
    // component this sub-shape is nested under, not always the root product.
    let relating_pd = actor
        .current_parent_pd()
        .or_else(|| actor.root_pd())
        .unwrap_or_else(|| {
            // `SDR0` is only absent when the transfer has no root product.
            Arc::new(StepGeomItem::new("PRODUCT_DEFINITION").with_args(vec![
                "'design'".into(),
                "''".into(),
                "$".into(),
                "$".into(),
            ]))
        });
    // `STEPConstruct_Assembly.cxx:96-97`: `static int id = 0; ... (++id)`.
    let nauo_id = {
        let mut ctx = actor.context.write().unwrap();
        ctx.nauo_id += 1;
        ctx.nauo_id
    };
    let cdsr = make_assembly_cdsr_ownparams(
        nauo_id,
        child_sr,
        parent_sr,
        transform,
        relating_pd,
        related_pd,
    );

    // Roots for assembly link + part (`cxx:2018-2041`).
    let d_asm = t_asm.elapsed().as_secs_f64();
    let mut roots: Vec<Arc<dyn std::any::Any + Send + Sync>> = Vec::new();
    roots.push(cdsr as Arc<dyn std::any::Any + Send + Sync>);
    let _ = mkitem.item_value(); // keep MakeRelationship draft for nauo_id side effects
    if !iasdr {
        resprod.add_next_result(transient_result(Arc::new(StepGeomItem::with_id(
            "SHAPE_DEFINITION_REPRESENTATION",
            sdr as i32,
        ))));
        for item in &part_items {
            roots.push(item.clone() as Arc<dyn std::any::Any + Send + Sync>);
        }
    }
    for r in &roots {
        resprod.add_next_result(transient_result(r.clone()));
        if let Some(ref rb) = resbind {
            rb.add_next_result(transient_result(r.clone()));
        }
    }
    if is_just_transferred {
        if let Some(rb) = resbind {
            resprod.add_next_result(rb);
        }
        fp.bind(mapper.clone(), resprod.clone());
    }

    {
        let mut ctx = actor.context.write().unwrap();
        ctx.next_index();
    }

    // Bind CDSR to located shape (`cxx:2053-2068`).
    if is_shape_located {
        let mut bnd = fp.find(start.as_ref());
        for r in &roots {
            if let Some(ref b) = bnd {
                b.add_next_result(transient_result(r.clone()));
            } else {
                bnd = Some(transient_result(r.clone()));
            }
        }
        if let Some(b) = bnd {
            fp.bind(start.clone(), b);
        }
    }

    if trace {
        let total = t0.elapsed().as_secs_f64();
        SUB_N.fetch_add(1, Ordering::Relaxed);
        SUB_FIND.fetch_add((d_find * 1e9) as u64, Ordering::Relaxed);
        SUB_PART.fetch_add((d_part * 1e9) as u64, Ordering::Relaxed);
        SUB_TRANSFER.fetch_add((d_transfer * 1e9) as u64, Ordering::Relaxed);
        SUB_ASM.fetch_add((d_asm * 1e9) as u64, Ordering::Relaxed);
        SUB_TOTAL.fetch_add((total * 1e9) as u64, Ordering::Relaxed);
        let n = SUB_N.load(Ordering::Relaxed);
        let secs = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        if n % 200 == 0 || total > 1.0 {
            eprintln!(
                "DOGS_WRITE TransferSubShape n={} find={:.2}s part={:.2}s transfer={:.2}s asm={:.2}s total={:.2}s last_total={:.3}s",
                n,
                secs(&SUB_FIND),
                secs(&SUB_PART),
                secs(&SUB_TRANSFER),
                secs(&SUB_ASM),
                secs(&SUB_TOTAL),
                total
            );
        }
    }
    Some(resprod)
}
