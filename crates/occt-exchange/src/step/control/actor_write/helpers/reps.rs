use super::*;

/// True for ShapeRepresentation subtypes (not Relationship).
pub fn is_shape_representation_type(ty: &str) -> bool {
    let u = ty.to_ascii_uppercase();
    u.contains("SHAPE_REPRESENTATION") && !u.contains("RELATIONSHIP")
}

/// Append representation context as the last shared ref (`ContextOfItems`).
pub fn shape_rep_with_context(
    mut shape_rep: StepGeomItem,
    items: Vec<Arc<StepGeomItem>>,
    context: Arc<StepGeomItem>,
) -> Arc<StepGeomItem> {
    shape_rep.refs = items;
    shape_rep.push_ref(context);
    Arc::new(shape_rep)
}

/// `ITEM_DEFINED_TRANSFORMATION` OwnParams (`MakeRelationship` axis-pair arm).
pub fn make_item_defined_transform(
    ax0: Arc<StepGeomItem>,
    ax_loc: Arc<StepGeomItem>,
) -> Arc<StepGeomItem> {
    let mut idt = StepGeomItem::new("ITEM_DEFINED_TRANSFORMATION");
    idt.args = vec!["''".into(), "''".into(), "#1".into(), "#2".into()];
    idt.refs = vec![ax0, ax_loc];
    Arc::new(idt)
}

/// `STEPConstruct_Assembly::MakeRelationship` OwnParams graph (`cxx:85-143`).
///
/// CDSR → complex SRRWT → (child SR, parent SR, IDT|CTO) and PDS → NAUO →
/// (relating PD, related PD). `AddWithRefs` / WriteFile emit the full chain.
///
/// `nauo_id` is `++id` from the writer's counter (`cxx:96-97`); the name and
/// description stay empty (`cxx:98-99`) and the carrying PDS is the literal
/// `"Placement"` / `"Placement of an item"` pair (`cxx:104-110`).
pub fn make_assembly_cdsr_ownparams(
    nauo_id: usize,
    child_sr: Arc<StepGeomItem>,
    parent_sr: Arc<StepGeomItem>,
    transform: Arc<StepGeomItem>,
    relating_pd: Arc<StepGeomItem>,
    related_pd: Arc<StepGeomItem>,
) -> Arc<StepGeomItem> {
    let mut nauo = StepGeomItem::new("NEXT_ASSEMBLY_USAGE_OCCURRENCE");
    nauo.args = vec![
        format!("'{nauo_id}'"),
        "''".into(),
        "''".into(),
        "#1".into(),
        "#2".into(),
        "$".into(),
    ];
    nauo.refs = vec![relating_pd, related_pd];
    let nauo = Arc::new(nauo);

    let mut pds = StepGeomItem::new("PRODUCT_DEFINITION_SHAPE");
    pds.args = vec![
        "'Placement'".into(),
        "'Placement of an item'".into(),
        "#1".into(),
    ];
    pds.refs = vec![nauo];
    let pds = Arc::new(pds);

    // Draft refs: #1=child SR, #2=parent SR, #3=transform operator.
    let srr_body = crate::step::construct::format_srrwt_complex(1, 2, 3);
    let mut srr = StepGeomItem::new("COMPLEX_INSTANCE");
    srr.args = vec![srr_body];
    srr.refs = vec![child_sr, parent_sr, transform];
    let srr = Arc::new(srr);

    let mut cdsr = StepGeomItem::new("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION");
    cdsr.args = vec!["#1".into(), "#2".into()];
    cdsr.refs = vec![srr, pds];
    Arc::new(cdsr)
}

/// First ShapeRepresentation-like item on a binder next-chain.
pub fn shape_representation_from_binder(binder: &BinderHandle) -> Option<Arc<StepGeomItem>> {
    // `IsKind(STANDARD_TYPE(StepShape_ShapeRepresentation))`: the exact
    // representation types only. `contains` would also match
    // `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` / `SHAPE_REPRESENTATION_RELATIONSHIP`,
    // which sit earlier in the binder chain of an assembly and are not the
    // representation an SDR points at.
    let is_shape_rep = |ty: &str| {
        matches!(
            ty,
            "SHAPE_REPRESENTATION"
                | "ADVANCED_BREP_SHAPE_REPRESENTATION"
                | "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
                | "GEOMETRICALLY_BOUNDED_WIREFRAME_SHAPE_REPRESENTATION"
                | "GEOMETRICALLY_BOUNDED_SURFACE_SHAPE_REPRESENTATION"
                | "FACETED_BREP_SHAPE_REPRESENTATION"
        )
    };
    let mut cur = Some(binder.clone());
    let mut first = None;
    while let Some(b) = cur {
        if let Some(item) = geom_item_arc(&b) {
            if first.is_none() {
                first = Some(item.clone());
            }
            if is_shape_rep(item.type_name.as_str()) {
                return Some(item);
            }
        }
        cur = b.next_result();
    }
    first
}

pub fn shape_mapper(shape: TopoShape) -> FinderHandle {
    ShapeMapper::new(shape)
}

/// `STEPConstruct_Assembly::MakeRelationship` (`cxx:86-143`): the related
/// `PRODUCT_DEFINITION` is read off the `SHAPE_DEFINITION_REPRESENTATION` being
/// written — `SDR->Definition()` is its `PRODUCT_DEFINITION_SHAPE`, whose
/// `Definition()` is the `PRODUCT_DEFINITION`. A repeated instance reuses the
/// one its first transfer wrote instead of minting another product.
pub fn product_definition_of_sdr(sdr: &Arc<StepGeomItem>) -> Option<Arc<StepGeomItem>> {
    let pds = sdr.refs.first()?;
    if !pds.type_name.contains("PRODUCT_DEFINITION_SHAPE") {
        return None;
    }
    let pd = pds.refs.first()?;
    (pd.type_name == "PRODUCT_DEFINITION").then(|| pd.clone())
}

/// First `PRODUCT_DEFINITION` reachable from an SDR on a binder's result chain.
/// The chain also carries the entity-id-only SDR references this actor appends
/// (`transfer_sub_shape`), so only an item with its `Definition()` populated
/// qualifies.
pub fn product_definition_of_binder(binder: &BinderHandle) -> Option<Arc<StepGeomItem>> {
    let mut cur = Some(binder.clone());
    let mut guard = 0usize;
    while let Some(b) = cur {
        guard += 1;
        if guard > 1_000_000 {
            break;
        }
        if let Some(item) = geom_item_arc(&b) {
            if item.type_name.contains("SHAPE_DEFINITION_REPRESENTATION") && !item.refs.is_empty() {
                if let Some(pd) = product_definition_of_sdr(&item) {
                    return Some(pd);
                }
            }
        }
        cur = b.next_result();
    }
    None
}
