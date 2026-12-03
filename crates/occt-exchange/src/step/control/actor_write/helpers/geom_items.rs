use super::*;

pub fn transient_result(item: Arc<dyn std::any::Any + Send + Sync>) -> BinderHandle {
    let b = SimpleBinderOfTransient::new();
    b.set_result(item);
    b
}

pub fn typed_geom_item(binder: &BinderHandle) -> Option<StepGeomItem> {
    geom_item_arc(binder).map(|a| (*a).clone())
}

/// Binder result as shared `StepGeomItem` (preserves Arc identity for dedup).
pub fn geom_item_arc(binder: &BinderHandle) -> Option<Arc<StepGeomItem>> {
    let simple = binder
        .as_any()
        .downcast_ref::<SimpleBinderOfTransient>()?;
    let res = simple.result()?;
    if let Ok(item) = Arc::downcast::<StepGeomItem>(res.clone()) {
        return Some(item);
    }
    if let Some(ent) = res.downcast_ref::<ModelEntity>() {
        return Some(Arc::new(StepGeomItem::new(ent.type_name.clone())));
    }
    None
}

/// Parse `#N` / `(#N)` entity pointers out of a STEP draft argument.
pub fn extract_hash_refs(arg: &str) -> Vec<usize> {
    let mut out = Vec::new();
    let bytes = arg.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'#' {
            i += 1;
            let start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            if i > start {
                if let Ok(n) = std::str::from_utf8(&bytes[start..i])
                    .unwrap_or("")
                    .parse::<usize>()
                {
                    out.push(n);
                }
            }
        } else {
            i += 1;
        }
    }
    out
}

/// Build `StepGeomItem` graphs from draft rows. Local `#N` (1-based index into
/// `drafts`) become `refs`; ids in `external` remap out-of-band entities
/// (APPLICATION_CONTEXT, ShapeRepresentation).
pub fn draft_pairs_to_geom_items(
    drafts: &[(String, Vec<String>)],
    external: &std::collections::HashMap<usize, Arc<StepGeomItem>>,
) -> Vec<Arc<StepGeomItem>> {
    let mut by_id: std::collections::HashMap<usize, Arc<StepGeomItem>> =
        std::collections::HashMap::new();
    let mut items = Vec::with_capacity(drafts.len());
    for (i, (type_name, args)) in drafts.iter().enumerate() {
        let id = i + 1;
        let mut refs = Vec::new();
        for arg in args {
            for n in extract_hash_refs(arg) {
                if let Some(r) = by_id.get(&n) {
                    refs.push(r.clone());
                } else if let Some(r) = external.get(&n) {
                    refs.push(r.clone());
                } else {
                    refs.push(Arc::new(StepGeomItem::with_id("EXTERNAL_REF", n as i32)));
                }
            }
        }
        let item = Arc::new(
            StepGeomItem::new(type_name.clone())
                .with_refs(refs)
                .with_args(args.clone()),
        );
        by_id.insert(id, item.clone());
        items.push(item);
    }
    items
}

pub fn part_drafts_to_geom_items(
    drafts: &[crate::step::construct::PartDraft],
    external: &std::collections::HashMap<usize, Arc<StepGeomItem>>,
) -> Vec<Arc<StepGeomItem>> {
    let pairs: Vec<(String, Vec<String>)> = drafts
        .iter()
        .map(|d| (d.type_name.clone(), d.args.clone()))
        .collect();
    draft_pairs_to_geom_items(&pairs, external)
}

/// Depth-first AddWithRefs with Arc-pointer dedup so shared children
/// (APPLICATION_CONTEXT, Product, ...) are added once.
pub fn add_geom_item_with_refs(
    model: &crate::if_select::interface::SharedModelTable,
    item: &Arc<StepGeomItem>,
    seen: &mut std::collections::HashMap<*const StepGeomItem, i32>,
) -> i32 {
    let key = Arc::as_ptr(item);
    if let Some(&n) = seen.get(&key) {
        return n;
    }
    // `Interface_InterfaceModel::AddWithRefs` adds an object only when it has no
    // model number yet; an item that already carries one (`entity_id`, e.g. the
    // SDR passed down to `TransferSubShape`) is a reference to that entity, not
    // a new record. Emitting it anew would duplicate the entity as a placeholder
    // with empty arguments.
    if let Some(id) = item.entity_id {
        seen.insert(key, id);
        return id;
    }
    let effective = item.effective_refs();
    let mut shared: Vec<i32> = effective
        .iter()
        .map(|r| add_geom_item_with_refs(model, r, seen))
        .collect();
    let assoc = item.assoc_geom.lock().unwrap().clone();
    for r in &assoc {
        shared.push(add_geom_item_with_refs(model, r, seen));
    }
    let mut ent = item.as_entity();
    ent.shared = shared;
    let n = model.add_entity(ent);
    seen.insert(key, n);
    n
}

/// Walk a binder next-chain and AddWithRefs every `StepGeomItem` result.
pub fn commit_binder_chain_to_model(
    model: &crate::if_select::interface::SharedModelTable,
    binder: &BinderHandle,
) {
    let mut seen = std::collections::HashMap::new();
    let mut cur = Some(binder.clone());
    while let Some(b) = cur {
        if let Some(item) = geom_item_arc(&b) {
            let _ = add_geom_item_with_refs(model, &item, &mut seen);
        }
        cur = b.next_result();
    }
}
