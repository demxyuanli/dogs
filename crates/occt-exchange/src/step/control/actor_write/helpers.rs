//! Helpers from `STEPControl_ActorWrite.cxx` (hasGeometry / IsManifold /
//! UsedTolerance / getNMSSR / separateShape / mergeInfo / transferVertex).

use std::sync::Arc;

use occt_topo::abs::ShapeType;
use occt_topo::brep_tool::BRepTool;
use occt_topo::builder::TopoBuilder;
use occt_topo::shape::{Compound, Edge, Face, TopoShape};
use occt_topo::topo_tools::{
    children_keep_orientation, explorer_shapes, explorer_shapes_avoiding, is_same, shapes_of,
    AncestorMap,
};

use crate::if_select::graph::EntityId;
use crate::if_select::interface::Msg;
use crate::if_select::interface::ModelEntity;
use crate::transfer::binder::{BinderHandle, SimpleBinderOfTransient};
use crate::transfer::finder::{FinderHandle, ShapeMapper};
use crate::transfer::process::FinderProcess;
use crate::transfer_brep::result_from_shape;

use super::super::write_params::{StepDataFactors, StepWriteParams};

/// STEP representation / topology item bound into FinderProcess.
///
/// Carries nested refs and numeric fields so TopoDSToStep makers emit real
/// geometry trees (CARTESIAN_POINT / DIRECTION / EDGE_CURVE / ...) instead of
/// bare type-name drafts.
#[derive(Debug)]
pub struct StepGeomItem {
    pub type_name: String,
    pub entity_id: Option<EntityId>,
    /// Nested STEP items (Init attributes that are entity refs).
    pub refs: Vec<Arc<StepGeomItem>>,
    /// Refs filled in after the handle was shared, mirroring an OCCT handle
    /// that is `Init`-ed without items and gets them later through a setter on
    /// the same object (`ShapeRepresentation::SetItems`,
    /// `ActorWrite.cxx:1817-1885`). When `Some`, it replaces `refs` at emit
    /// time; the assembled compound's `ShapeRepresentation` is created before
    /// its component loop (so every child `CDSR` can name it) and only then
    /// receives its item list.
    pub late_refs: std::sync::Mutex<Option<Vec<Arc<StepGeomItem>>>>,
    /// `SURFACE_CURVE` / `SEAM_CURVE` associated_geometry slots filled later by
    /// `MakeStepFace` without replacing the Arc EdgeCurve already holds
    /// (`MakeStepFace.cxx:447-458` mutates the same handle).
    pub assoc_geom: std::sync::Mutex<Vec<Arc<StepGeomItem>>>,
    /// Numeric / boolean payload (coords, scale, same_sense as 0/1).
    pub reals: Vec<f64>,
    pub name: String,
    /// OwnParams text when known (`Part` / `ContextTool` drafts). `#N` inside
    /// are remapped via [`ModelEntity::shared`] at WriteFile time.
    pub args: Vec<String>,
}

impl Clone for StepGeomItem {
    fn clone(&self) -> Self {
        Self {
            type_name: self.type_name.clone(),
            entity_id: self.entity_id,
            refs: self.refs.clone(),
            late_refs: std::sync::Mutex::new(self.late_refs.lock().unwrap().clone()),
            assoc_geom: std::sync::Mutex::new(self.assoc_geom.lock().unwrap().clone()),
            reals: self.reals.clone(),
            name: self.name.clone(),
            args: self.args.clone(),
        }
    }
}

impl StepGeomItem {
    pub fn new(type_name: impl Into<String>) -> Self {
        Self {
            type_name: type_name.into(),
            entity_id: None,
            refs: Vec::new(),
            late_refs: std::sync::Mutex::new(None),
            assoc_geom: std::sync::Mutex::new(Vec::new()),
            reals: Vec::new(),
            name: String::new(),
            args: Vec::new(),
        }
    }

    pub fn with_id(type_name: impl Into<String>, id: EntityId) -> Self {
        Self {
            type_name: type_name.into(),
            entity_id: Some(id),
            refs: Vec::new(),
            late_refs: std::sync::Mutex::new(None),
            assoc_geom: std::sync::Mutex::new(Vec::new()),
            reals: Vec::new(),
            name: String::new(),
            args: Vec::new(),
        }
    }

    /// Push a PCURVE into associated_geometry (shared-handle safe).
    pub fn push_assoc(&self, r: Arc<StepGeomItem>) {
        self.assoc_geom.lock().unwrap().push(r);
    }

    /// Replace associated_geometry slot `i` (0-based among assoc slots).
    pub fn set_assoc(&self, i: usize, r: Arc<StepGeomItem>) {
        let mut g = self.assoc_geom.lock().unwrap();
        if i < g.len() {
            g[i] = r;
        } else if i == g.len() {
            g.push(r);
        }
    }

    pub fn assoc_len(&self) -> usize {
        self.assoc_geom.lock().unwrap().len()
    }

    pub fn with_refs(mut self, refs: Vec<Arc<StepGeomItem>>) -> Self {
        self.refs = refs;
        self
    }

    pub fn with_reals(mut self, reals: Vec<f64>) -> Self {
        self.reals = reals;
        self
    }

    pub fn with_args(mut self, args: Vec<String>) -> Self {
        self.args = args;
        self
    }

    pub fn push_ref(&mut self, r: Arc<StepGeomItem>) {
        self.refs.push(r);
    }

    /// `ShapeRepresentation::SetItems` on an already-shared handle: the item
    /// list of a representation created before its component loop
    /// (`ActorWrite.cxx:1878-1879`).
    pub fn set_late_refs(&self, refs: Vec<Arc<StepGeomItem>>) {
        *self.late_refs.lock().unwrap() = Some(refs);
    }

    /// Refs to emit: the late-filled list once a setter ran, else the `Init`
    /// list.
    pub fn effective_refs(&self) -> Vec<Arc<StepGeomItem>> {
        match self.late_refs.lock().unwrap().clone() {
            Some(r) => r,
            None => self.refs.clone(),
        }
    }

    pub fn as_entity(&self) -> ModelEntity {
        ModelEntity::new(self.type_name.clone(), Arc::new(self.clone()) as _)
    }
}

/// `hasGeometry` (`ActorWrite.cxx:163-214`).
pub fn has_geometry(shape: &TopoShape) -> bool {
    match shape.shape_type() {
        ShapeType::Vertex => true,
        ShapeType::Edge => {
            let Some(edge) = Edge::wrap(shape.clone()) else {
                return false;
            };
            if BRepTool::edge_curve(&edge).is_some() {
                return true;
            }
            if BRepTool::edge_polygon3d(&edge).is_some() {
                return true;
            }
            // Residual: CurveOnSurface / Regularity / PolygonOnTriangulation
            // without a 3d curve (ActorWrite.cxx:179-181).
            false
        }
        ShapeType::Face => {
            let Some(face) = Face::wrap(shape.clone()) else {
                return false;
            };
            BRepTool::face_surface(&face).is_some()
        }
        _ => {
            for sub in children_keep_orientation(shape) {
                if !has_geometry(&sub) {
                    return false;
                }
            }
            true
        }
    }
}

/// `IsManifoldShape` (`ActorWrite.cxx:222-275`).
pub fn is_manifold_shape(shape: &TopoShape) -> bool {
    let b = TopoBuilder::new();
    let mut direct = Compound::new();
    for child in children_keep_orientation(shape) {
        if child.shape_type() != ShapeType::Compound {
            b.add_compound(&mut direct, &child);
        }
    }
    let map = AncestorMap::map_shapes_and_ancestors(&direct.0, ShapeType::Edge, ShapeType::Face);
    for i in 0..map.length() {
        let edge_sh = map.find_key(i);
        if let Some(edge) = Edge::wrap(edge_sh.clone()) {
            if BRepTool::is_degenerated(&edge) {
                continue;
            }
        }
        if map.ancestors(i).len() > 2 {
            return false;
        }
    }
    true
}

/// `UsedTolerance` (`ActorWrite.cxx:664-691`).
pub fn used_tolerance(params: &StepWriteParams, mytoler: f64, shape: &TopoShape) -> f64 {
    let mut tol = mytoler;
    let tolmod = params.write_precision_mode;
    if tol <= 0.0 && tolmod == 2 {
        tol = params.write_precision_val;
    }
    if tol <= 0.0 {
        let mut stu = occt_topo::shhealing::ShapeAnalysisShapeTolerance::new();
        tol = stu.tolerance(shape, tolmod, ShapeType::Shape);
        if std::env::var_os("ZZ_TOL_TRACE").is_some() {
            let mut lo = occt_topo::shhealing::ShapeAnalysisShapeTolerance::new();
            let mut hi = occt_topo::shhealing::ShapeAnalysisShapeTolerance::new();
            eprintln!(
                "ZZTOL mode={tolmod} avg={:.17e} min={:.17e} max={:.17e}",
                tol,
                lo.tolerance(shape, -1, ShapeType::Shape),
                hi.tolerance(shape, 1, ShapeType::Shape)
            );
            use occt_topo::abs::ShapeType as ST;
            use occt_topo::brep_tool::BRepTool as BT;
            for (name, ty) in [
                ("face", ST::Face),
                ("edge", ST::Edge),
                ("vertex", ST::Vertex),
            ] {
                let mut hist: std::collections::BTreeMap<u64, (usize, f64)> =
                    std::collections::BTreeMap::new();
                let mut n = 0usize;
                let mut push = |t: f64| {
                    let e = hist.entry(t.to_bits()).or_insert((0, t));
                    e.0 += 1;
                    n += 1;
                };
                match ty {
                    ST::Face => {
                        for f in occt_topo::topo_tools::faces_of(shape) {
                            push(BT::face_tolerance(&f));
                        }
                    }
                    ST::Edge => {
                        for e in occt_topo::topo_tools::edges_of(shape) {
                            push(BT::edge_tolerance(&e));
                        }
                    }
                    _ => {
                        for v in occt_topo::topo_tools::vertices_of(shape) {
                            push(BT::vertex_tolerance(&v));
                        }
                    }
                }
                eprintln!("ZZTOL {name} n={n}");
                for (_, (cnt, t)) in hist {
                    eprintln!("ZZTOL   {name} tol={t:.17e} x{cnt}");
                }
            }
        }
        // `ActorWrite.cxx:683`: round to 1-2-5 (`Interface_MSG::Intervalled`).
        tol = Msg::intervalled(tol * 1.5, 3, false);
    }
    if tol == 0.0 {
        tol = 1.0e-7;
    }
    tol
}

/// `getNMSSRForGroup` (`ActorWrite.cxx:292-331`).
pub fn get_nmssr_for_group(
    shape_group: Option<&[TopoShape]>,
    fp: &FinderProcess,
) -> (Arc<StepGeomItem>, bool) {
    if let Some(group) = shape_group {
        for sh in group {
            if let Some(binder) = result_from_shape(fp, sh) {
                if let Some(item) = typed_geom_item(&binder) {
                    if item.type_name.contains("NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION") {
                        return (Arc::new(item), false);
                    }
                }
            }
        }
    }
    (
        Arc::new(StepGeomItem::new(
            "NON_MANIFOLD_SURFACE_SHAPE_REPRESENTATION",
        )),
        true,
    )
}

/// `mergeInfoForNM` (`ActorWrite.cxx:337-370`).
///
/// Remaps FACE binders from ShapeProcess_ShapeContext::Map originals onto
/// healed result shapes when a context is supplied.
pub fn merge_info_for_nm(fp: &FinderProcess, info: Option<&dyn std::any::Any>) {
    let Some(info) = info else {
        return;
    };
    let Some(ctx) = info.downcast_ref::<occt_topo::shape_process::ShapeProcessShapeContext>() else {
        return;
    };
    for (orig, res) in ctx.map().pairs() {
        if orig.shape_type() != ShapeType::Face {
            continue;
        }
        let Some(orig_binder) = result_from_shape(fp, orig) else {
            continue;
        };
        let res_mapper = shape_mapper(res.clone());
        fp.bind(res_mapper, orig_binder);
    }
}

/// `separateShapeToSoloVertex` (`ActorWrite.cxx:374-404`).
pub fn separate_shape_to_solo_vertex(shape: &TopoShape, vertices: &mut Vec<TopoShape>) -> bool {
    match shape.shape_type() {
        ShapeType::Compound => {
            for sub in children_keep_orientation(shape) {
                if !separate_shape_to_solo_vertex(&sub, vertices) {
                    return false;
                }
            }
            true
        }
        ShapeType::Vertex => {
            vertices.push(shape.clone());
            true
        }
        _ => {
            vertices.clear();
            false
        }
    }
}

/// `transferVertex` (`ActorWrite.cxx:746-776`).
pub fn transfer_vertex(
    fp: &FinderProcess,
    gss: &mut Vec<StepGeomItem>,
    shape: &TopoShape,
    factors: &StepDataFactors,
) -> bool {
    use occt_topo::shape::Vertex;
    let Some(v) = Vertex::wrap(shape.clone()) else {
        return false;
    };
    let mut tool = crate::step::topo_to_step::Tool::new(false, 1);
    let mut mk = crate::step::topo_to_step::MakeStepVertex::new();
    mk.init(&v, &mut tool, fp, factors, 0);
    if let Some(item) = mk.value() {
        gss.push((*item).clone());
        true
    } else {
        false
    }
}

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

/// Remap `#N` in draft args to model entity numbers in `shared` order
/// (same order as [`extract_hash_refs`] walked when building refs).
pub fn remap_draft_args(args: &[String], shared: &[i32]) -> String {
    let mut si = 0usize;
    let mut out = Vec::with_capacity(args.len());
    for arg in args {
        out.push(remap_one_arg(arg, shared, &mut si));
    }
    out.join(",")
}

fn remap_one_arg(arg: &str, shared: &[i32], si: &mut usize) -> String {
    let bytes = arg.as_bytes();
    let mut i = 0;
    let mut s = String::with_capacity(arg.len());
    while i < bytes.len() {
        if bytes[i] == b'#' {
            i += 1;
            let start = i;
            while i < bytes.len() && bytes[i].is_ascii_digit() {
                i += 1;
            }
            if i > start {
                if let Some(&n) = shared.get(*si) {
                    s.push('#');
                    s.push_str(&n.to_string());
                    *si += 1;
                } else {
                    s.push('#');
                    s.push_str(std::str::from_utf8(&bytes[start..i]).unwrap_or("0"));
                }
            } else {
                s.push('#');
            }
        } else {
            s.push(bytes[i] as char);
            i += 1;
        }
    }
    s
}

fn format_step_real(v: f64) -> String {
    // Same STEP real spelling as WriteCtx (`format::step_real`).
    crate::step::format::step_real(v)
}

/// Trailing attribute is STEP LOGICAL (same_sense / orientation / self_intersect).
fn trailing_logical_type(ty: &str) -> bool {
    matches!(
        ty,
        "EDGE_CURVE"
            | "ORIENTED_EDGE"
            | "ADVANCED_FACE"
            | "FACE_SURFACE"
            | "FACE_BOUND"
            | "FACE_OUTER_BOUND"
            | "EDGE_LOOP"
            | "POLY_LOOP"
            | "OFFSET_SURFACE"
            | "ORIENTED_CLOSED_SHELL"
    )
}

fn format_logical(r: f64) -> String {
    if r > 0.5 {
        ".T.".into()
    } else {
        ".F.".into()
    }
}

/// Physical-file DATA line for one model entity (`StepData` OwnParams stand-in).
///
/// Layouts mirror `WriteCtx` / `format.rs` emit strings (VERTEX_POINT, EDGE_*,
/// FACE_*, shells, ShapeRepresentation, analytic geom).
pub fn format_step_geom_entity(id: i32, item: &StepGeomItem, shared: &[i32]) -> String {
    let ty = item.type_name.as_str();
    // Complex SELECT / AND instances (rational B-spline surface, unit context).
    if ty == "COMPLEX_INSTANCE" {
        let body = remap_draft_args(&item.args, shared);
        return format!("#{id}={body};\n");
    }
    if !item.args.is_empty() {
        let body = remap_draft_args(&item.args, shared);
        return format!("#{id}={ty}({body});\n");
    }
    if shared.is_empty() && item.reals.is_empty() && item.name.is_empty() {
        return format!("#{id}={ty}(*);\n");
    }
    let name = if item.name.is_empty() {
        "''".to_string()
    } else {
        format!("'{}'", item.name.replace('\'', "''"))
    };
    let list_refs = |ids: &[i32]| {
        format!(
            "({})",
            ids.iter()
                .map(|s| format!("#{s}"))
                .collect::<Vec<_>>()
                .join(",")
        )
    };
    let trailing = |reals: &[f64], as_logical: bool| -> Vec<String> {
        let n = reals.len();
        reals
            .iter()
            .enumerate()
            .map(|(i, &r)| {
                if as_logical && i + 1 == n {
                    format_logical(r)
                } else {
                    format_step_real(r)
                }
            })
            .collect()
    };
    let mut parts: Vec<String> = Vec::new();
    match ty {
        "CARTESIAN_POINT" | "DIRECTION" => {
            parts.push(name);
            if !item.reals.is_empty() {
                let coords = item
                    .reals
                    .iter()
                    .map(|r| format_step_real(*r))
                    .collect::<Vec<_>>()
                    .join(",");
                parts.push(format!("({coords})"));
            } else {
                parts.push("()".into());
            }
        }
        // RWOrientedEdge: name, *, *, edge_element, orientation
        "ORIENTED_EDGE" => {
            parts.push(name);
            parts.push("*".into());
            parts.push("*".into());
            if let Some(&e) = shared.first() {
                parts.push(format!("#{e}"));
            }
            parts.extend(trailing(&item.reals, true));
        }
        // `RWStepShape_RWOrientedClosedShell`: name, *, closed_shell, orientation
        // (`TopoDSToStep_MakeBrepWithVoids.cxx:197-203` voids use `.F.`).
        "ORIENTED_CLOSED_SHELL" => {
            parts.push(name);
            parts.push("*".into());
            if let Some(&e) = shared.first() {
                parts.push(format!("#{e}"));
            } else {
                parts.push("$".into());
            }
            parts.extend(trailing(&item.reals, true));
        }
        // EDGE_CURVE: name, vertex1, vertex2, edge_geometry, same_sense.
        // Degenerate apex edges omit geometry (`TopoDSToStep` null MkCurve) → `$`.
        "EDGE_CURVE" => {
            parts.push(name);
            match shared.len() {
                0 => {
                    parts.push("$".into());
                    parts.push("$".into());
                    parts.push("$".into());
                }
                1 => {
                    parts.push(format!("#{}", shared[0]));
                    parts.push("$".into());
                    parts.push("$".into());
                }
                2 => {
                    parts.push(format!("#{}", shared[0]));
                    parts.push(format!("#{}", shared[1]));
                    parts.push("$".into());
                }
                _ => {
                    parts.push(format!("#{}", shared[0]));
                    parts.push(format!("#{}", shared[1]));
                    parts.push(format!("#{}", shared[2]));
                }
            }
            parts.extend(trailing(&item.reals, true));
        }
        // SURFACE_CURVE / SEAM_CURVE (`RWStepGeom_RWSurfaceCurve`):
        // name, curve_3d, associated_geometry LIST[1:2], master_representation.
        // MakeStepEdge seeds `($,$)`; MakeStepFace fills PCURVE slots later.
        "SURFACE_CURVE" | "SEAM_CURVE" => {
            parts.push(name);
            if let Some(&c) = shared.first() {
                parts.push(format!("#{c}"));
            } else {
                parts.push("$".into());
            }
            if shared.len() > 1 {
                let mut slots: Vec<String> = shared[1..]
                    .iter()
                    .map(|s| format!("#{s}"))
                    .collect();
                while slots.len() < 2 {
                    slots.push("$".into());
                }
                parts.push(format!("({})", slots.join(",")));
            } else {
                parts.push("($,$)".into());
            }
            parts.push(".PCURVE_S1.".into());
        }
        // name + SET/LIST of entities
        "EDGE_LOOP"
        | "POLY_LOOP"
        | "CLOSED_SHELL"
        | "OPEN_SHELL"
        | "SHELL_BASED_SURFACE_MODEL"
        | "GEOMETRIC_CURVE_SET"
        | "GEOMETRIC_SET"
        | "TESSELLATED_GEOMETRIC_SET"
        | "TESSELLATED_SHELL"
        | "TESSELLATED_STRUCTURED_ITEM_LIST" => {
            parts.push(name);
            parts.push(list_refs(shared));
            parts.extend(trailing(&item.reals, false));
        }
        // ADVANCED_FACE / FACE_SURFACE: name, (bounds), face_geometry, same_sense
        "ADVANCED_FACE" | "FACE_SURFACE" => {
            parts.push(name);
            if shared.is_empty() {
                parts.push("()".into());
            } else if shared.len() == 1 {
                parts.push("()".into());
                parts.push(format!("#{}", shared[0]));
            } else {
                let (bounds, surf) = shared.split_at(shared.len() - 1);
                parts.push(list_refs(bounds));
                parts.push(format!("#{}", surf[0]));
            }
            parts.extend(trailing(&item.reals, true));
        }
        // BREP_WITH_VOIDS: name, outer, (voids)
        "BREP_WITH_VOIDS" | "FACETED_BREP_AND_BREP_WITH_VOIDS" => {
            parts.push(name);
            if shared.is_empty() {
                parts.push("$".into());
                parts.push("()".into());
            } else {
                parts.push(format!("#{}", shared[0]));
                parts.push(list_refs(&shared[1..]));
            }
            parts.extend(trailing(&item.reals, false));
        }
        // ShapeRepresentationRelationship: name, description, rep_1, rep_2
        "SHAPE_REPRESENTATION_RELATIONSHIP" => {
            parts.push(name);
            parts.push("''".into());
            for &s in shared {
                parts.push(format!("#{s}"));
            }
        }
        // ShapeRepresentation*: name, (items), context_of_items
        _ if is_shape_representation_type(ty) => {
            parts.push(name);
            if shared.is_empty() {
                parts.push("()".into());
            } else if shared.len() == 1 {
                parts.push("()".into());
                parts.push(format!("#{}", shared[0]));
            } else {
                let (items, ctx) = shared.split_at(shared.len() - 1);
                parts.push(list_refs(items));
                parts.push(format!("#{}", ctx[0]));
            }
            parts.extend(trailing(&item.reals, false));
        }
        _ => {
            parts.push(name);
            for &s in shared {
                parts.push(format!("#{s}"));
            }
            parts.extend(trailing(
                &item.reals,
                trailing_logical_type(ty),
            ));
        }
    }
    format!("#{id}={ty}({});\n", parts.join(","))
}

/// `STEPConstruct_UnitContext::Init` geom context
/// (`STEPConstruct_UnitContext.cxx:61-191`; `data/Cylinder.step:135-143`):
/// length + plane-angle + solid-angle units, `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT`,
/// and `WriteUnit`-selected length unit.
pub fn make_geom_rep_context_with_units(params: &StepWriteParams, tol: f64) -> Arc<StepGeomItem> {
    let len_unit = make_length_unit_item(params.write_unit);
    // The SI unit partials carry no `NAMED_UNIT` dimensions argument: OCCT
    // builds them as `StepBasic_SiUnitAndPlaneAngleUnit` /
    // `StepBasic_SiUnitAndSolidAngleUnit` and calls
    // `Init(false, StepBasic_spMilli, sunRadian|sunSteradian)`
    // (`STEPConstruct_UnitContext.cxx:152-167`), which leaves the inherited
    // `StepBasic_NamedUnit::Dimensions` null, and the writer prints it as `*`
    // (`( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) )`). Attaching a
    // `DIMENSIONAL_EXPONENTS` to the ref list here emits an entity per unit that
    // nothing references: Honda rt-step wrote 177 of them against OCCT's none.
    let mut ang_unit = StepGeomItem::new("COMPLEX_INSTANCE");
    ang_unit.args = vec!["(NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.))".into()];
    let ang_unit = Arc::new(ang_unit);

    let mut sol_unit = StepGeomItem::new("COMPLEX_INSTANCE");
    sol_unit.args =
        vec!["(NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT())".into()];
    let sol_unit = Arc::new(sol_unit);

    // `cxx:184`: Tol3d / LengthFactor — LengthFactor ≈ write_length_unit when
    // cascade is mm (local=1).
    let lf = if params.write_length_unit > 0.0 {
        params.write_length_unit
    } else {
        1.0
    };
    let unc_val = tol / lf;
    let mut unc = StepGeomItem::new("UNCERTAINTY_MEASURE_WITH_UNIT");
    unc.refs = vec![len_unit.clone()];
    unc.args = vec![
        format!("LENGTH_MEASURE({unc_val})"),
        "#1".into(),
        "'distance_accuracy_value'".into(),
        "'confusion accuracy'".into(),
    ];
    let unc = Arc::new(unc);

    // `#N` placeholders are substituted *sequentially* from `refs` by
    // `remap_draft_args`, not by number: the token order here must equal
    // `ctx.refs`. The uncertainty token comes first in the body
    // (`STEPConstruct_UnitContext.cxx:170-188`), so it is also first in refs;
    // otherwise `GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT` ends up pointing at the
    // length unit and the units list swallows the uncertainty, which makes the
    // reader fall back to `read.precision.val` (1e-3) for `preci`.
    let body = "(GEOMETRIC_REPRESENTATION_CONTEXT(3) \
                GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#1)) \
                GLOBAL_UNIT_ASSIGNED_CONTEXT((#2,#3,#4)) \
                REPRESENTATION_CONTEXT('Context #1','3D Context with UNIT and UNCERTAINTY'))"
        .to_string();
    let mut ctx = StepGeomItem::new("COMPLEX_INSTANCE");
    ctx.refs = vec![unc, len_unit, ang_unit, sol_unit];
    ctx.args = vec![body];
    Arc::new(ctx)
}

/// Length unit OwnParams for `WriteUnit` (`UnitContext.cxx:81-151`).
///
/// SI arm: `StepBasic_SiUnitAndLengthUnit::Init(true, siPref, sunMetre)`
/// (`STEPConstruct_UnitContext.cxx:123-126`) leaves `NamedUnit::Dimensions`
/// null, so the record is `(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))`
/// with no `DIMENSIONAL_EXPONENTS` reference. Conversion arm (INCH / FOOT / MILE
/// / MIL / MICROINCH): `StepBasic_ConversionBasedUnitAndLengthUnit::Init`
/// (`cxx:138-145`) *does* take `theDimExp`, giving the reference form
/// `(CONVERSION_BASED_UNIT('INCH',#2)LENGTH_UNIT()NAMED_UNIT(#1))` — the same
/// layout the reader hands back for a degree angle,
/// `(CONVERSION_BASED_UNIT('DEGREE',#20)NAMED_UNIT(#19)PLANE_ANGLE_UNIT())`.
fn make_length_unit_item(write_unit: i32) -> Arc<StepGeomItem> {
    match write_unit_si_prefix(write_unit) {
        Some(si) => {
            let mut len_unit = StepGeomItem::new("COMPLEX_INSTANCE");
            len_unit.args = vec![format!("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT({si}))")];
            Arc::new(len_unit)
        }
        None => {
            let (name, scale) = write_unit_conversion(write_unit);
            let len_dim = Arc::new(
                StepGeomItem::new("DIMENSIONAL_EXPONENTS")
                    .with_args(vec!["1.,0.,0.,0.,0.,0.,0.".into()]),
            );
            let mut si_base = StepGeomItem::new("COMPLEX_INSTANCE");
            si_base.args =
                vec!["(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))".into()];
            let si_base = Arc::new(si_base);
            let mut measure = StepGeomItem::new("LENGTH_MEASURE_WITH_UNIT");
            measure.refs = vec![si_base];
            measure.args = vec![format!("LENGTH_MEASURE({scale})"), "#1".into()];
            let measure = Arc::new(measure);
            let mut len_unit = StepGeomItem::new("COMPLEX_INSTANCE");
            len_unit.refs = vec![len_dim, measure];
            // `#N` tokens expand sequentially from `refs`, so `#1` is the
            // dimensional exponent the inherited `NAMED_UNIT` carries and `#2`
            // the conversion factor.
            len_unit.args = vec![format!(
                "(CONVERSION_BASED_UNIT('{name}',#2) LENGTH_UNIT() NAMED_UNIT(#1))"
            )];
            Arc::new(len_unit)
        }
    }
}

/// SI length body suffix (prefix + `.METRE.`), or `None` for conversion units.
fn write_unit_si_prefix(write_unit: i32) -> Option<&'static str> {
    match write_unit {
        6 => Some("$,.METRE."),
        7 => Some(".KILO.,.METRE."),
        9 => Some(".MICRO.,.METRE."),
        10 => Some(".CENTI.,.METRE."),
        // 2 = MM default; unknown → MM
        1 | 4 | 5 | 8 | 11 => None,
        _ => Some(".MILLI.,.METRE."),
    }
}

fn write_unit_conversion(write_unit: i32) -> (&'static str, f64) {
    match write_unit {
        1 => ("INCH", 25.4),
        4 => ("FOOT", 304.8),
        5 => ("MILE", 1_609_344.0),
        8 => ("MIL", 0.0254),
        11 => ("MICROINCH", 0.0000254),
        _ => ("INCH", 25.4),
    }
}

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

pub fn collect_by_type(shape: &TopoShape, ty: ShapeType) -> Vec<TopoShape> {
    explorer_shapes(shape, ty)
}

pub fn collect_by_type_avoiding(
    shape: &TopoShape,
    ty: ShapeType,
    avoid: ShapeType,
) -> Vec<TopoShape> {
    explorer_shapes_avoiding(shape, ty, avoid)
}

pub fn direct_children(shape: &TopoShape) -> Vec<TopoShape> {
    children_keep_orientation(shape)
}

pub fn make_compound_of(shapes: &[TopoShape]) -> TopoShape {
    let b = TopoBuilder::new();
    b.make_compound_of(shapes).0
}

pub fn same_shape(a: &TopoShape, b: &TopoShape) -> bool {
    is_same(a, b)
}

pub fn shells_of_solid(solid: &TopoShape) -> Vec<TopoShape> {
    shapes_of(solid, ShapeType::Shell)
}
