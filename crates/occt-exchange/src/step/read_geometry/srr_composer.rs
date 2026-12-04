//! `SsrComposer` — `CONTEXT_DEPENDENT_SHAPE_REPRESENTATION` transfer.

// ---------------------------------------------------------------------------
// SHAPE_REPRESENTATION_RELATIONSHIP composition
// (`STEPControl_ActorRead::TransferRelatedSRR` and friends)
// ---------------------------------------------------------------------------

use super::super::prelude::*;
use super::*;

// Diagnostic only (DOGS_STEP_TIME / DOGS_FIX_TIME): `TransferEntity(ShapeRepresentation)`
// total. Only the outermost `rep_shape` accumulates, so a related-SRR recursion
// is not counted twice.
mod rep_time {
    use std::sync::atomic::{AtomicU64, Ordering};
    use std::cell::Cell;

    pub(super) static T: AtomicU64 = AtomicU64::new(0);
    pub(super) static N: AtomicU64 = AtomicU64::new(0);

    thread_local! {
        static DEPTH: Cell<usize> = const { Cell::new(0) };
    }

    pub(super) fn on() -> bool {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| {
            std::env::var_os("DOGS_STEP_TIME").is_some()
                || std::env::var_os("DOGS_FIX_TIME").is_some()
        })
    }

    /// Marks a top-level entry and returns the matching guard flag.
    pub(super) fn enter() -> bool {
        if !on() {
            return false;
        }
        DEPTH.with(|d| {
            let outer = d.get() == 0;
            d.set(d.get() + 1);
            outer
        })
    }

    pub(super) fn leave(outer: bool, t: std::time::Instant) {
        DEPTH.with(|d| d.set(d.get().saturating_sub(1)));
        if outer {
            T.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
            N.fetch_add(1, Ordering::Relaxed);
        }
    }

    pub(super) fn dump() {
        if !on() {
            return;
        }
        eprintln!(
            "STEP_REP_TIME reps={} total={:.2}s",
            N.load(Ordering::Relaxed),
            T.load(Ordering::Relaxed) as f64 / 1e9
        );
    }
}

/// Print the `ShapeRepresentation` transfer total.
pub(in crate::step) fn dump_rep_time() {
    rep_time::dump();
}

/// Composes shape representations the way `STEPControl_ActorRead` does.
///
/// * `TransferEntity(ShapeRepresentation, …)` (`STEPControl_ActorRead.cxx:2048-2092`):
///   the representation's own shape, then — when `read.step.shape.relationship`
///   is set, which defaults to true (`DESTEP_Parameters.hxx:170`) — every shape
///   `TransferRelatedSRR` composes for the relations sharing it. A single child
///   binds that shape, more than one binds a compound; a non-null related result
///   replaces the single result (`cxx:2077-2089`).
/// * `TransferRelatedSRR` (`cxx:2679-2729`): `theCund` grows with each related
///   shape and the **last** one is returned (`cxx:2724-2728`).
/// * `TransferEntity(SRR, …)` (`cxx:1337-1433`): for `nbrep` 1/2 take `Rep1` or
///   `Rep2` (0 takes both), compose them, and apply the `ComputeSRRWT`
///   transformation to the single result or to the compound (`cxx:1408-1417`).
///
/// `TransferRelatedSRR` also handles `MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP`
/// and (when enabled) `CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP`
/// (`cxx:2707-2721`). `TransferEntity(NAUO, …)` (`cxx:859-981`) lives in
/// [`crate::step::read_assembly`].
pub(in crate::step) struct SsrComposer<'a, 'r> {
    resolver: &'a Resolver<'r>,
    records: &'a HashMap<usize, Record>,
    names: RefCell<HashMap<usize, String>>,
    cache: RefCell<HashMap<usize, Option<TopoShape>>>,
    in_progress: RefCell<HashSet<usize>>,
    relations: RelationIndex,
}

/// `Interface_Graph::Sharings(theRep)` restricted to the relationship entities
/// `TransferRelatedSRR` walks (`cxx:2679-2729`). OCCT builds the graph once per
/// work session and queries it per representation; the port's records live in a
/// map, so the same index is built in entity order and each `Vec` comes out
/// sorted by entity number, which is the order `aGraph.Sharings` walks.
pub(in crate::step) struct RelationIndex {
    by_rep: HashMap<usize, Vec<(usize, &'static str)>>,
    read_cgrr: bool,
}

impl RelationIndex {
    fn new(records: &HashMap<usize, Record>, read_cgrr: bool) -> Self {
        let mut by_rep: HashMap<usize, Vec<(usize, &'static str)>> = HashMap::new();
        let mut ids: Vec<usize> = records.keys().copied().collect();
        ids.sort_unstable();
        for id in ids {
            let Some(r) = records.get(&id) else { continue };
            let ty = r.type_name.as_str();
            let kind = if ty == "SHAPE_REPRESENTATION_RELATIONSHIP"
                || ty == "SHAPE_REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"
            {
                "srr"
            } else if ty == "MECHANICAL_DESIGN_AND_DRAUGHTING_RELATIONSHIP" {
                "mdadr"
            } else if read_cgrr && ty == "CONSTRUCTIVE_GEOMETRY_REPRESENTATION_RELATIONSHIP" {
                "cgrr"
            } else {
                continue;
            };
            let rep1 = r.args.get(2).and_then(|a| parse_ref(a));
            let rep2 = r.args.get(3).and_then(|a| parse_ref(a));
            let mut hit = |rep: usize| by_rep.entry(rep).or_default().push((id, kind));
            match (rep1, rep2) {
                // One relation carries one entry per representation
                // (`rep1 == rep2` is a single sharing, not two).
                (Some(a), Some(b)) if a == b => hit(a),
                (a, b) => {
                    if let Some(a) = a {
                        hit(a);
                    }
                    if let Some(b) = b {
                        hit(b);
                    }
                }
            }
        }
        Self { by_rep, read_cgrr }
    }

    fn relations(&self, rep_id: usize) -> &[(usize, &'static str)] {
        self.by_rep.get(&rep_id).map(Vec::as_slice).unwrap_or(&[])
    }
}

impl<'a, 'r> SsrComposer<'a, 'r> {
    pub(in crate::step) fn new(resolver: &'a Resolver<'r>, records: &'a HashMap<usize, Record>) -> Self {
        // Ensure the static exists when the controller was never built, then
        // index once with the flag `TransferRelatedSRR` reads per call
        // (`DESTEP_Parameters.hxx`, `read.step.constructivegeom.relationship`).
        let _ = crate::if_select::interface::Static::init(
            "read.step.constructivegeom.relationship",
            crate::if_select::interface::StaticKind::Enum,
            "OFF",
        );
        let read_cgrr = crate::if_select::interface::Static::cval(
            "read.step.constructivegeom.relationship",
        )
        .eq_ignore_ascii_case("ON")
            || crate::if_select::interface::Static::ival(
                "read.step.constructivegeom.relationship",
            ) == 1;
        Self {
            resolver,
            records,
            names: RefCell::new(HashMap::new()),
            cache: RefCell::new(HashMap::new()),
            in_progress: RefCell::new(HashSet::new()),
            relations: RelationIndex::new(records, read_cgrr),
        }
    }

    /// The representation name recorded by `resolve_representation`.
    pub(in crate::step) fn name(&self, rep_id: usize) -> String {
        if let Some(n) = self.names.borrow().get(&rep_id) {
            return n.clone();
        }
        match self.resolver.resolve_representation(rep_id) {
            Ok((name, _)) => {
                self.names.borrow_mut().insert(rep_id, name.clone());
                name
            }
            Err(_) => format!("shape_{rep_id}"),
        }
    }

    /// `TransferEntity(ShapeRepresentation, …)` (`cxx:985-1259`) plus the
    /// PD/MappedItem `TransferRelatedSRR` composition (`cxx:822-833`,
    /// `cxx:2070-2089`).
    pub(in crate::step) fn rep_shape(&self, rep_id: usize) -> Option<TopoShape> {
        let inner_enter = rep_time::enter();
        let t_rep = std::time::Instant::now();
        let out = self.rep_shape_inner(rep_id);
        rep_time::leave(inner_enter, t_rep);
        out
    }

    fn rep_shape_inner(&self, rep_id: usize) -> Option<TopoShape> {
        if let Some(hit) = self.cache.borrow().get(&rep_id) {
            return hit.clone();
        }
        // Rust-only guard: a cyclic SRR graph would make OCCT's transfer
        // recurse forever (`TP->Bind` happens after the transfer, `cxx:2091`);
        // fall back to the representation's own shape instead of recursing.
        if !self.in_progress.borrow_mut().insert(rep_id) {
            return self.own_shape(rep_id);
        }
        // `PrepareUnits(sr, TP, aLocalFactors)` (`cxx:1014`): ContextOfItems
        // GUAC (e.g. Inventor `degree`) must be active before items or related
        // SRR reps resolve conical / circular geometry.
        self.resolver.prepare_units_for_rep(rep_id);
        let own = self.own_shape(rep_id);
        let mut cund: Vec<TopoShape> = own.into_iter().collect();
        // `cxx:822-833` / `cxx:2070-2089`: only when
        // `read.step.shape.relationship` is on (DESTEP default ON).
        let _ = crate::if_select::interface::Static::init(
            "read.step.shape.relationship",
            crate::if_select::interface::StaticKind::Enum,
            "ON",
        );
        let read_srr = crate::if_select::interface::Static::cval("read.step.shape.relationship")
            .eq_ignore_ascii_case("ON")
            || crate::if_select::interface::Static::ival("read.step.shape.relationship") != 0;
        let new_result = if read_srr {
            self.transfer_related_srr(rep_id, &mut cund)
        } else {
            None
        };
        let result = if cund.is_empty() {
            None
        } else if cund.len() == 1 {
            Some(new_result.unwrap_or_else(|| cund[0].clone()))
        } else {
            Some(TopoBuilder::new().make_compound_of(&cund).0)
        };
        // `PrepareUnits(oldSRContext, …)` (`cxx:1259`): restore default factors
        // when this call opened the context (nested callers re-prepare).
        self.resolver.clear_units_override();
        self.in_progress.borrow_mut().remove(&rep_id);
        self.cache.borrow_mut().insert(rep_id, result.clone());
        result
    }

    /// The representation's own items (`TransferEntity`'s `aCund` seed,
    /// `cxx:2048-2056`).
    fn own_shape(&self, rep_id: usize) -> Option<TopoShape> {
        let t = std::time::Instant::now();
        let out = self.own_shape_inner(rep_id);
        if std::env::var_os("DOGS_STEP_TIME").is_some() {
            eprintln!(
                "STEP_TIME own_shape#{rep_id} {:.3}s -> {}",
                t.elapsed().as_secs_f64(),
                out.is_some()
            );
        }
        out
    }

    fn own_shape_inner(&self, rep_id: usize) -> Option<TopoShape> {
        match self.resolver.resolve_representation(rep_id) {
            Ok((name, shapes)) => {
                if occt_topo::debug_flags::zzstep_dbg() {
                    eprintln!(
                        "DBG own_shape#{rep_id} name={name:?} n={}",
                        shapes.len()
                    );
                }
                self.names.borrow_mut().insert(rep_id, name);
                match shapes.len() {
                    0 => None,
                    1 => Some(shapes.into_iter().next().unwrap()),
                    _ => Some(TopoBuilder::new().make_compound_of(&shapes).0),
                }
            }
            Err(e) => {
                if occt_topo::debug_flags::zzstep_dbg() {
                    eprintln!("DBG own_shape#{rep_id} ERR {e}");
                }
                self.resolver.warn(format!("representation #{rep_id}: {e}"));
                None
            }
        }
    }

    /// `TransferRelatedSRR` (`cxx:2679-2729`).
    fn transfer_related_srr(&self, rep_id: usize, cund: &mut Vec<TopoShape>) -> Option<TopoShape> {
        // `aGraph.Sharings(theRep)` walks the graph's entity order; the parsed
        // records live in a map, so the index was built in entity order and each
        // entry list is already ascending by entity number.
        let read_cgrr = self.relations.read_cgrr;
        let rel_ids = self.relations.relations(rep_id);
        let t_rel = std::time::Instant::now();

        let mut last: Option<TopoShape> = None;
        if occt_topo::debug_flags::zzstep_dbg() {
            eprintln!(
                "DBG TransferRelatedSRR rep={rep_id} rels={} read_cgrr={read_cgrr}",
                rel_ids.len()
            );
        }
        for &(rel_id, kind) in rel_ids {
            let shape = match kind {
                "srr" => {
                    let Some(rec) = self.records.get(&rel_id) else {
                        continue;
                    };
                    let rep1 = rec.args.get(2).and_then(|a| parse_ref(a));
                    let nb_rep = if rep1 == Some(rep_id) { 2 } else { 1 };
                    if occt_topo::debug_flags::zzstep_dbg() {
                        eprintln!(
                            "DBG SRR#{rel_id} from_rep={rep_id} nb_rep={nb_rep} rep1={rep1:?} rep2={:?}",
                            rec.args.get(3).and_then(|a| parse_ref(a))
                        );
                    }
                    self.transfer_srr(rel_id, nb_rep)
                }
                "mdadr" => self.transfer_mdadr(rel_id),
                "cgrr" => self.transfer_cgrr(rel_id),
                _ => None,
            };
            if occt_topo::debug_flags::zzstep_dbg() {
                eprintln!(
                    "DBG related {kind}#{rel_id} -> {}",
                    if shape.is_some() { "shape" } else { "None" }
                );
            }
            if let Some(shape) = shape {
                cund.push(shape.clone());
                last = Some(shape);
            }
        }
        if std::env::var_os("DOGS_STEP_TIME").is_some() {
            eprintln!(
                "STEP_TIME related_srr#{rep_id} rels={} {:.3}s",
                rel_ids.len(),
                t_rel.elapsed().as_secs_f64()
            );
        }
        last
    }

    /// `TransferEntity(MechanicalDesignAndDraughtingRelationship)` (`cxx:1507-1572`).
    fn transfer_mdadr(&self, mdadr_id: usize) -> Option<TopoShape> {
        let rec = self.records.get(&mdadr_id)?;
        let mut parts: Vec<TopoShape> = Vec::new();
        for i in 2..=3usize {
            let Some(rep) = rec.args.get(i).and_then(|a| parse_ref(a)) else {
                continue;
            };
            let Some(rrec) = self.records.get(&rep) else {
                continue;
            };
            if !rrec.type_name.contains("SHAPE_REPRESENTATION")
                && !(rrec.type_name.contains("REPRESENTATION")
                    && !rrec.type_name.contains("RELATIONSHIP")
                    && !rrec.type_name.contains("CONTEXT"))
            {
                continue;
            }
            // `cxx:1536-1539`: PrepareUnits when ContextOfItems differs.
            self.resolver.prepare_units_for_rep(rep);
            // Bust cache so this rep resolves under the switched factors.
            self.cache.borrow_mut().remove(&rep);
            if let Some(shape) = self.rep_shape(rep) {
                parts.push(shape);
            }
            self.resolver.clear_units_override();
        }
        match parts.len() {
            0 => None,
            1 => Some(parts.pop().unwrap()),
            _ => Some(TopoBuilder::new().make_compound_of(&parts).0),
        }
    }

    /// `TransferEntity(ConstructiveGeometryRepresentationRelationship)`
    /// (`cxx:1437-1502`): AXIS2_PLACEMENT items become infinite planar faces.
    fn transfer_cgrr(&self, cgrr_id: usize) -> Option<TopoShape> {
        use occt_core::gp::{GpAx3, GpPln};
        use occt_core::CONFUSION;
        use occt_geom::GeomPlane;
        use occt_topo::brep_lib_make_face::make_face_from_surface;

        let rec = self.records.get(&cgrr_id)?;
        let mut parts: Vec<TopoShape> = Vec::new();
        for i in 2..=3usize {
            let Some(crep) = rec.args.get(i).and_then(|a| parse_ref(a)) else {
                continue;
            };
            let Some(crec) = self.records.get(&crep) else {
                continue;
            };
            let items = crec
                .args
                .get(1)
                .map(|s| parse_ref_list(s))
                .unwrap_or_else(|| {
                    crate::step::dim_tol::parse_util::collect_refs_in_args(&crec.args)
                });
            for item in items {
                let Some(irec) = self.records.get(&item) else {
                    continue;
                };
                if !irec.type_name.contains("AXIS2_PLACEMENT") {
                    continue;
                }
                let Ok(ax2) = self.resolver.resolve_axis2(item) else {
                    continue;
                };
                let plane = GeomPlane::new(GpPln::new(GpAx3::from_ax2(&ax2)));
                let face: TopoShape =
                    make_face_from_surface(std::sync::Arc::new(plane), CONFUSION).into();
                parts.push(face);
            }
        }
        match parts.len() {
            0 => None,
            1 => Some(parts.pop().unwrap()),
            _ => Some(TopoBuilder::new().make_compound_of(&parts).0),
        }
    }

    /// `TransferEntity(ShapeRepresentationRelationship, …)` (`cxx:1337-1433`).
    fn transfer_srr(&self, srr_id: usize, nb_rep: usize) -> Option<TopoShape> {
        let rec = self.records.get(&srr_id)?;
        let rep1 = rec.args.get(2).and_then(|a| parse_ref(a))?;
        let rep2 = rec.args.get(3).and_then(|a| parse_ref(a))?;
        let iatrsf = compute_srrwt(self.resolver, self.records, srr_id);

        let mut one_result: Option<TopoShape> = None;
        let mut children: Vec<TopoShape> = Vec::new();
        for i in 1..=2usize {
            if nb_rep != 0 && nb_rep != i {
                continue;
            }
            let rep = if i == 1 { rep1 } else { rep2 };
            // `TransferEntity(anitem)` inside the SRR loop (`cxx:1384-1390`)
            // runs `PrepareUnits` on that representation (`cxx:1014`).
            self.resolver.prepare_units_for_rep(rep);
            // Bust a cache filled under a previous factor set.
            self.cache.borrow_mut().remove(&rep);
            if let Some(shape) = self.rep_shape(rep) {
                if occt_topo::debug_flags::zzstep_dbg() {
                    eprintln!("DBG transfer_srr#{srr_id} nb_rep={nb_rep} got rep={rep}");
                }
                one_result = Some(shape.clone());
                children.push(shape);
            } else if occt_topo::debug_flags::zzstep_dbg() {
                eprintln!("DBG transfer_srr#{srr_id} nb_rep={nb_rep} miss rep={rep}");
            }
            self.resolver.clear_units_override();
        }
        if children.is_empty() {
            return None;
        }
        let mut result = if children.len() == 1 {
            one_result.unwrap()
        } else {
            TopoBuilder::new().make_compound_of(&children).0
        };
        if let Some(t) = iatrsf {
            // `ApplyTransformation(OneResult|Cund, Trsf)` (`cxx:1408-1417`); the
            // `SRRReversed` inverse (`cxx:1316-1323`) belongs to the NAUO path,
            // which is UNPORTED.
            result = occt_topo::transform::transformed(&result, &t);
        }
        Some(result)
    }
}
