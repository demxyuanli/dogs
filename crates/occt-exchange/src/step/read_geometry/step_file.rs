//! `read_step_impl` and the public reader entry points.

use super::super::prelude::*;
use super::*;

use crate::if_select::interface::Static;
use crate::step::dim_tol::parse_util::collect_refs_in_args;

/// `read.encoderegularity.angle` (`Interface_StaticStandards.cxx:51`, the
/// `XSTEP` default `0.01`).
const ENCODE_REGULARITY_ANGLE: f64 = 0.01;

// Diagnostic only (DOGS_STEP_TIME / DOGS_FIX_TIME): the root loop outside
// `ShapeFix` -- `composer.rep_shape` (item translation), `shape_result`
// (`ShapeFix::EncodeRegularity`, `cxx:447-452`) and `BRepModel::add`. The
// shape-fix side has its own counters; these cover what is left of
// `roots_done`.
mod read_time {
    use std::sync::atomic::{AtomicU64, Ordering};

    pub(super) static T_ENCODE: AtomicU64 = AtomicU64::new(0);
    pub(super) static T_NODES: AtomicU64 = AtomicU64::new(0);
    pub(super) static N: AtomicU64 = AtomicU64::new(0);

    pub(super) fn on() -> bool {
        static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *ON.get_or_init(|| {
            std::env::var_os("DOGS_STEP_TIME").is_some()
                || std::env::var_os("DOGS_FIX_TIME").is_some()
        })
    }

    pub(super) fn add(c: &AtomicU64, t: std::time::Instant) {
        if on() {
            c.fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
        }
    }

    pub(super) fn dump() {
        if !on() {
            return;
        }
        let s = |c: &AtomicU64| c.load(Ordering::Relaxed) as f64 / 1e9;
        eprintln!(
            "STEP_ROOT_TIME roots={} encode={:.2}s nodes={:.2}s",
            N.load(Ordering::Relaxed),
            s(&T_ENCODE),
            s(&T_NODES)
        );
    }
}

/// One `NbRootsForTransfer` entry (`STEPControl_Reader.cxx:327-604`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TransferRoot {
    /// `ProductDefinition` root (`cxx:363-468`).
    ProductDefinition(usize),
    /// Orphan `ManifoldSolidBrep` / `ShellBasedSurfaceModel` when
    /// `ReadAllShapes == 1` (`cxx:341-361`).
    OrphanShape(usize),
    /// `ShapeDefinitionRepresentation` when `ReadProductMode == false`
    /// (`cxx:473-523`).
    ShapeDefinitionRepresentation(usize),
    /// Standalone `ShapeRepresentation` when `ReadProductMode == false`
    /// (`cxx:525-602`).
    ShapeRepresentation(usize),
}

/// `XSControl_Reader::Shape(num)` -> `XSControl_TransferReader::ShapeResult`
/// (`XSControl_TransferReader.cxx:447-452`): `ShapeFix::EncodeRegularity(sh,
/// read.encoderegularity.angle)` on the transferred root, which
/// `ShapeFix.cxx:280-283` forwards to `BRepLib::EncodeRegularity`.
fn shape_result(shape: TopoShape) -> TopoShape {
    if ENCODE_REGULARITY_ANGLE > 0.0 {
        if read_time::on() {
            let t = std::time::Instant::now();
            occt_topo::brep_lib_continuity::encode_regularity(&shape, ENCODE_REGULARITY_ANGLE);
            read_time::add(&read_time::T_ENCODE, t);
            if crate::step::read_topology::phase_on() {
                eprintln!(
                    "PHASE encode item#{} {:.3}s",
                    crate::step::read_topology::current_item(),
                    t.elapsed().as_secs_f64()
                );
            }
        } else {
            occt_topo::brep_lib_continuity::encode_regularity(&shape, ENCODE_REGULARITY_ANGLE);
        }
    }
    shape
}

pub(in crate::step) fn read_step_impl(content: &str) -> Result<(BRepModel, Vec<String>), String> {
    let time_on = std::env::var_os("DOGS_STEP_TIME").is_some();
    let t0 = std::time::Instant::now();
    let mark = |tag: &str| {
        if time_on {
            eprintln!("STEP_TIME {tag} {:.3}s", t0.elapsed().as_secs_f64());
        }
    };
    let data = data_section(content)?;
    let records = parse_records(data)?;
    mark("parse_records");
    let resolver = Resolver::new(&records);
    mark("resolver");
    // `ActorRead.cxx:380-403`: FILE_NAME PreprocessorVersion contains "I-DEAS".
    if let Some(pp) = crate::step::interface_load::extract_preprocessor_version(content) {
        if pp.to_ascii_uppercase().contains("I-DEAS") {
            resolver.nm_tool.borrow_mut().set_ideas_case(true);
        }
    }

    let mut rep_ids: Vec<usize> = records
        .iter()
        .filter(|(_, r)| {
            r.type_name == "ADVANCED_BREP_SHAPE_REPRESENTATION" || r.type_name == "SHAPE_REPRESENTATION"
        })
        .map(|(id, _)| *id)
        .collect();
    rep_ids.sort_unstable();

    let mut model = BRepModel::new();
    // `STEPCAFControl_Reader::prepareUnits` (`cxx:508-522`):
    // `SetLengthUnit(doc, aScaleFactorMM, Millimeter)` stores
    // `aScaleFactorMM * 1e-3` metres per model unit, and `aScaleFactorMM` is
    // `UnitsMethods::GetCasCadeLengthUnit()` — the representation's length
    // factor, which `context_length_factor` computes in millimetres
    // (`transfer.rs`, `cxx:272-302`).
    model.length_unit = Some(super::transfer::context_length_factor(&records) / 1000.0);
    // `readNameAttribute(RefLabel)` (`RWObj_CafWriter.cxx:197`): the label name
    // `STEPCAFControl_Reader::SetName` wrote, i.e. the PRODUCT name. The
    // representation's own name is the fallback for a file without a product
    // layer.
    let names = product_name_maps(&records);
    mark("product_name_maps");
    // The port's `AddShape` label registry: the entity that produced each model
    // shape, so `ReadColors` can resolve a styled item's target back to it
    // (`STEPCAFControl_Reader.cxx:750` / `:831-861`).
    let mut rep_index: HashMap<usize, usize> = HashMap::new();

    // `STEPCAFControl_Reader::Transfer` turns the transferred roots into
    // document shapes: `num = reader.NbRootsForTransfer()` and one
    // `AddShape(reader.Shape(i))` per root (`cxx:540-557`, `:756-758`). A root is
    // a PRODUCT_DEFINITION (`STEPControl_Reader::NbRootsForTransfer`,
    // `cxx:327-458`) and `reader.Shape(i)` is that product's
    // `TransferEntity(PD)` result (`STEPControl_ActorRead.cxx:617-854`). Iterating
    // representations instead would make a *related* representation
    // (`SHAPE_REPRESENTATION_RELATIONSHIP`, e.g. the `ADVANCED_BREP_...` behind a
    // product's named `SHAPE_REPRESENTATION`) a second node of its own: it would
    // claim the shared faces of the product's node and carry neither its name nor
    // its styles.
    let roots = roots_for_transfer(&records);
    mark("roots_for_transfer");
    if occt_topo::debug_flags::zzstep_dbg() {
        eprintln!(
            "DBG records={} roots={} rep_ids={}",
            records.len(),
            roots.len(),
            rep_ids.len()
        );
    }
    let composer = SsrComposer::new(&resolver, &records);
    mark("composer");
    // One reverse-relation pass over the record table; the assembly walk below
    // queries it per node instead of rescanning the file for every NAUO
    // (`STEPConstruct_Assembly.cxx` reads the same relations through the
    // transfer processor's bindings).
    let assembly_index = super::read_assembly::AssemblyIndex::new(&records);
    mark("assembly_index");
    // The `PD -> PDS -> SDR` bindings `GetLabelFromPD` reads. Built on the
    // first product root that needs it, so a file without a product layer never
    // pays for the pass.
    let prod_reps: std::cell::OnceCell<ProductRepIndex> = std::cell::OnceCell::new();
    if !roots.is_empty() {
        let root_time = std::cell::Cell::new(std::time::Instant::now());
        let mut root_i = 0usize;
        for root in roots {
            root_i += 1;
            if std::env::var_os("DOGS_STEP_TIME").is_some() && root_i % 20 == 0 {
                eprintln!(
                    "STEP_TIME roots {root_i} {:.3}s",
                    root_time.get().elapsed().as_secs_f64()
                );
                root_time.set(std::time::Instant::now());
            }
            if read_time::on() {
                read_time::N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            match root {
                TransferRoot::OrphanShape(id) => {
                    // `TransferEntity(ManifoldSolidBrep|ShellBasedSurfaceModel)`
                    // when ReadAllShapes appended the orphan (`cxx:341-361`).
                    // SBSM Init shares ActorRead.myNMTool (`Builder.cxx:386`);
                    // activate when `read.step.nonmanifold` is on.
                    let is_sbsm = records
                        .get(&id)
                        .map(|r| {
                            r.type_name
                                .eq_ignore_ascii_case("SHELL_BASED_SURFACE_MODEL")
                        })
                        .unwrap_or(false);
                    if is_sbsm {
                        let nm_on = crate::if_select::interface::Static::ival(
                            "read.step.nonmanifold",
                        ) != 0
                            || crate::if_select::interface::Static::cval(
                                "read.step.nonmanifold",
                            )
                            .eq_ignore_ascii_case("ON");
                        if nm_on {
                            resolver.nm_tool.borrow_mut().set_active(true);
                        }
                    }
                    match resolver.resolve_shape(id) {
                        Ok(s) => {
                            rep_index.insert(id, model.add("", shape_result(s)));
                        }
                        Err(e) => resolver.warn(format!("shape #{id}: {e}")),
                    }
                    if is_sbsm {
                        resolver.nm_tool.borrow_mut().set_active(false);
                    }
                }
                TransferRoot::ShapeDefinitionRepresentation(sdr) => {
                    // ProductMode OFF: transfer SDR UsedRepresentation (`cxx:2207-2212`).
                    let Some(rep) = sdr_used_representation(&records, sdr) else {
                        continue;
                    };
                    let Some(shape) = composer.rep_shape(rep) else {
                        continue;
                    };
                    let name = names
                        .rep_name
                        .get(&rep)
                        .filter(|n| !n.is_empty())
                        .cloned()
                        .unwrap_or_else(|| composer.name(rep));
                    let index = model.add(&name, shape_result(shape));
                    rep_index.insert(rep, index);
                    rep_index.insert(sdr, index);
                }
                TransferRoot::ShapeRepresentation(rep) => {
                    // ProductMode OFF: transfer ShapeRepresentation itself (`cxx:525-602`).
                    let Some(shape) = composer.rep_shape(rep) else {
                        continue;
                    };
                    let name = names
                        .rep_name
                        .get(&rep)
                        .filter(|n| !n.is_empty())
                        .cloned()
                        .unwrap_or_else(|| composer.name(rep));
                    let index = model.add(&name, shape_result(shape));
                    rep_index.insert(rep, index);
                }
                TransferRoot::ProductDefinition(pd) => {
                    // `TransferEntity(PD)`'s assembly arm (`cxx:713-758`): the product's
                    // shape is the composition of its `NEXT_ASSEMBLY_USAGE_OCCURRENCE`
                    // components, and `STEPCAFControl_Reader` gives each component that
                    // owns geometry its own document label (`cxx:540-557`). Emitting the
                    // per-product nodes keeps the group names an assembly file carries.
                    if assembly_index.has_sub_assemblies(pd) {
                        let mut nodes = Vec::new();
                        super::read_assembly::collect_product_nodes(
                            &resolver,
                            &assembly_index,
                            &records,
                            &composer,
                            pd,
                            None,
                            &mut nodes,
                            0,
                        );
                        for node in nodes {
                            let name = names
                                .rep_name
                                .get(&node.rep)
                                .filter(|n| !n.is_empty())
                                .cloned()
                                .or_else(|| {
                                    names
                                        .def_name
                                        .get(&node.pd)
                                        .filter(|n| !n.is_empty())
                                        .cloned()
                                })
                                .unwrap_or_else(|| composer.name(node.rep));
                            if occt_topo::debug_flags::zzstep_dbg() {
                                let n = occt_topo::topo_tools::faces_of(&node.shape).len();
                                let b = occt_topo::brep_bnd_lib::shape_bnd_box(&node.shape).get();
                                eprintln!(
                                    "DBG pd={} rep={} faces={n} name={name} bbox={b:?}",
                                    node.pd, node.rep
                                );
                            }
                            let index = model.add(&name, shape_result(node.shape));
                            rep_index.insert(node.rep, index);
                            rep_index.insert(node.pd, index);
                        }
                        continue;
                    }
                    // The product's own representation: `GetLabelFromPD`'s
                    // PDS -> SDR -> `used_representation` chain
                    // (`STEPCAFControl_Reader.cxx:1552-1770`).
                    let prod_reps = prod_reps.get_or_init(|| ProductRepIndex::new(&records));
                    let Some(rep) = prod_reps.representation(pd) else {
                        // A product with neither a representation nor sub-assemblies
                        // carries no shape at all (`STEPControl_ActorRead.cxx:713-716`).
                        continue;
                    };
                    // `TransferEntity(PD)` with one SDR and no NAUO binds the
                    // representation's own shape as it is (`cxx:842-848`).
                    let Some(shape) = composer.rep_shape(rep) else {
                        if occt_topo::debug_flags::zzstep_dbg() {
                            eprintln!("DBG pd={pd} rep={rep} rep_shape=None");
                        }
                        continue;
                    };
                    if occt_topo::debug_flags::zzstep_dbg() {
                        let n = occt_topo::topo_tools::faces_of(&shape).len();
                        eprintln!("DBG pd={pd} rep={rep} faces={n}");
                    }
                    let name = names
                        .rep_name
                        .get(&rep)
                        .filter(|n| !n.is_empty())
                        .cloned()
                        .unwrap_or_else(|| composer.name(rep));
                    let index = model.add(&name, shape_result(shape));
                    rep_index.insert(rep, index);
                    rep_index.insert(pd, index);
                }
            }
        }
    } else if !rep_ids.is_empty() {
        // Fallback for a file without a product layer: keep one node per
        // representation.
        for id in &rep_ids {
            if let Some(shape) = composer.rep_shape(*id) {
                let name = names
                    .rep_name
                    .get(id)
                    .filter(|n| !n.is_empty())
                    .cloned()
                    .unwrap_or_else(|| composer.name(*id));
                rep_index.insert(*id, model.add(&name, shape_result(shape)));
            }
        }
    } else {
        // Fallback for bare files without a representation layer: treat any
        // MANIFOLD_SOLID_BREP as a root shape.
        let mut roots: Vec<usize> = records
            .iter()
            .filter(|(_, r)| r.type_name == "MANIFOLD_SOLID_BREP")
            .map(|(id, _)| *id)
            .collect();
        roots.sort_unstable();
        for id in roots {
            match resolver.resolve_shape(id) {
                Ok(s) => {
                    rep_index.insert(id, model.add("", shape_result(s)));
                }
                Err(e) => resolver.warn(format!("shape #{id}: {e}")),
            }
        }
    }

    // `STEPCAFControl_Reader::Transfer`'s color pass (`cxx:754-760`):
    // `ReadColors(WS, Doc, ...)` after the shapes have been transferred.
    mark("roots_done");
    super::read_colors::read_colors(&mut model, &resolver, &rep_index);
    mark("read_colors");
    crate::step::read_topology::dump_face_time();
    occt_topo::shhealing::dump_pcchk_time();
    occt_topo::pcurve_full::dump_newton_time();
    occt_topo::shhealing::dump_fix_shell_time();
    occt_topo::shhealing::dump_fix_solid_time();
    super::dump_rep_time();
    read_time::dump();
    occt_topo::brep_lib_continuity::dump_encode_regularity_time();
    occt_topo::shhealing::dump_self_inter_check_time();
    occt_geom2d::geom2d_int::dump_ginter_time();
    occt_geom2d::geom2d_int::dump_poly_poly_time();
    occt_geom2d::bspline_curve::dump_bspline2d_time();

    let warnings = resolver.warnings.into_inner();
    Ok((model, warnings))
}

/// `STEPControl_Reader::NbRootsForTransfer` (`cxx:327-604`): entity-order walk
/// collecting orphan shapes when `read.step.all.shapes == 1`, product
/// definitions that are not NAUO-related / PDWAD-excluded / context-filtered,
/// and when `read.step.product.mode` is OFF also SDR / ShapeRepresentation roots.
fn roots_for_transfer(records: &HashMap<usize, Record>) -> Vec<TransferRoot> {
    // Ensure the static exists even when StepController was never constructed.
    let _ = Static::init(
        "read.step.all.shapes",
        crate::if_select::interface::StaticKind::Integer,
        "0",
    );
    let read_all = Static::ival("read.step.all.shapes") == 1;
    let prod_mode = Static::cval("read.step.product.mode").eq_ignore_ascii_case("ON")
        || Static::ival("read.step.product.mode") != 0;

    // Reverse sharing map: entity id -> ids that reference it (`Graph::Sharings`).
    let mut sharings: HashMap<usize, Vec<usize>> = HashMap::new();
    for (&id, rec) in records {
        let mut refs = collect_refs_in_args(&rec.args);
        for (_, margs) in &rec.members {
            refs.extend(collect_refs_in_args(margs));
        }
        for r in refs {
            sharings.entry(r).or_default().push(id);
        }
    }

    let mut related_via_nauo: HashSet<usize> = HashSet::new();
    for (_, rec) in records {
        if rec.type_name == "NEXT_ASSEMBLY_USAGE_OCCURRENCE" {
            if let Some(red) = rec.args.get(4).and_then(|a| parse_ref(a)) {
                related_via_nauo.insert(red);
            }
        }
    }

    let prod_ctx = Static::cval("read.step.product.context").to_ascii_lowercase();
    let prod_ctx_mode = match prod_ctx.as_str() {
        "all" | "" => 1,
        "design" => 2,
        "enduser" | "end user" => 3,
        _ => Static::ival("read.step.product.context").max(1),
    };
    let prod_ctx_str = Static::cval("read.step.product.context");

    let mut ids: Vec<usize> = records.keys().copied().collect();
    ids.sort_unstable();
    let mut roots = Vec::new();

    for id in ids {
        let Some(rec) = records.get(&id) else {
            continue;
        };
        let ty = rec.type_name.as_str();

        // `cxx:341-361`: ReadAllShapes orphan MSB / SBSM.
        if read_all
            && (ty == "MANIFOLD_SOLID_BREP" || ty == "SHELL_BASED_SURFACE_MODEL")
            && !sharings.contains_key(&id)
        {
            roots.push(TransferRoot::OrphanShape(id));
        }

        let is_pd = ty == "PRODUCT_DEFINITION"
            || ty == "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS";
        if is_pd {
            // `cxx:365-402`: exclude PDWAD linked through PDF to DocumentProductEquivalence.
            if ty == "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS"
                && pdwad_excluded_by_document_equivalence(records, &sharings, id, rec)
            {
                continue;
            }

            // `cxx:406-421`: NAUO RelatedProductDefinition drops the PD from roots.
            if related_via_nauo.contains(&id) {
                continue;
            }

            // `cxx:424-448`: ProductContext filter when mode > 1.
            if prod_ctx_mode > 1 && !product_context_matches(records, id, &prod_ctx_str) {
                continue;
            }

            roots.push(TransferRoot::ProductDefinition(id));
            continue;
        }

        // `cxx:470-603`: ProductMode OFF adds SDR / ShapeRepresentation roots.
        if prod_mode {
            continue;
        }
        if ty == "SHAPE_DEFINITION_REPRESENTATION" {
            if sdr_is_product_mode_off_root(records, id, rec) {
                roots.push(TransferRoot::ShapeDefinitionRepresentation(id));
            }
            continue;
        }
        if is_shape_representation_type(ty) {
            if shape_repr_is_product_mode_off_root(records, &sharings, id) {
                roots.push(TransferRoot::ShapeRepresentation(id));
            }
        }
    }
    roots
}

fn is_shape_representation_type(ty: &str) -> bool {
    let u = ty.to_ascii_uppercase();
    u.contains("SHAPE_REPRESENTATION") && !u.contains("RELATIONSHIP")
}

fn sdr_used_representation(records: &HashMap<usize, Record>, sdr: usize) -> Option<usize> {
    let rec = records.get(&sdr)?;
    let rep = parse_ref(rec.args.get(1)?)?;
    let rty = records.get(&rep)?.type_name.as_str();
    is_shape_representation_type(rty).then_some(rep)
}

/// `cxx:473-523`: SDR is a root when its PropertyDefinition is not tied to a
/// ProductDefinition / ShapeAspect-of-PD / NAUO and UsedRepresentation is a
/// ShapeRepresentation.
fn sdr_is_product_mode_off_root(
    records: &HashMap<usize, Record>,
    _sdr: usize,
    rec: &Record,
) -> bool {
    let Some(def_ref) = rec.args.first().and_then(|a| parse_ref(a)) else {
        return true;
    };
    let Some(prop) = records.get(&def_ref) else {
        return true;
    };
    let prop_ty = prop.type_name.as_str();
    let is_prop = prop_ty == "PROPERTY_DEFINITION"
        || prop_ty == "PRODUCT_DEFINITION_SHAPE"
        || prop_ty.contains("PROPERTY_DEFINITION");
    if !is_prop {
        return true;
    }

    // PropertyDefinition.definition is typically args[2].
    let def_sel = prop.args.get(2).and_then(|a| parse_ref(a));
    if let Some(sel) = def_sel {
        if let Some(sel_rec) = records.get(&sel) {
            let sty = sel_rec.type_name.as_str();
            if sty == "PRODUCT_DEFINITION" || sty == "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS"
            {
                return false;
            }
            if sty.contains("SHAPE_ASPECT") {
                // ShapeAspect.OfShape -> PDS -> ProductDefinition (`cxx:488-496`).
                if let Some(pds) = sel_rec.args.iter().find_map(|a| {
                    let r = parse_ref(a)?;
                    let t = records.get(&r)?.type_name.as_str();
                    (t == "PRODUCT_DEFINITION_SHAPE" || t.contains("PRODUCT_DEFINITION_SHAPE"))
                        .then_some(r)
                }) {
                    if let Some(pds_rec) = records.get(&pds) {
                        if let Some(pd) = pds_rec.args.get(2).and_then(|a| parse_ref(a)) {
                            if let Some(pd_rec) = records.get(&pd) {
                                if pd_rec.type_name == "PRODUCT_DEFINITION"
                                    || pd_rec.type_name
                                        == "PRODUCT_DEFINITION_WITH_ASSOCIATED_DOCUMENTS"
                                {
                                    return false;
                                }
                            }
                        }
                    }
                }
            }
            if sty.contains("NEXT_ASSEMBLY_USAGE_OCCURRENCE")
                || sty.contains("PRODUCT_DEFINITION_RELATIONSHIP")
            {
                return false;
            }
        }
    }

    // UsedRepresentation must be ShapeRepresentation (`cxx:509-516`).
    sdr_used_representation(records, _sdr).is_some()
}

/// `cxx:525-602`: ShapeRepresentation is a root when no SDR / mapped product
/// chain shares it.
fn shape_repr_is_product_mode_off_root(
    records: &HashMap<usize, Record>,
    sharings: &HashMap<usize, Vec<usize>>,
    sr: usize,
) -> bool {
    let Some(subs) = sharings.get(&sr) else {
        return true;
    };
    for &sub in subs {
        let Some(sub_rec) = records.get(&sub) else {
            continue;
        };
        let sty = sub_rec.type_name.as_str();
        if sty == "SHAPE_DEFINITION_REPRESENTATION" {
            return false;
        }
        if sty.contains("REPRESENTATION_RELATIONSHIP") {
            // Other side of RR: if that SR is shared by an SDR, drop (`cxx:542-567`).
            let mut others: Vec<usize> = collect_refs_in_args(&sub_rec.args);
            for (_, margs) in &sub_rec.members {
                others.extend(collect_refs_in_args(margs));
            }
            for other in others {
                if other == sr {
                    continue;
                }
                if !records
                    .get(&other)
                    .map(|r| is_shape_representation_type(r.type_name.as_str()))
                    .unwrap_or(false)
                {
                    continue;
                }
                if let Some(s2) = sharings.get(&other) {
                    for &x in s2 {
                        if records
                            .get(&x)
                            .map(|r| r.type_name == "SHAPE_DEFINITION_REPRESENTATION")
                            .unwrap_or(false)
                        {
                            return false;
                        }
                    }
                }
            }
        }
        if sty.contains("REPRESENTATION_MAP") {
            // RM <- MappedItem <- ShapeRepresentation (`cxx:570-595`).
            if let Some(rm_sharers) = sharings.get(&sub) {
                for &mi in rm_sharers {
                    let Some(mi_rec) = records.get(&mi) else {
                        continue;
                    };
                    if !mi_rec.type_name.contains("MAPPED_ITEM") {
                        continue;
                    }
                    if let Some(mi_sharers) = sharings.get(&mi) {
                        for &sr2 in mi_sharers {
                            if records
                                .get(&sr2)
                                .map(|r| is_shape_representation_type(r.type_name.as_str()))
                                .unwrap_or(false)
                            {
                                return false;
                            }
                        }
                    }
                }
            }
        }
    }
    true
}

/// `cxx:365-402`: PDWAD whose formation is shared by a
/// `DOCUMENT_PRODUCT_EQUIVALENCE` is not a transfer root.
fn pdwad_excluded_by_document_equivalence(
    records: &HashMap<usize, Record>,
    sharings: &HashMap<usize, Vec<usize>>,
    _pdwad: usize,
    rec: &Record,
) -> bool {
    // OCCT walks `Graph::Shareds(PDWAD)` for PDF; record args carry the same refs.
    let mut pdf_ids: Vec<usize> = collect_refs_in_args(&rec.args)
        .into_iter()
        .filter(|&r| {
            records
                .get(&r)
                .map(|x| x.type_name == "PRODUCT_DEFINITION_FORMATION")
                .unwrap_or(false)
        })
        .collect();
    for (_, margs) in &rec.members {
        for r in collect_refs_in_args(margs) {
            if records
                .get(&r)
                .map(|x| x.type_name == "PRODUCT_DEFINITION_FORMATION")
                .unwrap_or(false)
            {
                pdf_ids.push(r);
            }
        }
    }
    pdf_ids.sort_unstable();
    pdf_ids.dedup();
    for pdf in pdf_ids {
        if let Some(refs) = sharings.get(&pdf) {
            for &sid in refs {
                if records
                    .get(&sid)
                    .map(|x| x.type_name == "DOCUMENT_PRODUCT_EQUIVALENCE")
                    .unwrap_or(false)
                {
                    return true;
                }
            }
        }
    }
    false
}

/// `cxx:424-448`: when `ReadProductContext > 1`, keep PD only if a shared
/// `PRODUCT_DEFINITION_CONTEXT` life-cycle / name matches the static string.
fn product_context_matches(
    records: &HashMap<usize, Record>,
    pd: usize,
    want: &str,
) -> bool {
    let want_l = want.to_ascii_lowercase();
    let Some(rec) = records.get(&pd) else {
        return true;
    };
    let mut refs = collect_refs_in_args(&rec.args);
    for (_, margs) in &rec.members {
        refs.extend(collect_refs_in_args(margs));
    }
    let mut saw_pdc = false;
    let mut matched = false;
    for r in refs {
        let Some(pdc) = records.get(&r) else {
            continue;
        };
        if pdc.type_name != "PRODUCT_DEFINITION_CONTEXT"
            && !pdc.type_name.contains("PRODUCT_DEFINITION_CONTEXT")
        {
            continue;
        }
        saw_pdc = true;
        // Typical args: name / life_cycle_stage as quoted strings (`cxx:441-443`).
        for a in &pdc.args {
            let s = a.trim().trim_matches('\'').to_ascii_lowercase();
            if !s.is_empty() && s == want_l {
                matched = true;
                break;
            }
        }
        if matched {
            break;
        }
    }
    // OCCT: mismatched PDC clears IsRoot; no PDC leaves IsRoot unchanged.
    if !saw_pdc {
        return true;
    }
    matched
}

/// The representation a product definition owns:
/// `PRODUCT_DEFINITION_SHAPE.definition` (attribute 3) -> `SHAPE_DEFINITION_
/// REPRESENTATION.used_representation` (attribute 2), the chain
/// `STEPCAFControl_Reader::GetLabelFromPD` walks (`cxx:1552-1770`).
///
/// `NCollection_DataMap::Bind` keeps the last binding, so both hops are built
/// in entity order and the highest entity number wins. That is the same answer
/// as a per-product scan of the record table, resolved once instead of once per
/// product definition: on a 1.16M-record file a per-product scan turns the root
/// loop quadratic (measured 669 s of a 672 s Honda round-trip read).
struct ProductRepIndex {
    pds_of_pd: HashMap<usize, usize>,
    rep_of_pds: HashMap<usize, usize>,
}

impl ProductRepIndex {
    fn new(records: &HashMap<usize, Record>) -> Self {
        let mut ids: Vec<usize> = records.keys().copied().collect();
        ids.sort_unstable();
        let mut pds_of_pd: HashMap<usize, usize> = HashMap::new();
        let mut rep_of_pds: HashMap<usize, usize> = HashMap::new();
        for id in &ids {
            let Some(rec) = records.get(id) else { continue };
            if rec.type_name == "PRODUCT_DEFINITION_SHAPE" {
                if let Some(pd) = rec.args.get(2).and_then(|a| parse_ref(a)) {
                    pds_of_pd.insert(pd, *id);
                }
            }
        }
        for id in ids {
            let Some(rec) = records.get(&id) else { continue };
            if rec.type_name != "SHAPE_DEFINITION_REPRESENTATION" {
                continue;
            }
            let Some(pds) = rec.args.first().and_then(|a| parse_ref(a)) else { continue };
            if let Some(rep) = rec.args.get(1).and_then(|a| parse_ref(a)) {
                rep_of_pds.insert(pds, rep);
            }
        }
        Self { pds_of_pd, rep_of_pds }
    }

    fn representation(&self, pd: usize) -> Option<usize> {
        let pds = self.pds_of_pd.get(&pd)?;
        self.rep_of_pds.get(pds).copied()
    }
}

/// Parse a STEP physical file into a `BRepModel`.
pub fn read_step(content: &str) -> Result<BRepModel, String> {
    Ok(read_step_impl(content)?.0)
}
/// Parse a STEP physical file, also returning collected warnings for skipped
/// or unsupported entities.
pub fn read_step_with_warnings(content: &str) -> Result<(BRepModel, Vec<String>), String> {
    read_step_impl(content)
}

/// Read a STEP physical file from disk.
pub fn read_step_file(path: &str) -> Result<BRepModel, String> {
    let content = std::fs::read_to_string(path).map_err(|e| e.to_string())?;
    read_step(&content)
}
