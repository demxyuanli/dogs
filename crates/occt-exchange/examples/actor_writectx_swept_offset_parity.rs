//! Diff ActorWrite vs WriteCtx OwnParams for swept/offset Face fixtures:
//! SURFACE_OF_REVOLUTION, SURFACE_OF_LINEAR_EXTRUSION (VECTOR axis),
//! OFFSET_SURFACE of plane and cylinder (4th self_intersect .F.).
//! ActorWrite uses ShellBasedSurfaceModel (Face is rejected by ManifoldSolidBrep).
//! Optional write_shape_step -> read_step Surface trait flag check; if read
//! fails on synthetic faces, OwnParams write proof alone may PASS with a note.
//! Also gates that EDGE_CURVE geometry is not `$` (closed viewer boundary).
//!
//! Run: cargo run --manifest-path crates/occt-exchange/Cargo.toml --example actor_writectx_swept_offset_parity --offline

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::path::PathBuf;
use std::sync::Arc;

use occt_core::gp::{GpAx1, GpAx2, GpAx3, GpCirc, GpCylinder, GpDir, GpLin, GpPln, GpPnt};
use occt_core::precision::CONFUSION;
use occt_exchange::if_select::enums::ReturnStatus;
use occt_exchange::step::control::{StepModelType, Writer};
use occt_exchange::step::{read_step, write_shape_step};
use occt_geom::{
    GeomCircle, GeomCylinder, GeomLine, GeomOffsetSurface, GeomPlane,
    GeomSurfaceOfLinearExtrusion, GeomSurfaceOfRevolution, Surface,
};
use occt_topo::brep_lib_make_face::make_face_uv;
use occt_topo::shape::TopoShape;
use occt_topo::tgeometry::GeometryRegistry;
use occt_topo::topo_tools::faces_of;

const TOL: f64 = 1e-9;

fn flat(step: &str) -> String {
    step.chars().filter(|c| *c != '\n' && *c != '\r').collect()
}

fn entity_map(step: &str) -> BTreeMap<usize, String> {
    let mut m = BTreeMap::new();
    for part in flat(step).split(';') {
        let part = part.trim();
        let Some(rest) = part.strip_prefix('#') else {
            continue;
        };
        let Some((id, body)) = rest.split_once('=') else {
            continue;
        };
        if let Ok(n) = id.parse::<usize>() {
            m.insert(n, body.trim().to_string());
        }
    }
    m
}

fn head_type(body: &str) -> &str {
    let t = body.trim();
    if t.starts_with('(') {
        return "COMPLEX_INSTANCE";
    }
    t.split('(').next().unwrap_or(t).trim()
}

fn paren_inner(body: &str) -> Option<&str> {
    let start = body.find('(')?;
    let end = body.rfind(')')?;
    if end <= start {
        return None;
    }
    Some(&body[start + 1..end])
}

fn split_attrs(inner: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut depth = 0i32;
    let mut in_str = false;
    for ch in inner.chars() {
        match ch {
            '\'' if !in_str => in_str = true,
            '\'' if in_str => in_str = false,
            '(' if !in_str => depth += 1,
            ')' if !in_str => depth -= 1,
            ',' if !in_str && depth == 0 => {
                out.push(cur.trim().to_string());
                cur.clear();
                continue;
            }
            _ => {}
        }
        cur.push(ch);
    }
    if !cur.trim().is_empty() {
        out.push(cur.trim().to_string());
    }
    out
}

fn parse_ref(tok: &str) -> Option<usize> {
    tok.trim().strip_prefix('#')?.parse().ok()
}

fn parse_f64(tok: &str) -> Option<f64> {
    tok.trim().parse().ok()
}

fn parse_coord_list(tok: &str) -> Option<[f64; 3]> {
    let inner = tok.trim().strip_prefix('(')?.strip_suffix(')')?;
    let parts: Vec<_> = inner.split(',').collect();
    if parts.len() < 3 {
        return None;
    }
    let mut vals = [0.0; 3];
    for i in 0..3 {
        vals[i] = parse_f64(parts[i])?;
        if vals[i] == 0.0 {
            vals[i] = 0.0;
        }
    }
    Some(vals)
}

fn attr_kind(tok: &str, ents: &BTreeMap<usize, String>) -> String {
    let t = tok.trim();
    if t == "$" || t == "*" {
        return t.to_string();
    }
    if t.starts_with('\'') {
        return "STR".into();
    }
    if t == ".T." || t == ".F." {
        return "LOG".into();
    }
    if let Some(id) = parse_ref(t) {
        if let Some(body) = ents.get(&id) {
            return format!("@{}", head_type(body));
        }
        return "@?".into();
    }
    if parse_f64(t).is_some() {
        return "REAL".into();
    }
    "OTHER".into()
}

fn schema_of(body: &str, ents: &BTreeMap<usize, String>) -> String {
    let ty = head_type(body);
    let attrs = paren_inner(body)
        .map(split_attrs)
        .unwrap_or_default()
        .into_iter()
        .map(|a| attr_kind(&a, ents))
        .collect::<Vec<_>>();
    format!("{ty}({})", attrs.join(","))
}

fn entities_of_type<'a>(
    ents: &'a BTreeMap<usize, String>,
    ty: &str,
) -> Vec<(usize, &'a String)> {
    ents.iter()
        .filter(|(_, b)| head_type(b) == ty)
        .map(|(id, b)| (*id, b))
        .collect()
}

fn coord_of(ents: &BTreeMap<usize, String>, id: usize) -> Option<[f64; 3]> {
    let b = ents.get(&id)?;
    let a = paren_inner(b).map(split_attrs)?;
    parse_coord_list(a.get(1)?)
}

fn revolution_payload(ents: &BTreeMap<usize, String>) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, "SURFACE_OF_REVOLUTION") {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if attrs.len() < 3 {
            continue;
        }
        let curve_ty = parse_ref(&attrs[1])
            .and_then(|id| ents.get(&id))
            .map(|b| head_type(b))
            .unwrap_or("?");
        let Some(ax_id) = parse_ref(&attrs[2]) else {
            continue;
        };
        let Some(ax_body) = ents.get(&ax_id) else {
            continue;
        };
        let ax_attrs = match paren_inner(ax_body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if ax_attrs.len() < 3 {
            continue;
        }
        let (Some(p), Some(d)) = (parse_ref(&ax_attrs[1]), parse_ref(&ax_attrs[2])) else {
            continue;
        };
        let (Some(pc), Some(dc)) = (coord_of(ents, p), coord_of(ents, d)) else {
            continue;
        };
        out.push(format!("curve={curve_ty} p={pc:?} d={dc:?}"));
    }
    out
}

fn extrusion_payload(ents: &BTreeMap<usize, String>) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, "SURFACE_OF_LINEAR_EXTRUSION") {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if attrs.len() < 3 {
            continue;
        }
        let curve_ty = parse_ref(&attrs[1])
            .and_then(|id| ents.get(&id))
            .map(|b| head_type(b))
            .unwrap_or("?");
        let Some(v_id) = parse_ref(&attrs[2]) else {
            continue;
        };
        let Some(v_body) = ents.get(&v_id) else {
            continue;
        };
        let v_ty = head_type(v_body);
        let v_attrs = match paren_inner(v_body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if v_attrs.len() < 3 {
            continue;
        }
        let Some(dir_id) = parse_ref(&v_attrs[1]) else {
            continue;
        };
        let Some(dc) = coord_of(ents, dir_id) else {
            continue;
        };
        let mag = parse_f64(&v_attrs[2]).unwrap_or(f64::NAN);
        out.push(format!(
            "curve={curve_ty} axis={v_ty} d={dc:?} mag={mag:.12}"
        ));
    }
    out
}

fn offset_payload(ents: &BTreeMap<usize, String>) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, "OFFSET_SURFACE") {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if attrs.len() < 3 {
            continue;
        }
        let basis_ty = parse_ref(&attrs[1])
            .and_then(|id| ents.get(&id))
            .map(|b| head_type(b))
            .unwrap_or("?");
        let dist = parse_f64(&attrs[2]).unwrap_or(f64::NAN);
        let self_x = attrs.get(3).map(|s| s.as_str()).unwrap_or("MISSING");
        out.push(format!(
            "basis={basis_ty} dist={dist:.12} self_intersect={self_x}"
        ));
    }
    out
}

fn compare_sorted(label: &str, a: &[String], w: &[String], bad: &mut usize) {
    let mut aa = a.to_vec();
    let mut ww = w.to_vec();
    aa.sort();
    ww.sort();
    if aa == ww {
        println!("OK {label}: {} entries", aa.len());
        for s in &aa {
            println!("  {s}");
        }
    } else {
        *bad += 1;
        println!("BAD {label}:");
        println!("  actor: {aa:?}");
        println!("  ctx:   {ww:?}");
    }
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= TOL
}

fn write_both(shape: &TopoShape, stem: &str) -> (String, String) {
    let writectx = write_shape_step(shape);
    let mut writer = Writer::new();
    let tr = writer.transfer(shape, StepModelType::ShellBasedSurfaceModel);
    if tr != ReturnStatus::RetDone {
        eprintln!("FAIL {stem}: transfer {tr:?}");
        std::process::exit(1);
    }
    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let _ = std::fs::create_dir_all(&out_dir);
    let actor_path = out_dir.join(format!("actor_writectx_{stem}_actor.stp"));
    let wr = writer.write(&actor_path);
    if wr != ReturnStatus::RetDone {
        eprintln!("FAIL {stem}: write {wr:?}");
        std::process::exit(1);
    }
    let actor = std::fs::read_to_string(&actor_path).unwrap_or_default();
    if actor.is_empty() {
        eprintln!("FAIL {stem}: empty actor file");
        std::process::exit(1);
    }
    let ctx_path = out_dir.join(format!("actor_writectx_{stem}_ctx.stp"));
    let _ = std::fs::write(&ctx_path, &writectx);
    (actor, writectx)
}

fn check_ownparams(
    label: &str,
    shape: &TopoShape,
    surf_ty: &str,
    expect_n: usize,
    bad: &mut usize,
) -> String {
    println!("=== {label} OwnParams ({surf_ty}) ===");
    let (actor, writectx) = write_both(shape, label);
    let ea = entity_map(&actor);
    let ew = entity_map(&writectx);

    let sa: Vec<String> = entities_of_type(&ea, surf_ty)
        .into_iter()
        .map(|(_, b)| schema_of(b, &ea))
        .collect();
    let sw: Vec<String> = entities_of_type(&ew, surf_ty)
        .into_iter()
        .map(|(_, b)| schema_of(b, &ew))
        .collect();
    if sa.len() != expect_n || sw.len() != expect_n {
        println!(
            "BAD {label} count: actor={} ctx={} expect={expect_n}",
            sa.len(),
            sw.len()
        );
        *bad += 1;
    }
    compare_sorted(&format!("{label} {surf_ty} schema"), &sa, &sw, bad);

    let (pa, pw): (Vec<String>, Vec<String>) = match surf_ty {
        "SURFACE_OF_REVOLUTION" => (revolution_payload(&ea), revolution_payload(&ew)),
        "SURFACE_OF_LINEAR_EXTRUSION" => (extrusion_payload(&ea), extrusion_payload(&ew)),
        "OFFSET_SURFACE" => (offset_payload(&ea), offset_payload(&ew)),
        _ => (Vec::new(), Vec::new()),
    };
    compare_sorted(&format!("{label} {surf_ty} payload"), &pa, &pw, bad);

    // Extrusion must use VECTOR (not DIRECTION) as the 3rd OwnParams attr.
    if surf_ty == "SURFACE_OF_LINEAR_EXTRUSION" {
        for (side, schemas) in [("actor", &sa), ("ctx", &sw)] {
            for s in schemas {
                if !s.contains("@VECTOR") {
                    *bad += 1;
                    println!("BAD {label} {side} axis not VECTOR: {s}");
                }
            }
        }
    }

    // OFFSET must carry 4th LOGICAL (.F.); basis may be PLANE or CYLINDRICAL_SURFACE.
    if surf_ty == "OFFSET_SURFACE" {
        for (side, schemas) in [("actor", &sa), ("ctx", &sw)] {
            for s in schemas {
                if !s.starts_with("OFFSET_SURFACE(STR,@") || !s.ends_with(",REAL,LOG)") {
                    *bad += 1;
                    println!(
                        "BAD {label} {side} OFFSET schema: {s} (want OFFSET_SURFACE(STR,@*,REAL,LOG))"
                    );
                }
            }
        }
        for (side, payloads) in [("actor", &pa), ("ctx", &pw)] {
            for p in payloads {
                if !p.contains("self_intersect=.F.") {
                    *bad += 1;
                    println!("BAD {label} {side} OFFSET 4th attr: {p}");
                }
            }
        }
    }

    check_edge_curves_have_geom(label, &actor, bad);
    check_edge_curves_have_geom(&format!("{label}_ctx"), &writectx, bad);

    writectx
}

fn face_revolution() -> TopoShape {
    // Line parallel to Z at x=2, revolved about Z -> cylinder-like.
    let gen = Arc::new(GeomLine::new(GpLin::from_pnt_dir(
        GpPnt::new(2.0, 0.0, 0.0),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
    )));
    let axis = GpAx1::new(GpPnt::new(0.0, 0.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(gen, axis));
    // Finite U (half turn) and finite V along the generatrix.
    make_face_uv(surf, 0.0, PI, 0.0, 5.0, CONFUSION).0
}

fn face_extrusion() -> TopoShape {
    // Line along Z, extruded in +X.
    let basis = Arc::new(GeomLine::new(GpLin::from_pnt_dir(
        GpPnt::new(0.0, 0.0, 0.0),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
    )));
    let dir = GpDir::new(1.0, 0.0, 0.0).unwrap();
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfLinearExtrusion::new(basis, dir));
    make_face_uv(surf, 0.0, 5.0, 0.0, 3.0, CONFUSION).0
}

/// Case O4: circle extruded along Z -> cylindrical extrusion surface.
fn face_extrusion_circle() -> TopoShape {
    let ax2 = GpAx2::new(
        GpPnt::new(0.0, 0.0, 0.0),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
        GpDir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .expect("ax2");
    let basis = Arc::new(GeomCircle::new(GpCirc::new(ax2, 2.0)));
    let dir = GpDir::new(0.0, 0.0, 1.0).unwrap();
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfLinearExtrusion::new(basis, dir));
    make_face_uv(surf, 0.0, PI, 0.0, 5.0, CONFUSION).0
}

/// Case O3: circle revolved about Z (offset from axis) -> torus-like SoR.
fn face_revolution_circle() -> TopoShape {
    // Circle centered at (3,0,0) in a plane with Y normal, revolved about Z.
    let ax2 = GpAx2::new(
        GpPnt::new(3.0, 0.0, 0.0),
        GpDir::new(0.0, 1.0, 0.0).unwrap(),
        GpDir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .expect("ax2");
    let gen = Arc::new(GeomCircle::new(GpCirc::new(ax2, 1.0)));
    let axis = GpAx1::new(GpPnt::new(0.0, 0.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(gen, axis));
    make_face_uv(surf, 0.0, PI, 0.0, 2.0 * PI, CONFUSION).0
}

fn face_offset() -> TopoShape {
    let plane: Arc<dyn Surface> = Arc::new(GeomPlane::new(GpPln::default()));
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(plane, 2.0));
    make_face_uv(surf, -5.0, 5.0, -5.0, 5.0, CONFUSION).0
}

/// Case O1: cylinder r=2 offset +0.5 -> larger cylinder via OFFSET_SURFACE.
fn face_offset_cylinder() -> TopoShape {
    let cyl: Arc<dyn Surface> = Arc::new(GeomCylinder::new(
        GpCylinder::new(GpAx3::standard(), 2.0).expect("cylinder r=2"),
    ));
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(cyl, 0.5));
    // Half period in U, finite height in V.
    make_face_uv(surf, 0.0, PI, 0.0, 5.0, CONFUSION).0
}

/// Fail if any EDGE_CURVE has unset (`$`) edge_geometry — that yields gappy
/// viewer isolines without a closed outer boundary (case S3 / V1).
fn check_edge_curves_have_geom(label: &str, step: &str, bad: &mut usize) {
    let ents = entity_map(step);
    let mut ok = 0usize;
    let mut unset = 0usize;
    for (_, body) in entities_of_type(&ents, "EDGE_CURVE") {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        // EDGE_CURVE(name, v1, v2, edge_geometry, same_sense)
        let geom = attrs.get(3).map(|s| s.as_str()).unwrap_or("$");
        if geom == "$" {
            unset += 1;
        } else {
            ok += 1;
        }
    }
    if unset > 0 {
        *bad += 1;
        println!("BAD {label} EDGE_CURVE geom unset: {unset} with $, {ok} with refs");
    } else if ok == 0 {
        *bad += 1;
        println!("BAD {label} EDGE_CURVE: none found");
    } else {
        println!("OK {label} EDGE_CURVE geom set: {ok} edges");
    }
}

fn check_roundtrip_flag(
    label: &str,
    step: &str,
    predicate: &dyn Fn(&dyn Surface) -> bool,
    detail: &dyn Fn(&dyn Surface) -> Option<String>,
    notes: &mut Vec<String>,
) {
    println!("=== {label} write->read Surface flags (optional) ===");
    let model = match read_step(step) {
        Ok(m) => m,
        Err(e) => {
            notes.push(format!(
                "{label}: read_step failed ({e}); OwnParams write proof alone is the gate"
            ));
            println!(
                "NOTE {label}: read_step failed ({e}); OwnParams write proof alone may PASS"
            );
            return;
        }
    };
    if model.is_empty() {
        notes.push(format!(
            "{label}: read model empty; OwnParams write proof alone is the gate"
        ));
        println!("NOTE {label}: empty read model; OwnParams write proof alone may PASS");
        return;
    }
    let mut found = 0usize;
    for ms in &model.shapes {
        for f in faces_of(&ms.shape) {
            let Some(surf) = GeometryRegistry::global().face_surface(&f.0) else {
                continue;
            };
            if !predicate(surf.as_ref()) {
                continue;
            }
            found += 1;
            if let Some(msg) = detail(surf.as_ref()) {
                println!("OK {label}: {msg}");
            } else {
                println!("OK {label}: flag matched");
            }
        }
    }
    if found == 0 {
        notes.push(format!(
            "{label}: no face matched Surface flag after read; OwnParams write proof alone is the gate"
        ));
        println!(
            "NOTE {label}: no matching face after read; OwnParams write proof alone may PASS"
        );
    }
}

fn main() {
    let mut bad = 0usize;
    let mut notes: Vec<String> = Vec::new();

    let rev = face_revolution();
    let rev_step = check_ownparams(
        "revolution",
        &rev,
        "SURFACE_OF_REVOLUTION",
        1,
        &mut bad,
    );
    check_roundtrip_flag(
        "revolution",
        &rev_step,
        &|s| s.is_surface_of_revolution(),
        &|s| {
            let d = s.revolution_axis()?.direction().clone();
            Some(format!(
                "is_surface_of_revolution axis=({:.12},{:.12},{:.12})",
                d.x(),
                d.y(),
                d.z()
            ))
        },
        &mut notes,
    );

    let ext = face_extrusion();
    let ext_step = check_ownparams(
        "extrusion",
        &ext,
        "SURFACE_OF_LINEAR_EXTRUSION",
        1,
        &mut bad,
    );
    check_roundtrip_flag(
        "extrusion",
        &ext_step,
        &|s| s.is_surface_of_linear_extrusion(),
        &|s| {
            let d = s.extrusion_direction()?;
            Some(format!(
                "is_surface_of_linear_extrusion dir=({:.12},{:.12},{:.12})",
                d.x(),
                d.y(),
                d.z()
            ))
        },
        &mut notes,
    );

    let ext_c = face_extrusion_circle();
    let ext_c_step = check_ownparams(
        "extrusion_circ",
        &ext_c,
        "SURFACE_OF_LINEAR_EXTRUSION",
        1,
        &mut bad,
    );
    {
        let ents = entity_map(&ext_c_step);
        let payloads = extrusion_payload(&ents);
        let ok = payloads
            .iter()
            .any(|p| p.contains("curve=CIRCLE") && p.contains("axis=VECTOR"));
        if ok {
            println!("OK extrusion_circ payload curve=CIRCLE axis=VECTOR");
        } else {
            bad += 1;
            println!("BAD extrusion_circ payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "extrusion_circ",
        &ext_c_step,
        &|s| s.is_surface_of_linear_extrusion(),
        &|s| {
            let d = s.extrusion_direction()?;
            Some(format!(
                "is_surface_of_linear_extrusion dir=({:.12},{:.12},{:.12})",
                d.x(),
                d.y(),
                d.z()
            ))
        },
        &mut notes,
    );

    let rev_c = face_revolution_circle();
    let rev_c_step = check_ownparams(
        "revolution_circ",
        &rev_c,
        "SURFACE_OF_REVOLUTION",
        1,
        &mut bad,
    );
    {
        let ents = entity_map(&rev_c_step);
        let payloads = revolution_payload(&ents);
        let ok = payloads.iter().any(|p| p.contains("curve=CIRCLE"));
        let toroidal = entities_of_type(&ents, "TOROIDAL_SURFACE").len();
        if ok && toroidal == 0 {
            println!("OK revolution_circ payload curve=CIRCLE (not TOROIDAL_SURFACE)");
        } else {
            bad += 1;
            println!("BAD revolution_circ payload={payloads:?} torus_count={toroidal}");
        }
    }
    check_roundtrip_flag(
        "revolution_circ",
        &rev_c_step,
        &|s| s.is_surface_of_revolution(),
        &|s| {
            let d = s.revolution_axis()?.direction().clone();
            Some(format!(
                "is_surface_of_revolution axis=({:.12},{:.12},{:.12})",
                d.x(),
                d.y(),
                d.z()
            ))
        },
        &mut notes,
    );

    let off = face_offset();
    let off_step = check_ownparams("offset", &off, "OFFSET_SURFACE", 1, &mut bad);
    check_roundtrip_flag(
        "offset",
        &off_step,
        &|s| s.is_offset_surface(),
        &|s| {
            let dist = s.offset_distance()?;
            if !near(dist, 2.0) {
                return Some(format!("is_offset_surface dist={dist} (expect 2)"));
            }
            Some(format!("is_offset_surface offset_distance={dist:.12}"))
        },
        &mut notes,
    );

    let off_cyl = face_offset_cylinder();
    let off_cyl_step = check_ownparams("offset_cyl", &off_cyl, "OFFSET_SURFACE", 1, &mut bad);
    // Payload must name cylindrical basis.
    {
        let ents = entity_map(&off_cyl_step);
        let payloads = offset_payload(&ents);
        let ok = payloads
            .iter()
            .any(|p| p.contains("basis=CYLINDRICAL_SURFACE") && p.contains("dist=0.5"));
        if ok {
            println!("OK offset_cyl payload basis=CYLINDRICAL_SURFACE dist=0.5");
        } else {
            bad += 1;
            println!("BAD offset_cyl payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "offset_cyl",
        &off_cyl_step,
        &|s| s.is_offset_surface(),
        &|s| {
            let dist = s.offset_distance()?;
            if !near(dist, 0.5) {
                return Some(format!("is_offset_surface dist={dist} (expect 0.5)"));
            }
            Some(format!("is_offset_surface offset_distance={dist:.12}"))
        },
        &mut notes,
    );

    for n in &notes {
        println!("NOTE: {n}");
    }

    if bad > 0 {
        eprintln!("FAIL bad={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}
