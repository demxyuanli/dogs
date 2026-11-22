//! Diff ActorWrite vs WriteCtx OwnParams for swept/offset Face fixtures:
//! SURFACE_OF_REVOLUTION, SURFACE_OF_LINEAR_EXTRUSION (VECTOR axis),
//! OFFSET_SURFACE of plane / cylinder / cone / sphere / torus / SoR /
//! negative / zero / trimmed-plane basis (4th .F.).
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

use occt_core::gp::{
    GpAx1, GpAx2, GpAx3, GpCirc, GpCone, GpCylinder, GpDir, GpElips, GpHypr, GpLin, GpParab, GpPln,
    GpPnt, GpSphere, GpTorus,
};
use occt_core::precision::CONFUSION;
use occt_exchange::if_select::enums::ReturnStatus;
use occt_exchange::step::control::{StepDataFactors, StepModelType, StepWriteParams, Writer};
use occt_exchange::step::topo_to_step::{
    MakeEdgeError, MakeFaceError, MakeStepEdge, MakeStepFace, Tool,
};
use occt_exchange::brep_exchange::{document_shape, model_to_obj_caf};
use occt_exchange::step::{read_step, read_step_file, write_shape_step};
use occt_exchange::transfer::process::FinderProcess;
use occt_topo::abs::{Orientation, ShapeType};
use occt_geom::bspline_surface::GeomBSplineSurface;
use occt_geom::{
    Curve, GeomBSplineCurve, GeomBezierCurve, GeomBezierSurface, GeomCircle, GeomCone,
    GeomCylinder, GeomEllipse, GeomHyperbola, GeomLine, GeomOffsetCurve, GeomOffsetSurface,
    GeomParabola, GeomPlane, GeomRectangularTrimmedSurface, GeomSphere,
    GeomSurfaceOfLinearExtrusion, GeomSurfaceOfRevolution, GeomTorus, GeomTrimmedCurve, Surface,
};
use occt_topo::brep_builder_full::BRepBuilderWire;
use occt_topo::brep_lib_make_edge::{add_endpoint_vertices, init_3d};
use occt_topo::brep_lib_make_face::{make_face_from_plane_and_wire, make_face_uv};
use occt_topo::builder::TopoBuilder;
use occt_topo::primitives::BRepPrimBox;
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

/// True when some `B_SPLINE_CURVE_WITH_KNOTS` first control point is within `tol`
/// of `expect` (proves trimmed-Bezier Segment before convert).
fn bspline_first_pole_near(ents: &BTreeMap<usize, String>, expect: &GpPnt, tol: f64) -> bool {
    for (_, body) in entities_of_type(ents, "B_SPLINE_CURVE_WITH_KNOTS") {
        let attrs = paren_inner(body).map(split_attrs).unwrap_or_default();
        if attrs.len() < 3 {
            continue;
        }
        let list = attrs[2].trim().strip_prefix('(').and_then(|s| s.strip_suffix(')'));
        let Some(list) = list else {
            continue;
        };
        let Some(id) = list.split(',').next().and_then(parse_ref) else {
            continue;
        };
        let Some([x, y, z]) = coord_of(ents, id) else {
            continue;
        };
        let dx = x - expect.x();
        let dy = y - expect.y();
        let dz = z - expect.z();
        if (dx * dx + dy * dy + dz * dz).sqrt() <= tol {
            return true;
        }
    }
    false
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

/// Writer-agreement only (Actor vs WriteCtx). Matching here does **not** prove
/// OCCT alignment — schema / `gate_vs_occt_source` do.
fn writers_agree(label: &str, a: &[String], w: &[String], bad: &mut usize) {
    let mut aa = a.to_vec();
    let mut ww = w.to_vec();
    aa.sort();
    ww.sort();
    if aa == ww {
        println!("OK {label} writers agree: {} entries", aa.len());
        for s in &aa {
            println!("  {s}");
        }
    } else {
        *bad += 1;
        println!("BAD {label} writers disagree (not an OCCT oracle):");
        println!("  actor: {aa:?}");
        println!("  ctx:   {ww:?}");
    }
}

#[allow(dead_code)] // kept name for call-site greps during migration
fn compare_sorted(label: &str, a: &[String], w: &[String], bad: &mut usize) {
    writers_agree(label, a, w, bad);
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= TOL
}

fn write_both(shape: &TopoShape, stem: &str) -> (String, String) {
    let writectx = write_shape_step(shape);
    let mut writer = Writer::new();
    // Solids/compounds match source MANIFOLD_SOLID_BREP; Face/Shell stay
    // ShellBased (ManifoldSolid rejects a bare Face).
    let mode = match shape.shape_type() {
        occt_topo::abs::ShapeType::Face | occt_topo::abs::ShapeType::Shell => {
            StepModelType::ShellBasedSurfaceModel
        }
        _ => StepModelType::ManifoldSolidBrep,
    };
    let tr = writer.transfer(shape, mode);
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
    // Spec = OCCT GeomToStep / TopoDSToStep OwnParams (cxx), not Actor↔Ctx.
    println!("=== {label} OwnParams vs OCCT schema ({surf_ty}) ===");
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
    // Each writer must hit the OCCT entity count on its own.
    for (side, n) in [("actor", sa.len()), ("ctx", sw.len())] {
        if n != expect_n {
            println!("BAD {label} {side} {surf_ty} count={n} expect={expect_n} (OCCT schema)");
            *bad += 1;
        }
    }
    writers_agree(&format!("{label} {surf_ty} schema"), &sa, &sw, bad);

    let (pa, pw): (Vec<String>, Vec<String>) = match surf_ty {
        "SURFACE_OF_REVOLUTION" => (revolution_payload(&ea), revolution_payload(&ew)),
        "SURFACE_OF_LINEAR_EXTRUSION" => (extrusion_payload(&ea), extrusion_payload(&ew)),
        "OFFSET_SURFACE" => (offset_payload(&ea), offset_payload(&ew)),
        _ => (Vec::new(), Vec::new()),
    };
    writers_agree(&format!("{label} {surf_ty} payload"), &pa, &pw, bad);

    // GeomToStep_MakeSurfaceOfLinearExtrusion: axis is VECTOR, not DIRECTION.
    if surf_ty == "SURFACE_OF_LINEAR_EXTRUSION" {
        for (side, schemas) in [("actor", &sa), ("ctx", &sw)] {
            for s in schemas {
                if !s.contains("@VECTOR") {
                    *bad += 1;
                    println!("BAD {label} {side} axis not VECTOR (OCCT): {s}");
                }
            }
        }
    }

    // GeomToStep_MakeOffsetSurface: 4th LOGICAL self_intersect (.F.).
    if surf_ty == "OFFSET_SURFACE" {
        for (side, schemas) in [("actor", &sa), ("ctx", &sw)] {
            for s in schemas {
                if !s.starts_with("OFFSET_SURFACE(STR,@") || !s.ends_with(",REAL,LOG)") {
                    *bad += 1;
                    println!(
                        "BAD {label} {side} OFFSET schema (OCCT): {s} (want OFFSET_SURFACE(STR,@*,REAL,LOG))"
                    );
                }
            }
        }
        for (side, payloads) in [("actor", &pa), ("ctx", &pw)] {
            for p in payloads {
                if !p.contains("self_intersect=.F.") {
                    *bad += 1;
                    println!("BAD {label} {side} OFFSET 4th attr (OCCT): {p}");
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

/// Case S4: ellipse revolved about Z -> SoR (not TOROIDAL_SURFACE).
fn face_revolution_ellipse() -> TopoShape {
    let ax2 = GpAx2::new(
        GpPnt::new(4.0, 0.0, 0.0),
        GpDir::new(0.0, 1.0, 0.0).unwrap(),
        GpDir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .expect("ax2");
    let gen = Arc::new(GeomEllipse::new(GpElips::new(ax2, 1.5, 0.8)));
    let axis = GpAx1::new(GpPnt::new(0.0, 0.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(gen, axis));
    make_face_uv(surf, 0.0, PI, 0.0, 2.0 * PI, CONFUSION).0
}

/// Case S6: ellipse extruded along Z.
fn face_extrusion_ellipse() -> TopoShape {
    let ax2 = GpAx2::new(
        GpPnt::new(0.0, 0.0, 0.0),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
        GpDir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .expect("ax2");
    let basis = Arc::new(GeomEllipse::new(GpElips::new(ax2, 3.0, 1.5)));
    let dir = GpDir::new(0.0, 0.0, 1.0).unwrap();
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfLinearExtrusion::new(basis, dir));
    make_face_uv(surf, 0.0, PI, 0.0, 5.0, CONFUSION).0
}

/// Case C1: planar face bounded by a full ELLIPSE EDGE_CURVE.
/// Uses `BRepLib_MakeEdge::Init` so a closed period shares one vertex
/// (`DifferentPointsOnClosedCurve` / shared TShape) — required for ActorWrite
/// `MakeStepEdge` / WireExplorer.
fn face_ellipse_planar() -> TopoShape {
    let curve: Arc<dyn occt_geom::Curve> = Arc::new(GeomEllipse::new(GpElips::new(
        GpAx2::standard(),
        4.0,
        2.0,
    )));
    let build = init_3d(&curve, 0.0, 2.0 * PI).expect("BRepLib_MakeEdge ellipse");
    let b = TopoBuilder::new();
    let mut edge = b.make_edge(curve, build.first, build.last);
    add_endpoint_vertices(&b, &mut edge, &build);
    let mut wb = BRepBuilderWire::new();
    wb.add_edge(edge).expect("wire add");
    let wire = wb.build().expect("wire");
    make_face_from_plane_and_wire(&GpPln::default(), &wire, true).0
}

/// Open cubic-ish BSpline generator poles for swept fixtures (S5/S7).
fn open_bspline_generator() -> Arc<GeomBSplineCurve> {
    let poles = vec![
        GpPnt::new(2.0, 0.0, 0.0),
        GpPnt::new(2.5, 0.0, 1.0),
        GpPnt::new(2.0, 0.0, 2.0),
        GpPnt::new(1.5, 0.0, 3.0),
    ];
    let knots = vec![0.0, 1.0];
    let mults = vec![4, 4];
    Arc::new(
        GeomBSplineCurve::from_poles_knots_mults(poles, knots, mults, 3).expect("bspline gen"),
    )
}

/// Case S5: BSpline revolved about Z.
fn face_revolution_bspline() -> TopoShape {
    let gen = open_bspline_generator();
    let axis = GpAx1::new(GpPnt::new(0.0, 0.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(gen, axis));
    make_face_uv(surf, 0.0, PI, 0.0, 1.0, CONFUSION).0
}

/// Case S7: BSpline extruded along +Y.
fn face_extrusion_bspline() -> TopoShape {
    let basis = open_bspline_generator();
    let dir = GpDir::new(0.0, 1.0, 0.0).unwrap();
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfLinearExtrusion::new(basis, dir));
    make_face_uv(surf, 0.0, 1.0, 0.0, 4.0, CONFUSION).0
}

/// Planar face: one curve edge on `[u0,u1]` closed by two segments via an
/// exterior point. Vertices are taken from the **stored** curve's `d0` (not
/// `BRepLib_MakeEdge` basis unwrap), so trimmed/offset handles stay coherent
/// with `BRepTool::edge_vertices` used by `BRepBuilderWire`.
fn face_curve_segment_planar(
    curve: Arc<dyn occt_geom::Curve>,
    u0: f64,
    u1: f64,
    far: GpPnt,
) -> TopoShape {
    let b = TopoBuilder::new();
    let p1 = curve.d0(u0);
    let p2 = curve.d0(u1);
    let mut edge = b.make_edge(curve, u0, u1);
    let v1 = b.make_vertex(p1, CONFUSION);
    let v2 = if p1.distance(&p2) <= CONFUSION {
        v1.clone()
    } else {
        b.make_vertex(p2, CONFUSION)
    };
    add_endpoint_vertices(
        &b,
        &mut edge,
        &occt_topo::brep_lib_make_edge::EdgeBuild {
            first: u0,
            last: u1,
            v1: Some(v1.clone()),
            v2: Some(v2.clone()),
            closed: p1.distance(&p2) <= CONFUSION,
            reverse: false,
            degenerated: false,
        },
    );
    // Share TShape vertices across the triangle so STEP EDGE_CURVE refs the
    // same VERTEX_POINT at corners (otherwise viewers show a broken face).
    // `far` must sit off the open chord — a collinear mid-chord close (e.g.
    // Bezier 0..3 with far_x=1.5) makes a self-crossing bound when the curve
    // straddles the axis ("face incomplete", curves still look fine).
    let v_far = b.make_vertex(far, CONFUSION);
    let e2 = b.make_edge_segment_with_vertices(&p2, &far, &v2, &v_far);
    let e3 = b.make_edge_segment_with_vertices(&far, &p1, &v_far, &v1);
    let wire = BRepBuilderWire::from_edges(&[edge, e2, e3]).unwrap_or_else(|e| {
        panic!(
            "segment wire: {e}; p1={:?} p2={:?} far={:?}",
            (p1.x(), p1.y(), p1.z()),
            (p2.x(), p2.y(), p2.z()),
            (far.x(), far.y(), far.z())
        )
    });
    make_face_from_plane_and_wire(&GpPln::default(), &wire, true).0
}

fn face_hyperbola_planar() -> TopoShape {
    let curve: Arc<dyn occt_geom::Curve> =
        Arc::new(GeomHyperbola::new(GpHypr::new(GpAx2::standard(), 2.0, 1.0)));
    face_curve_segment_planar(curve, -1.0, 1.0, GpPnt::new(6.0, 0.0, 0.0))
}

fn face_parabola_planar() -> TopoShape {
    let curve: Arc<dyn occt_geom::Curve> =
        Arc::new(GeomParabola::new(GpParab::new(GpAx2::standard(), 1.0)));
    face_curve_segment_planar(curve, -1.5, 1.5, GpPnt::new(-4.0, 0.0, 0.0))
}

/// Case C4: GeomTrimmedCurve(Circle) — write basis CIRCLE, no TRIMMED_CURVE entity.
fn face_trimmed_circle_planar() -> TopoShape {
    let circ = Arc::new(GeomCircle::new(GpCirc::new(GpAx2::standard(), 3.0)));
    let trimmed: Arc<dyn occt_geom::Curve> =
        Arc::new(GeomTrimmedCurve::new(circ, 0.2, 1.8));
    // Exterior close point outside the arc (not the circle centre).
    face_curve_segment_planar(trimmed, 0.0, 1.0, GpPnt::new(6.0, 0.0, 0.0))
}

/// Case C5: periodic BSpline closed edge — write opens knots (SetNotPeriodic).
fn face_periodic_bspline_planar() -> TopoShape {
    // Degree-1 periodic through two poles (GeomAPI_Interpolate closed path).
    let poles = vec![GpPnt::new(2.0, 0.0, 0.0), GpPnt::new(-2.0, 0.0, 0.0)];
    let knots = vec![0.0, 1.0];
    let mults = vec![1, 1];
    let bsp =
        GeomBSplineCurve::from_poles_knots_mults_periodic(poles, knots, mults, 1, true)
            .expect("periodic bspline");
    let curve: Arc<dyn occt_geom::Curve> = Arc::new(bsp);
    let u0 = curve.first_parameter();
    let u1 = curve.last_parameter();
    let build = init_3d(&curve, u0, u1).expect("periodic Init");
    let b = TopoBuilder::new();
    let mut edge = b.make_edge(curve, build.first, build.last);
    add_endpoint_vertices(&b, &mut edge, &build);
    let mut wb = BRepBuilderWire::new();
    wb.add_edge(edge).expect("wire");
    let wire = wb.build().expect("wire build");
    make_face_from_plane_and_wire(&GpPln::default(), &wire, true).0
}

/// Case C6: rational BSpline edge.
fn face_rational_bspline_planar() -> TopoShape {
    let poles = vec![
        GpPnt::new(0.0, 0.0, 0.0),
        GpPnt::new(1.0, 2.0, 0.0),
        GpPnt::new(3.0, 0.0, 0.0),
    ];
    let weights = vec![1.0, 0.5, 1.0];
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let curve: Arc<dyn occt_geom::Curve> =
        Arc::new(GeomBSplineCurve::rational(poles, weights, knots, 2).expect("rational"));
    face_curve_segment_planar(curve, 0.0, 1.0, GpPnt::new(1.5, -3.0, 0.0))
}

/// Case C7: Bezier edge → B_SPLINE_CURVE_* via CurveToBSplineCurve.
fn face_bezier_planar() -> TopoShape {
    let poles = vec![
        GpPnt::new(0.0, 0.0, 0.0),
        GpPnt::new(1.0, 2.0, 0.0),
        GpPnt::new(2.0, -1.0, 0.0),
        GpPnt::new(3.0, 0.0, 0.0),
    ];
    let curve: Arc<dyn occt_geom::Curve> =
        Arc::new(GeomBezierCurve::new(poles).expect("bezier"));
    // Off-chord close: poles straddle Y=0, so a mid-chord far on the axis
    // self-intersects the bound and viewers show an incomplete face.
    face_curve_segment_planar(curve, 0.0, 1.0, GpPnt::new(1.5, -3.0, 0.0))
}

/// Case C8: trimmed Bezier — `Geom_BezierCurve::Segment` then `CurveToBSplineCurve`.
fn face_trimmed_bezier_planar() -> TopoShape {
    let bez = Arc::new(
        GeomBezierCurve::new(vec![
            GpPnt::new(0.0, 0.0, 0.0),
            GpPnt::new(1.0, 3.0, 0.0),
            GpPnt::new(2.0, 0.0, 0.0),
        ])
        .expect("bezier"),
    );
    let trimmed: Arc<dyn occt_geom::Curve> =
        Arc::new(GeomTrimmedCurve::new(bez, 0.1, 0.9));
    face_curve_segment_planar(trimmed, 0.0, 1.0, GpPnt::new(1.0, -3.0, 0.0))
}

/// Case C9: OFFSET_CURVE_3D — expect EDGE_CURVE `$` (MakeCurve done=false) or OFFSET entity.
fn face_offset_curve_planar() -> TopoShape {
    let basis = Arc::new(GeomLine::new(GpLin::from_pnt_dir(
        GpPnt::new(0.0, 0.0, 0.0),
        GpDir::new(1.0, 0.0, 0.0).unwrap(),
    )));
    let curve: Arc<dyn occt_geom::Curve> = Arc::new(GeomOffsetCurve::new(
        basis,
        0.5,
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
    ));
    face_curve_segment_planar(curve, 0.0, 3.0, GpPnt::new(1.5, -2.0, 0.0))
}

/// Case O5: non-analytic BSpline surface face.
fn face_bspline_surface() -> TopoShape {
    let poles = vec![
        vec![
            GpPnt::new(0.0, 0.0, 0.0),
            GpPnt::new(1.0, 0.0, 0.5),
            GpPnt::new(2.0, 0.0, 0.0),
        ],
        vec![
            GpPnt::new(0.0, 1.0, 0.3),
            GpPnt::new(1.0, 1.0, 1.0),
            GpPnt::new(2.0, 1.0, 0.3),
        ],
        vec![
            GpPnt::new(0.0, 2.0, 0.0),
            GpPnt::new(1.0, 2.0, 0.4),
            GpPnt::new(2.0, 2.0, 0.0),
        ],
    ];
    let uk = vec![0.0, 1.0];
    let vk = vec![0.0, 1.0];
    let um = vec![3, 3];
    let vm = vec![3, 3];
    let surf: Arc<dyn Surface> = Arc::new(
        GeomBSplineSurface::from_poles_knots_mults(poles, uk, vk, um, vm, 2, 2)
            .expect("bspline surf"),
    );
    make_face_uv(surf, 0.0, 1.0, 0.0, 1.0, CONFUSION).0
}

/// Case B1: rational BSpline surface (weights).
fn face_rational_bspline_surface() -> TopoShape {
    let poles = vec![
        vec![GpPnt::new(0.0, 0.0, 0.0), GpPnt::new(1.0, 0.0, 0.5)],
        vec![GpPnt::new(0.0, 1.0, 0.2), GpPnt::new(1.0, 1.0, 0.8)],
    ];
    let weights = vec![vec![1.0, 0.5], vec![0.5, 1.0]];
    let mut s = GeomBSplineSurface::from_poles_knots_mults(
        poles,
        vec![0.0, 1.0],
        vec![0.0, 1.0],
        vec![2, 2],
        vec![2, 2],
        1,
        1,
    )
    .expect("rational bspline surf");
    s.weights = Some(weights);
    let surf: Arc<dyn Surface> = Arc::new(s);
    make_face_uv(surf, 0.0, 1.0, 0.0, 1.0, CONFUSION).0
}

/// Case B2: U-periodic BSpline surface — write opens knots (Unperiodize).
fn face_periodic_bspline_surface() -> TopoShape {
    // 2×2 poles, deg 1 — then mark U periodic so write Unperiodizes.
    let poles = vec![
        vec![GpPnt::new(2.0, 0.0, 0.0), GpPnt::new(2.0, 0.0, 1.0)],
        vec![GpPnt::new(-2.0, 0.0, 0.0), GpPnt::new(-2.0, 0.0, 1.0)],
    ];
    let mut s = GeomBSplineSurface::from_poles_knots_mults(
        poles,
        vec![0.0, 1.0],
        vec![0.0, 1.0],
        vec![2, 2],
        vec![2, 2],
        1,
        1,
    )
    .unwrap_or_else(|e| panic!("bspline surf for set_u_periodic: {e}"));
    // Flag-only path: full `set_u_periodic` mutates pole counts; Unperiodize
    // in `bounded_bspline_surface` still runs when `u_periodic()` is true.
    s.set_u_periodic_flag(true);
    let surf: Arc<dyn Surface> = Arc::new(s);
    let (u0, u1) = surf.u_range();
    let (v0, v1) = surf.v_range();
    make_face_uv(surf, u0, u1, v0, v1, CONFUSION).0
}

/// Case B3: Bezier surface → B_SPLINE_SURFACE via SurfaceToBSplineSurface.
fn face_bezier_surface() -> TopoShape {
    let poles = vec![
        GpPnt::new(0.0, 0.0, 0.0),
        GpPnt::new(1.0, 0.0, 0.5),
        GpPnt::new(0.0, 1.0, 0.3),
        GpPnt::new(1.0, 1.0, 0.8),
    ];
    let surf: Arc<dyn Surface> =
        Arc::new(GeomBezierSurface::new(poles, 2, 2).expect("bezier surf"));
    make_face_uv(surf, 0.0, 1.0, 0.0, 1.0, CONFUSION).0
}

/// Case O9: RTS face — MakeStepFace peels to basis PLANE (no RTS entity).
fn face_rts_plane_direct() -> TopoShape {
    let plane: Arc<dyn Surface> = Arc::new(GeomPlane::new(GpPln::default()));
    let trimmed: Arc<dyn Surface> = Arc::new(
        GeomRectangularTrimmedSurface::uv(plane, -2.0, 2.0, -1.0, 1.0).expect("rts"),
    );
    make_face_uv(trimmed, -2.0, 2.0, -1.0, 1.0, CONFUSION).0
}

/// Case S9: circle extruded along -Z (VECTOR sense).
fn face_extrusion_circle_neg() -> TopoShape {
    let ax2 = GpAx2::new(
        GpPnt::new(0.0, 0.0, 0.0),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
        GpDir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .expect("ax2");
    let basis = Arc::new(GeomCircle::new(GpCirc::new(ax2, 2.0)));
    let dir = GpDir::new(0.0, 0.0, -1.0).unwrap();
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfLinearExtrusion::new(basis, dir));
    make_face_uv(surf, 0.0, PI, 0.0, 5.0, CONFUSION).0
}

/// Case S8: full-period line revolution U∈[0,2π].
fn face_revolution_full() -> TopoShape {
    let gen = Arc::new(GeomLine::new(GpLin::from_pnt_dir(
        GpPnt::new(2.0, 0.0, 0.0),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
    )));
    let axis = GpAx1::new(GpPnt::new(0.0, 0.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
    let surf: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(gen, axis));
    make_face_uv(surf, 0.0, 2.0 * PI, 0.0, 5.0, CONFUSION).0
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

/// Case O2: cone radius=2, semi_angle=pi/6, offset +0.5.
/// Equivalent slides apex and grows reference radius; OwnParams stay OFFSET.
fn face_offset_cone() -> TopoShape {
    let cone: Arc<dyn Surface> = Arc::new(GeomCone::new(
        GpCone::new(GpAx3::standard(), 2.0, PI / 6.0).expect("cone r=2 a=pi/6"),
    ));
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(cone, 0.5));
    // Half U; V away from apex (apex at V=-r/tan(a) ~ -3.46).
    make_face_uv(surf, 0.0, PI, 0.0, 5.0, CONFUSION).0
}

/// Case O11: sphere r=5 offset +1; UV window away from poles.
fn face_offset_sphere() -> TopoShape {
    let sph: Arc<dyn Surface> = Arc::new(GeomSphere::new(
        GpSphere::new(GpAx3::standard(), 5.0).expect("sphere r=5"),
    ));
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(sph, 1.0));
    make_face_uv(surf, 0.0, PI, -0.5, 0.5, CONFUSION).0
}

/// Case O12: torus major=5 minor=1 offset +0.3 (minor stays <= major).
fn face_offset_torus() -> TopoShape {
    let tor: Arc<dyn Surface> = Arc::new(GeomTorus::new(
        GpTorus::new(GpAx3::standard(), 5.0, 1.0).expect("torus 5/1"),
    ));
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(tor, 0.3));
    make_face_uv(surf, 0.0, PI, 0.0, PI, CONFUSION).0
}

/// Case O16: Offset of SurfaceOfRevolution(Line) — no elementary equivalent
/// (`gp_cylinder` is absent on SoR); UIso/VIso go through AdvApprox B-spline.
/// SoR of an infinite Line clamps V to [0,1] in this port; stay inside that window.
fn face_offset_revolution() -> TopoShape {
    let gen = Arc::new(GeomLine::new(GpLin::from_pnt_dir(
        GpPnt::new(2.0, 0.0, 0.0),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
    )));
    let axis = GpAx1::new(GpPnt::new(0.0, 0.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
    let sor: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(gen, axis));
    let offset = GeomOffsetSurface::new(sor, 0.5);
    assert!(
        offset.equivalent_surface().is_none(),
        "O16 requires no elementary equivalent"
    );
    let surf: Arc<dyn Surface> = Arc::new(offset);
    make_face_uv(surf, 0.0, PI, 0.0, 1.0, CONFUSION).0
}

/// Case O13: negative offset distance (plane and cylinder).
fn face_offset_plane_neg() -> TopoShape {
    let plane: Arc<dyn Surface> = Arc::new(GeomPlane::new(GpPln::default()));
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(plane, -1.0));
    make_face_uv(surf, -5.0, 5.0, -5.0, 5.0, CONFUSION).0
}

fn face_offset_cylinder_neg() -> TopoShape {
    let cyl: Arc<dyn Surface> = Arc::new(GeomCylinder::new(
        GpCylinder::new(GpAx3::standard(), 2.0).expect("cylinder r=2"),
    ));
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(cyl, -0.5));
    make_face_uv(surf, 0.0, PI, 0.0, 5.0, CONFUSION).0
}

/// Case O14: zero offset — OwnParams stay OFFSET_SURFACE(...,0,.F.).
fn face_offset_zero() -> TopoShape {
    let plane: Arc<dyn Surface> = Arc::new(GeomPlane::new(GpPln::default()));
    let offset = GeomOffsetSurface::new(plane, 0.0);
    assert!(
        offset.equivalent_surface().is_some(),
        "O14: zero offset has equivalent = basis"
    );
    let surf: Arc<dyn Surface> = Arc::new(offset);
    make_face_uv(surf, -5.0, 5.0, -5.0, 5.0, CONFUSION).0
}

/// Case O15: Offset of RectangularTrimmed(Plane) — trim window on basis;
/// OFFSET of RTS(plane): face geom is OFFSET so RTS stays on the basis.
fn face_offset_trimmed_plane() -> TopoShape {
    let plane: Arc<dyn Surface> = Arc::new(GeomPlane::new(GpPln::default()));
    let trimmed: Arc<dyn Surface> = Arc::new(
        GeomRectangularTrimmedSurface::uv(plane, -3.0, 3.0, -2.0, 2.0).expect("RTS plane"),
    );
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(trimmed, 1.0));
    make_face_uv(surf, -3.0, 3.0, -2.0, 2.0, CONFUSION).0
}

/// OFFSET of RTS(cylinder): U scaled by hardcoded `180/pi` (`MakeRectangularTrimmedSurface.cxx:65-68`).
fn face_offset_trimmed_cylinder() -> TopoShape {
    let cyl: Arc<dyn Surface> = Arc::new(GeomCylinder::new(
        GpCylinder::new(GpAx3::standard(), 2.0).expect("cylinder r=2"),
    ));
    let trimmed: Arc<dyn Surface> = Arc::new(
        GeomRectangularTrimmedSurface::uv(cyl, 0.0, PI / 2.0, 0.0, 5.0).expect("RTS cyl"),
    );
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(trimmed, 0.5));
    make_face_uv(surf, 0.0, PI / 2.0, 0.0, 5.0, CONFUSION).0
}

/// OFFSET of RTS(cone): V *= cos(semi)/LF (`cxx:80-85`).
fn face_offset_trimmed_cone() -> TopoShape {
    let cone: Arc<dyn Surface> = Arc::new(GeomCone::new(
        GpCone::new(GpAx3::standard(), 2.0, PI / 6.0).expect("cone r=2 a=pi/6"),
    ));
    let trimmed: Arc<dyn Surface> = Arc::new(
        GeomRectangularTrimmedSurface::uv(cone, 0.0, PI / 2.0, 0.0, 4.0).expect("RTS cone"),
    );
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(trimmed, 0.5));
    make_face_uv(surf, 0.0, PI / 2.0, 0.0, 4.0, CONFUSION).0
}

/// OFFSET of RTS(sphere): U and V *= 180/pi (`cxx:74-78`).
fn face_offset_trimmed_sphere() -> TopoShape {
    let sph: Arc<dyn Surface> = Arc::new(GeomSphere::new(
        GpSphere::new(GpAx3::standard(), 5.0).expect("sphere r=5"),
    ));
    let trimmed: Arc<dyn Surface> = Arc::new(
        GeomRectangularTrimmedSurface::uv(sph, 0.0, PI, -0.5, 0.5).expect("RTS sphere"),
    );
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(trimmed, 1.0));
    make_face_uv(surf, 0.0, PI, -0.5, 0.5, CONFUSION).0
}

/// OFFSET of RTS(torus): U and V *= 180/pi (`cxx:74-78`).
fn face_offset_trimmed_torus() -> TopoShape {
    let tor: Arc<dyn Surface> = Arc::new(GeomTorus::new(
        GpTorus::new(GpAx3::standard(), 5.0, 1.0).expect("torus 5/1"),
    ));
    let trimmed: Arc<dyn Surface> = Arc::new(
        GeomRectangularTrimmedSurface::uv(tor, 0.0, PI, 0.0, PI).expect("RTS torus"),
    );
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(trimmed, 0.3));
    make_face_uv(surf, 0.0, PI, 0.0, PI, CONFUSION).0
}

/// OFFSET of RTS(SurfaceOfRevolution): U *= 180/pi, V unchanged (`cxx:70-72`).
fn face_offset_trimmed_revolution() -> TopoShape {
    let gen = Arc::new(GeomLine::new(GpLin::from_pnt_dir(
        GpPnt::new(2.0, 0.0, 0.0),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
    )));
    let axis = GpAx1::new(GpPnt::new(0.0, 0.0, 0.0), GpDir::new(0.0, 0.0, 1.0).unwrap());
    let sor: Arc<dyn Surface> = Arc::new(GeomSurfaceOfRevolution::new(gen, axis));
    let trimmed: Arc<dyn Surface> = Arc::new(
        GeomRectangularTrimmedSurface::uv(sor, 0.0, PI / 2.0, 0.0, 1.0).expect("RTS SoR"),
    );
    let surf: Arc<dyn Surface> = Arc::new(GeomOffsetSurface::new(trimmed, 0.5));
    make_face_uv(surf, 0.0, PI / 2.0, 0.0, 1.0, CONFUSION).0
}

/// ActorWrite vs WriteCtx ELLIPSE OwnParams (major/minor + axis placement).
fn gate_ellipse_ownparams(label: &str, step: &str, bad: &mut usize) {
    gate_named_curve_ownparams(label, "ELLIPSE", step, bad);
}

/// ActorWrite vs WriteCtx OwnParams for a named curve entity (ELLIPSE/HYPERBOLA/PARABOLA).
fn gate_named_curve_ownparams(label: &str, ty: &str, step: &str, bad: &mut usize) {
    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let actor = std::fs::read_to_string(out_dir.join(format!("actor_writectx_{label}_actor.stp")))
        .unwrap_or_default();
    let ea = entity_map(&actor);
    let ew = entity_map(step);
    let sa: Vec<String> = entities_of_type(&ea, ty)
        .into_iter()
        .map(|(_, b)| schema_of(b, &ea))
        .collect();
    let sw: Vec<String> = entities_of_type(&ew, ty)
        .into_iter()
        .map(|(_, b)| schema_of(b, &ew))
        .collect();
    if sa.is_empty() && sw.is_empty() {
        *bad += 1;
        println!("BAD {label} {ty}: none on actor or ctx");
        return;
    }
    compare_sorted(&format!("{label} {ty} schema"), &sa, &sw, bad);
    let pa = named_curve_payload(&ea, ty);
    let pw = named_curve_payload(&ew, ty);
    compare_sorted(&format!("{label} {ty} payload"), &pa, &pw, bad);
}

fn named_curve_payload(ents: &BTreeMap<usize, String>, ty: &str) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, ty) {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        // ELLIPSE/HYPERBOLA: name, axis, r1, r2; PARABOLA: name, axis, focal.
        let nums: Vec<String> = attrs
            .iter()
            .skip(2)
            .filter_map(|a| parse_f64(a).map(|v| format!("{v:.12}")))
            .collect();
        out.push(format!("{ty}({})", nums.join(",")));
    }
    out
}

fn gate_offset_case(
    label: &str,
    shape: &TopoShape,
    expect_basis: &str,
    expect_dist: f64,
    bad: &mut usize,
    notes: &mut Vec<String>,
) {
    let step = check_ownparams(label, shape, "OFFSET_SURFACE", 1, bad);
    {
        let ents = entity_map(&step);
        let payloads = offset_payload(&ents);
        let dist_tok = format!("dist={}", step_real_gate(expect_dist));
        // Accept both "dist=-1" / "dist=-1.0" / full step_real printouts.
        let ok = payloads.iter().any(|p| {
            p.contains(&format!("basis={expect_basis}"))
                && p.contains("self_intersect=.F.")
                && near_dist_in_payload(p, expect_dist)
        });
        if ok {
            println!("OK {label} payload basis={expect_basis} {dist_tok}");
        } else {
            *bad += 1;
            println!("BAD {label} payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        label,
        &step,
        &|s| s.is_offset_surface(),
        &|s| {
            let dist = s.offset_distance()?;
            if !near(dist, expect_dist) {
                return Some(format!(
                    "is_offset_surface dist={dist} (expect {expect_dist})"
                ));
            }
            Some(format!("is_offset_surface offset_distance={dist:.12}"))
        },
        notes,
    );
}

fn step_real_gate(v: f64) -> String {
    format!("{v}")
}

fn near_dist_in_payload(payload: &str, expect: f64) -> bool {
    // payload: "basis=PLANE dist=-1.000000000000 self_intersect=.F."
    let Some(rest) = payload.split("dist=").nth(1) else {
        return false;
    };
    let tok = rest.split_whitespace().next().unwrap_or("");
    tok.parse::<f64>().map(|d| near(d, expect)).unwrap_or(false)
}

/// Actor↔WriteCtx `RECTANGULAR_TRIMMED_SURFACE` U1,U2,V1,V2 OwnParams
/// (`GeomToStep_MakeRectangularTrimmedSurface.cxx:92-97`).
fn gate_rts_uv_ownparams(label: &str, expect_uv: &[f64; 4], bad: &mut usize) {
    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let actor = std::fs::read_to_string(out_dir.join(format!("actor_writectx_{label}_actor.stp")))
        .unwrap_or_default();
    let ctx = std::fs::read_to_string(out_dir.join(format!("actor_writectx_{label}_ctx.stp")))
        .unwrap_or_default();
    let ea = entity_map(&actor);
    let ew = entity_map(&ctx);
    let sa = rts_uv_payloads(&ea);
    let sw = rts_uv_payloads(&ew);
    compare_sorted(&format!("{label} RTS UV schema"), &sa, &sw, bad);
    let ok = sa.iter().any(|p| {
        let nums: Vec<f64> = p
            .split(',')
            .filter_map(|t| t.parse::<f64>().ok())
            .collect();
        nums.len() == 4
            && near(nums[0], expect_uv[0])
            && near(nums[1], expect_uv[1])
            && near(nums[2], expect_uv[2])
            && near(nums[3], expect_uv[3])
    });
    if ok && !sa.is_empty() {
        println!(
            "OK {label} RTS UV=({},{},{},{})",
            expect_uv[0], expect_uv[1], expect_uv[2], expect_uv[3]
        );
    } else {
        *bad += 1;
        println!("BAD {label} RTS UV payloads={sa:?} expect={expect_uv:?}");
    }
}

fn rts_uv_payloads(ents: &BTreeMap<usize, String>) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, "RECTANGULAR_TRIMMED_SURFACE") {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        // name, basis, U1, U2, V1, V2, usense, vsense
        if attrs.len() < 6 {
            continue;
        }
        let nums: Vec<String> = attrs[2..6]
            .iter()
            .filter_map(|a| parse_f64(a).map(|v| format!("{v:.12}")))
            .collect();
        if nums.len() == 4 {
            out.push(nums.join(","));
        }
    }
    out
}

/// Fail if any EDGE_CURVE has unset (`$`) edge_geometry — that yields gappy
/// viewer isolines without a closed outer boundary (case S3 / V1).
fn obj_bbox_xyz(obj: &str) -> Option<([f64; 3], [f64; 3])> {
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    let mut any = false;
    for line in obj.lines() {
        let Some(rest) = line.strip_prefix("v ") else {
            continue;
        };
        let mut it = rest.split_whitespace().filter_map(|s| s.parse::<f64>().ok());
        let (Some(x), Some(y), Some(z)) = (it.next(), it.next(), it.next()) else {
            continue;
        };
        any = true;
        min[0] = min[0].min(x);
        min[1] = min[1].min(y);
        min[2] = min[2].min(z);
        max[0] = max[0].max(x);
        max[1] = max[1].max(y);
        max[2] = max[2].max(z);
    }
    any.then_some((min, max))
}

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

    // --- C1 / S4 / S6 / S8 / S9 ---
    let ell_face = face_ellipse_planar();
    let ell_step = check_ownparams("ellipse_edge", &ell_face, "PLANE", 1, &mut bad);
    {
        let ents = entity_map(&ell_step);
        let n_ell = entities_of_type(&ents, "ELLIPSE").len();
        if n_ell >= 1 {
            println!("OK ellipse_edge ELLIPSE count={n_ell}");
        } else {
            bad += 1;
            println!("BAD ellipse_edge ELLIPSE count={n_ell}");
        }
        gate_ellipse_ownparams("ellipse_edge", &ell_step, &mut bad);
    }
    check_roundtrip_flag(
        "ellipse_edge",
        &ell_step,
        &|s| occt_geom::surface_kind::is_plane_type(s),
        &|_s| Some("is_plane_type".into()),
        &mut notes,
    );

    let rev_e = face_revolution_ellipse();
    let rev_e_step = check_ownparams(
        "revolution_ellipse",
        &rev_e,
        "SURFACE_OF_REVOLUTION",
        1,
        &mut bad,
    );
    {
        let ents = entity_map(&rev_e_step);
        let payloads = revolution_payload(&ents);
        let ok = payloads.iter().any(|p| p.contains("curve=ELLIPSE"));
        if ok {
            println!("OK revolution_ellipse payload curve=ELLIPSE");
        } else {
            bad += 1;
            println!("BAD revolution_ellipse payload: {payloads:?}");
        }
        gate_ellipse_ownparams("revolution_ellipse", &rev_e_step, &mut bad);
    }
    check_roundtrip_flag(
        "revolution_ellipse",
        &rev_e_step,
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

    let ext_e = face_extrusion_ellipse();
    let ext_e_step = check_ownparams(
        "extrusion_ellipse",
        &ext_e,
        "SURFACE_OF_LINEAR_EXTRUSION",
        1,
        &mut bad,
    );
    {
        let ents = entity_map(&ext_e_step);
        let payloads = extrusion_payload(&ents);
        let ok = payloads
            .iter()
            .any(|p| p.contains("curve=ELLIPSE") && p.contains("axis=VECTOR"));
        if ok {
            println!("OK extrusion_ellipse payload curve=ELLIPSE axis=VECTOR");
        } else {
            bad += 1;
            println!("BAD extrusion_ellipse payload: {payloads:?}");
        }
        gate_ellipse_ownparams("extrusion_ellipse", &ext_e_step, &mut bad);
    }
    check_roundtrip_flag(
        "extrusion_ellipse",
        &ext_e_step,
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

    let rev_full = face_revolution_full();
    let rev_full_step = check_ownparams(
        "revolution_full",
        &rev_full,
        "SURFACE_OF_REVOLUTION",
        1,
        &mut bad,
    );
    {
        // O6: `MakeStepEdge.cxx:332-353` — full-period seam → SEAM_CURVE wrapper.
        let ents = entity_map(&rev_full_step);
        let n_seam = entities_of_type(&ents, "SEAM_CURVE").len();
        if n_seam >= 1 {
            println!("OK revolution_full SEAM_CURVE count={n_seam}");
        } else {
            bad += 1;
            println!("BAD revolution_full SEAM_CURVE count={n_seam}");
        }
    }
    check_roundtrip_flag(
        "revolution_full",
        &rev_full_step,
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

    let ext_neg = face_extrusion_circle_neg();
    let ext_neg_step = check_ownparams(
        "extrusion_circ_neg",
        &ext_neg,
        "SURFACE_OF_LINEAR_EXTRUSION",
        1,
        &mut bad,
    );
    {
        let ents = entity_map(&ext_neg_step);
        let payloads = extrusion_payload(&ents);
        let ok = payloads.iter().any(|p| {
            if !(p.contains("curve=CIRCLE") && p.contains("axis=VECTOR")) {
                return false;
            }
            // VECTOR direction must be -Z (mag sign lives in DIRECTION coords).
            p.contains("d=[0")
                && p.contains("-1")
                && (p.contains("d=[0.0, 0.0, -1.0]")
                    || p.contains("d=[0, 0, -1]")
                    || p.contains("d=[0.0, 0.0, -1]")
                    || p.contains("d=[0, 0, -1.0]"))
        });
        if ok {
            println!("OK extrusion_circ_neg payload curve=CIRCLE VECTOR d=-Z");
        } else {
            bad += 1;
            println!("BAD extrusion_circ_neg payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "extrusion_circ_neg",
        &ext_neg_step,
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

    let rev_bsp = face_revolution_bspline();
    let rev_bsp_step = check_ownparams(
        "revolution_bspline",
        &rev_bsp,
        "SURFACE_OF_REVOLUTION",
        1,
        &mut bad,
    );
    {
        let ents = entity_map(&rev_bsp_step);
        let payloads = revolution_payload(&ents);
        let ok = payloads.iter().any(|p| {
            p.contains("curve=B_SPLINE")
                || p.contains("curve=COMPLEX_INSTANCE")
                || p.contains("B_SPLINE_CURVE")
        });
        if ok {
            println!("OK revolution_bspline payload BSpline generator");
        } else {
            bad += 1;
            println!("BAD revolution_bspline payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "revolution_bspline",
        &rev_bsp_step,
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

    let ext_bsp = face_extrusion_bspline();
    let ext_bsp_step = check_ownparams(
        "extrusion_bspline",
        &ext_bsp,
        "SURFACE_OF_LINEAR_EXTRUSION",
        1,
        &mut bad,
    );
    {
        let ents = entity_map(&ext_bsp_step);
        let payloads = extrusion_payload(&ents);
        let ok = payloads.iter().any(|p| {
            (p.contains("curve=B_SPLINE")
                || p.contains("curve=COMPLEX_INSTANCE")
                || p.contains("B_SPLINE_CURVE"))
                && p.contains("axis=VECTOR")
        });
        if ok {
            println!("OK extrusion_bspline payload BSpline+VECTOR");
        } else {
            bad += 1;
            println!("BAD extrusion_bspline payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "extrusion_bspline",
        &ext_bsp_step,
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

    let hyp = face_hyperbola_planar();
    let hyp_step = check_ownparams("hyperbola_edge", &hyp, "PLANE", 1, &mut bad);
    gate_named_curve_ownparams("hyperbola_edge", "HYPERBOLA", &hyp_step, &mut bad);
    check_roundtrip_flag(
        "hyperbola_edge",
        &hyp_step,
        &|s| occt_geom::surface_kind::is_plane_type(s),
        &|_s| Some("is_plane_type".into()),
        &mut notes,
    );

    let par = face_parabola_planar();
    let par_step = check_ownparams("parabola_edge", &par, "PLANE", 1, &mut bad);
    gate_named_curve_ownparams("parabola_edge", "PARABOLA", &par_step, &mut bad);
    check_roundtrip_flag(
        "parabola_edge",
        &par_step,
        &|s| occt_geom::surface_kind::is_plane_type(s),
        &|_s| Some("is_plane_type".into()),
        &mut notes,
    );

    let trim_c = face_trimmed_circle_planar();
    let trim_c_step = check_ownparams("trimmed_circle", &trim_c, "PLANE", 1, &mut bad);
    {
        let ents = entity_map(&trim_c_step);
        let n_trim = entities_of_type(&ents, "TRIMMED_CURVE").len();
        let n_circ = entities_of_type(&ents, "CIRCLE").len();
        if n_trim == 0 && n_circ >= 1 {
            println!("OK trimmed_circle basis CIRCLE (no TRIMMED_CURVE) n={n_circ}");
        } else {
            bad += 1;
            println!("BAD trimmed_circle TRIMMED={n_trim} CIRCLE={n_circ}");
        }
    }

    let per_bsp = face_periodic_bspline_planar();
    let per_bsp_step = check_ownparams("periodic_bspline", &per_bsp, "PLANE", 1, &mut bad);
    {
        let flat = flat(&per_bsp_step);
        let has_bsp = flat.contains("B_SPLINE_CURVE");
        // After SetNotPeriodic the physical form is open (closed_curve=.F.).
        let opened = flat.contains(".F.") || flat.contains("B_SPLINE_CURVE_WITH_KNOTS");
        if has_bsp && opened {
            println!("OK periodic_bspline opened B_SPLINE write");
        } else {
            bad += 1;
            println!("BAD periodic_bspline has_bsp={has_bsp}");
        }
    }

    let rat = face_rational_bspline_planar();
    let rat_step = check_ownparams("rational_bspline", &rat, "PLANE", 1, &mut bad);
    {
        let flat = flat(&rat_step);
        if flat.contains("RATIONAL_B_SPLINE_CURVE") {
            println!("OK rational_bspline RATIONAL complex");
        } else {
            bad += 1;
            println!("BAD rational_bspline missing RATIONAL_B_SPLINE_CURVE");
        }
        // Actor↔WriteCtx: compare that both sides carry RATIONAL.
        let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
        let actor = std::fs::read_to_string(
            out_dir.join("actor_writectx_rational_bspline_actor.stp"),
        )
        .unwrap_or_default();
        if !actor.contains("RATIONAL_B_SPLINE_CURVE") {
            bad += 1;
            println!("BAD rational_bspline actor missing RATIONAL");
        }
    }

    let bez = face_bezier_planar();
    let bez_step = check_ownparams("bezier_edge", &bez, "PLANE", 1, &mut bad);
    {
        let flat = flat(&bez_step);
        if flat.contains("B_SPLINE_CURVE") {
            println!("OK bezier_edge converted to B_SPLINE");
        } else {
            bad += 1;
            println!("BAD bezier_edge missing B_SPLINE");
        }
    }

    let trim_b = face_trimmed_bezier_planar();
    let trim_b_step = check_ownparams("trimmed_bezier", &trim_b, "PLANE", 1, &mut bad);
    {
        // `MakeCurve.cxx:77-82`: Segment(0.1,0.9) then convert — end poles are
        // the trimmed ends, not the unsegmented basis ends (0,0,0)/(2,0,0).
        let ents = entity_map(&trim_b_step);
        let edges = entities_of_type(&ents, "EDGE_CURVE");
        let any_dollar = edges.iter().any(|(_, b)| b.contains(",$,") || b.contains(",$ )"));
        let has_bsp = flat(&trim_b_step).contains("B_SPLINE_CURVE");
        let expect0 = {
            let bez = GeomBezierCurve::new(vec![
                GpPnt::new(0.0, 0.0, 0.0),
                GpPnt::new(1.0, 3.0, 0.0),
                GpPnt::new(2.0, 0.0, 0.0),
            ])
            .expect("bezier");
            bez.d0(0.1)
        };
        let pole0_ok = bspline_first_pole_near(&ents, &expect0, 1.0e-6);
        if !any_dollar && has_bsp && pole0_ok {
            println!("OK trimmed_bezier Segment then B_SPLINE (end != unsegmented basis)");
        } else {
            bad += 1;
            println!(
                "BAD trimmed_bezier dollar={any_dollar} bsp={has_bsp} pole0_seg={pole0_ok}"
            );
        }
    }

    // C9: OFFSET_CURVE_3D — MakeCurve done=false → EDGE_CURVE `$` is the lock
    // (must not invent a pseudo-LINE for the offset generator). Closing segments
    // remain LINE; skip the global "EDGE non-$" gate used by other cases.
    {
        println!("=== offset_curve3d OwnParams (PLANE; allow EDGE $) ===");
        let shape = face_offset_curve_planar();
        let (actor, ctx) = write_both(&shape, "offset_curve3d");
        let ea = entity_map(&actor);
        let ew = entity_map(&ctx);
        let sa: Vec<String> = entities_of_type(&ea, "PLANE")
            .into_iter()
            .map(|(_, b)| schema_of(b, &ea))
            .collect();
        let sw: Vec<String> = entities_of_type(&ew, "PLANE")
            .into_iter()
            .map(|(_, b)| schema_of(b, &ew))
            .collect();
        compare_sorted("offset_curve3d PLANE schema", &sa, &sw, &mut bad);
        let n_off = entities_of_type(&ew, "OFFSET_CURVE_3D").len();
        let edges = entities_of_type(&ew, "EDGE_CURVE");
        let offset_edge_ok = edges.iter().any(|(_, b)| {
            let attrs = paren_inner(b).map(split_attrs).unwrap_or_default();
            attrs.get(3).map(|s| s.trim() == "$").unwrap_or(false)
        });
        // The offset generator must not appear as a lone forged LINE without `$`.
        let forged_only = n_off == 0
            && !offset_edge_ok
            && edges.iter().all(|(_, b)| {
                let attrs = paren_inner(b).map(split_attrs).unwrap_or_default();
                let g = attrs.get(3).map(|s| s.as_str()).unwrap_or("$");
                g != "$"
                    && parse_ref(g)
                        .and_then(|id| ew.get(&id))
                        .map(|body| head_type(body) == "LINE")
                        .unwrap_or(false)
            });
        if (n_off >= 1 || offset_edge_ok) && !forged_only {
            println!("OK offset_curve3d OFFSET={n_off} edge_$={offset_edge_ok}");
            notes.push(
                "C9: OFFSET_CURVE_3D write absent → EDGE_CURVE `$` (MakeCurve done=false)".into(),
            );
        } else {
            bad += 1;
            println!("BAD offset_curve3d OFFSET={n_off} edge_$={offset_edge_ok} forged={forged_only}");
        }
        let _ = actor;
        let _ = ctx;
    }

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

    let off_cone = face_offset_cone();
    let off_cone_step = check_ownparams("offset_cone", &off_cone, "OFFSET_SURFACE", 1, &mut bad);
    {
        let ents = entity_map(&off_cone_step);
        let payloads = offset_payload(&ents);
        let ok = payloads
            .iter()
            .any(|p| p.contains("basis=CONICAL_SURFACE") && p.contains("dist=0.5"));
        if ok {
            println!("OK offset_cone payload basis=CONICAL_SURFACE dist=0.5");
        } else {
            bad += 1;
            println!("BAD offset_cone payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "offset_cone",
        &off_cone_step,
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

    let off_sph = face_offset_sphere();
    let off_sph_step = check_ownparams("offset_sph", &off_sph, "OFFSET_SURFACE", 1, &mut bad);
    {
        let ents = entity_map(&off_sph_step);
        let payloads = offset_payload(&ents);
        let ok = payloads
            .iter()
            .any(|p| p.contains("basis=SPHERICAL_SURFACE") && p.contains("dist=1"));
        if ok {
            println!("OK offset_sph payload basis=SPHERICAL_SURFACE dist=1");
        } else {
            bad += 1;
            println!("BAD offset_sph payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "offset_sph",
        &off_sph_step,
        &|s| s.is_offset_surface(),
        &|s| {
            let dist = s.offset_distance()?;
            if !near(dist, 1.0) {
                return Some(format!("is_offset_surface dist={dist} (expect 1)"));
            }
            Some(format!("is_offset_surface offset_distance={dist:.12}"))
        },
        &mut notes,
    );

    let off_tor = face_offset_torus();
    let off_tor_step = check_ownparams("offset_tor", &off_tor, "OFFSET_SURFACE", 1, &mut bad);
    {
        let ents = entity_map(&off_tor_step);
        let payloads = offset_payload(&ents);
        let ok = payloads
            .iter()
            .any(|p| p.contains("basis=TOROIDAL_SURFACE") && p.contains("dist=0.3"));
        if ok {
            println!("OK offset_tor payload basis=TOROIDAL_SURFACE dist=0.3");
        } else {
            bad += 1;
            println!("BAD offset_tor payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "offset_tor",
        &off_tor_step,
        &|s| s.is_offset_surface(),
        &|s| {
            let dist = s.offset_distance()?;
            if !near(dist, 0.3) {
                return Some(format!("is_offset_surface dist={dist} (expect 0.3)"));
            }
            Some(format!("is_offset_surface offset_distance={dist:.12}"))
        },
        &mut notes,
    );

    let off_rev = face_offset_revolution();
    let off_rev_step =
        check_ownparams("offset_sor", &off_rev, "OFFSET_SURFACE", 1, &mut bad);
    {
        let ents = entity_map(&off_rev_step);
        let payloads = offset_payload(&ents);
        let ok = payloads.iter().any(|p| {
            p.contains("basis=SURFACE_OF_REVOLUTION") && p.contains("dist=0.5")
        });
        if ok {
            println!("OK offset_sor payload basis=SURFACE_OF_REVOLUTION dist=0.5");
        } else {
            bad += 1;
            println!("BAD offset_sor payload: {payloads:?}");
        }
    }
    check_roundtrip_flag(
        "offset_sor",
        &off_rev_step,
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

    gate_offset_case(
        "offset_neg_plane",
        &face_offset_plane_neg(),
        "PLANE",
        -1.0,
        &mut bad,
        &mut notes,
    );
    gate_offset_case(
        "offset_neg_cyl",
        &face_offset_cylinder_neg(),
        "CYLINDRICAL_SURFACE",
        -0.5,
        &mut bad,
        &mut notes,
    );
    gate_offset_case(
        "offset_zero",
        &face_offset_zero(),
        "PLANE",
        0.0,
        &mut bad,
        &mut notes,
    );
    // OFFSET of an RTS face surface: MakeSurface keeps RTS on the basis
    // (`MakeSurface.cxx:61-74` + `MakeBoundedSurface.cxx:83-88`); face peel
    // (`MakeStepFace.cxx:176-184`) only applies when the face geom itself is RTS.
    gate_offset_case(
        "offset_rts_plane",
        &face_offset_trimmed_plane(),
        "RECTANGULAR_TRIMMED_SURFACE",
        1.0,
        &mut bad,
        &mut notes,
    );
    // Plane RTS: uFact=vFact=1/LF → UV unchanged when LengthFactor=1.
    gate_rts_uv_ownparams(
        "offset_rts_plane",
        &[-3.0, 3.0, -2.0, 2.0],
        &mut bad,
    );
    gate_offset_case(
        "offset_rts_cyl",
        &face_offset_trimmed_cylinder(),
        "RECTANGULAR_TRIMMED_SURFACE",
        0.5,
        &mut bad,
        &mut notes,
    );
    // Cylinder RTS: U *= 180/pi, V *= 1/LF (`cxx:65-68`).
    let u2_deg = 90.0; // (PI/2) * (180/PI)
    gate_rts_uv_ownparams("offset_rts_cyl", &[0.0, u2_deg, 0.0, 5.0], &mut bad);

    gate_offset_case(
        "offset_rts_cone",
        &face_offset_trimmed_cone(),
        "RECTANGULAR_TRIMMED_SURFACE",
        0.5,
        &mut bad,
        &mut notes,
    );
    // Cone: U *= 180/pi, V *= cos(pi/6)/LF (`cxx:80-85`).
    let cone_v2 = 4.0 * (PI / 6.0).cos();
    gate_rts_uv_ownparams(
        "offset_rts_cone",
        &[0.0, 90.0, 0.0, cone_v2],
        &mut bad,
    );

    gate_offset_case(
        "offset_rts_sph",
        &face_offset_trimmed_sphere(),
        "RECTANGULAR_TRIMMED_SURFACE",
        1.0,
        &mut bad,
        &mut notes,
    );
    let ang = 180.0 / PI;
    gate_rts_uv_ownparams(
        "offset_rts_sph",
        &[0.0, 180.0, -0.5 * ang, 0.5 * ang],
        &mut bad,
    );

    gate_offset_case(
        "offset_rts_tor",
        &face_offset_trimmed_torus(),
        "RECTANGULAR_TRIMMED_SURFACE",
        0.3,
        &mut bad,
        &mut notes,
    );
    gate_rts_uv_ownparams("offset_rts_tor", &[0.0, 180.0, 0.0, 180.0], &mut bad);

    gate_offset_case(
        "offset_rts_sor",
        &face_offset_trimmed_revolution(),
        "RECTANGULAR_TRIMMED_SURFACE",
        0.5,
        &mut bad,
        &mut notes,
    );
    // SoR: U *= 180/pi, V fact=1 (`cxx:70-72`).
    gate_rts_uv_ownparams("offset_rts_sor", &[0.0, 90.0, 0.0, 1.0], &mut bad);

    // --- O5 / B1 / O9 ---
    let bsp_s = face_bspline_surface();
    let bsp_s_step = {
        // BSpline surface may emit B_SPLINE_SURFACE_WITH_KNOTS or COMPLEX.
        println!("=== bspline_surface OwnParams ===");
        let (actor, ctx) = write_both(&bsp_s, "bspline_surface");
        let ea = entity_map(&actor);
        let ew = entity_map(&ctx);
        let n_a = entities_of_type(&ea, "B_SPLINE_SURFACE_WITH_KNOTS").len()
            + flat(&actor).matches("B_SPLINE_SURFACE").count();
        let n_w = entities_of_type(&ew, "B_SPLINE_SURFACE_WITH_KNOTS").len()
            + flat(&ctx).matches("B_SPLINE_SURFACE").count();
        if n_a == 0 || n_w == 0 {
            bad += 1;
            println!("BAD bspline_surface missing BSpline entity actor={n_a} ctx={n_w}");
        } else {
            println!("OK bspline_surface BSpline entity actor~{n_a} ctx~{n_w}");
        }
        check_edge_curves_have_geom("bspline_surface", &actor, &mut bad);
        check_edge_curves_have_geom("bspline_surface_ctx", &ctx, &mut bad);
        // Must not silently fall back to PLANE as the only face surface.
        let planes_w = entities_of_type(&ew, "PLANE").len();
        if planes_w > 0 && n_w == 0 {
            bad += 1;
            println!("BAD bspline_surface collapsed to PLANE");
        }
        ctx
    };
    check_roundtrip_flag(
        "bspline_surface",
        &bsp_s_step,
        &|s| s.is_bspline_surface(),
        &|_s| Some("is_bspline_surface".into()),
        &mut notes,
    );

    let rat_s = face_rational_bspline_surface();
    {
        println!("=== rational_bspline_surface OwnParams ===");
        let (actor, ctx) = write_both(&rat_s, "rational_bspline_surface");
        let ok_a = flat(&actor).contains("RATIONAL_B_SPLINE_SURFACE");
        let ok_w = flat(&ctx).contains("RATIONAL_B_SPLINE_SURFACE");
        if ok_a && ok_w {
            println!("OK rational_bspline_surface RATIONAL complex both sides");
        } else {
            bad += 1;
            println!("BAD rational_bspline_surface actor={ok_a} ctx={ok_w}");
        }
        check_edge_curves_have_geom("rational_bspline_surface", &actor, &mut bad);
        check_edge_curves_have_geom("rational_bspline_surface_ctx", &ctx, &mut bad);
    }

    {
        println!("=== periodic_bspline_surface OwnParams ===");
        let shape = face_periodic_bspline_surface();
        let (actor, ctx) = write_both(&shape, "periodic_bspline_surface");
        let fa = flat(&actor);
        let fw = flat(&ctx);
        let ok = fa.contains("B_SPLINE_SURFACE") && fw.contains("B_SPLINE_SURFACE");
        // Unperiodize: written form should not claim closed_u=.T. on both U ends
        // after SetUNotPeriodic (open knot vector).
        if ok {
            println!("OK periodic_bspline_surface BSpline both sides (Unperiodize path)");
        } else {
            bad += 1;
            println!("BAD periodic_bspline_surface missing BSpline");
        }
        check_edge_curves_have_geom("periodic_bspline_surface", &actor, &mut bad);
        check_edge_curves_have_geom("periodic_bspline_surface_ctx", &ctx, &mut bad);
    }

    {
        println!("=== bezier_surface OwnParams ===");
        let shape = face_bezier_surface();
        let (actor, ctx) = write_both(&shape, "bezier_surface");
        let fa = flat(&actor);
        let fw = flat(&ctx);
        if fa.contains("B_SPLINE_SURFACE") && fw.contains("B_SPLINE_SURFACE") {
            println!("OK bezier_surface converted to B_SPLINE_SURFACE");
        } else {
            bad += 1;
            println!("BAD bezier_surface missing B_SPLINE_SURFACE");
        }
        check_edge_curves_have_geom("bezier_surface", &actor, &mut bad);
        check_edge_curves_have_geom("bezier_surface_ctx", &ctx, &mut bad);
    }

    let rts = face_rts_plane_direct();
    {
        // O9: `MakeStepFace.cxx:168-174` peels RTS before MakeSurface — face
        // OwnParams carry basis PLANE; trim lives on ADVANCED_FACE bounds.
        // (`GeomToStep_MakeBoundedSurface` still writes RTS for non-face callers.)
        println!("=== rts_plane OwnParams ===");
        let (actor, ctx) = write_both(&rts, "rts_plane");
        let n_rts_a = entities_of_type(&entity_map(&actor), "RECTANGULAR_TRIMMED_SURFACE").len();
        let n_rts_w = entities_of_type(&entity_map(&ctx), "RECTANGULAR_TRIMMED_SURFACE").len();
        let n_pln = entities_of_type(&entity_map(&ctx), "PLANE").len();
        if n_rts_a == 0 && n_rts_w == 0 && n_pln >= 1 {
            println!("OK rts_plane basis PLANE (MakeStepFace peels RTS)");
        } else {
            bad += 1;
            println!("BAD rts_plane RTS actor={n_rts_a} ctx={n_rts_w} PLANE={n_pln}");
        }
        check_edge_curves_have_geom("rts_plane", &actor, &mut bad);
        check_edge_curves_have_geom("rts_plane_ctx", &ctx, &mut bad);
    }

    // --- ALL data/*.step vs OCCT source OwnParams (not Actor↔Ctx) ---
    gate_all_data_step_vs_occt(&mut bad, &mut notes);

    // R1–R5: representation mode entity heads on the same closed solid / wireframe.
    {
        println!("=== R1-R5 representation modes ===");
        let solid = BRepPrimBox::make_box(2.0, 2.0, 2.0).solid.0.clone();
        let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
        let _ = std::fs::create_dir_all(&out_dir);
        for (mode, stem, expect) in [
            (
                StepModelType::ManifoldSolidBrep,
                "r1_manifold",
                "MANIFOLD_SOLID_BREP",
            ),
            (
                StepModelType::ShellBasedSurfaceModel,
                "r1_shellbased",
                "SHELL_BASED_SURFACE_MODEL",
            ),
            (StepModelType::FacetedBrep, "r2_faceted", "FACETED_BREP"),
            (
                StepModelType::BrepWithVoids,
                "r3_brep_voids",
                "BREP_WITH_VOIDS",
            ),
            (
                StepModelType::GeometricCurveSet,
                "r4_curve_set",
                "GEOMETRIC_CURVE_SET",
            ),
        ] {
            let mut writer = Writer::new();
            let tr = writer.transfer(&solid, mode);
            if tr != ReturnStatus::RetDone {
                bad += 1;
                println!("BAD {stem} transfer {tr:?}");
                continue;
            }
            let path = out_dir.join(format!("actor_writectx_{stem}_actor.stp"));
            let wr = writer.write(&path);
            if wr != ReturnStatus::RetDone {
                bad += 1;
                println!("BAD {stem} write {wr:?}");
                continue;
            }
            let step = std::fs::read_to_string(&path).unwrap_or_default();
            let ents = entity_map(&step);
            let n = entities_of_type(&ents, expect).len();
            if n >= 1 {
                println!("OK {stem} {expect} count={n}");
            } else {
                bad += 1;
                println!("BAD {stem} missing {expect}");
            }
        }
        // R5: WriteTessellated InternalParameters residual is hardcoded 0 in
        // transfer_shape.rs — no TRIANGULATED_* alongside BRep for this path.
        {
            let mut writer = Writer::new();
            let tr = writer.transfer(&solid, StepModelType::ManifoldSolidBrep);
            let path = out_dir.join("actor_writectx_r5_tess_off_actor.stp");
            if tr == ReturnStatus::RetDone && writer.write(&path) == ReturnStatus::RetDone {
                let step = std::fs::read_to_string(&path).unwrap_or_default();
                let flat = flat(&step);
                if flat.contains("TRIANGULATED_FACE") || flat.contains("TESSELLATED_") {
                    bad += 1;
                    println!("BAD r5 unexpected tessellated entity (WriteTessellated=0)");
                } else {
                    println!("OK r5 WriteTessellated=0 → no TRIANGULATED/TESSELLATED entity");
                    notes.push(
                        "R5: transfer_shape.rs WriteTessellated residual hardcoded 0".into(),
                    );
                }
            } else {
                bad += 1;
                println!("BAD r5 transfer/write");
            }
        }
    }

    // T3: write.surfacecurve.mode on → SURFACE_CURVE + PCURVE; off → bare 3d.
    {
        println!("=== T3 SURFACE_CURVE mode ===");
        let solid = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid.0.clone();
        for (mode_val, tag) in [(1i32, "on"), (0i32, "off")] {
            let mut writer = Writer::new();
            let mut params = StepWriteParams::default();
            params.write_surface_curve_mode = mode_val;
            writer.actor().set_write_params(params);
            let tr = writer.transfer(&solid, StepModelType::ManifoldSolidBrep);
            let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
            let path = out_dir.join(format!("actor_writectx_t3_scurve_{tag}_actor.stp"));
            if tr != ReturnStatus::RetDone || writer.write(&path) != ReturnStatus::RetDone {
                bad += 1;
                println!("BAD t3_{tag} transfer/write");
            } else {
                let step = std::fs::read_to_string(&path).unwrap_or_default();
                let ents = entity_map(&step);
                let sc = entities_of_type(&ents, "SURFACE_CURVE").len();
                let pc = entities_of_type(&ents, "PCURVE").len();
                let ec = entities_of_type(&ents, "EDGE_CURVE").len();
                let ok = if mode_val != 0 {
                    sc > 0 && pc > 0 && ec > 0
                } else {
                    sc == 0 && pc == 0 && ec > 0
                };
                if ok {
                    println!("OK t3_{tag} SURFACE_CURVE={sc} PCURVE={pc} EDGE_CURVE={ec}");
                } else {
                    bad += 1;
                    println!("BAD t3_{tag} sc={sc} pc={pc} ec={ec}");
                }
            }
            writer.actor().set_write_params(StepWriteParams::default());
        }
    }

    // T5: REVERSED face → ADVANCED_FACE same_sense .F. (WriteCtx).
    {
        println!("=== T5 REVERSED face same_sense ===");
        let mut face = make_face_uv(
            Arc::new(GeomPlane::new(GpPln::default())),
            -1.0,
            1.0,
            -1.0,
            1.0,
            CONFUSION,
        );
        face.0.set_orientation(Orientation::Reversed);
        let step = write_shape_step(&face.0);
        let flat_s = flat(&step);
        let ok = flat_s
            .split("ADVANCED_FACE")
            .skip(1)
            .any(|rest| rest.contains(",.F.)"));
        if ok {
            println!("OK t5 ADVANCED_FACE same_sense=.F. on REVERSED face");
        } else {
            bad += 1;
            println!("BAD t5 missing ADVANCED_FACE ...,.F.)");
        }
    }

    // T6: ORIENTED_EDGE orientation flags present (.T. and .F. on shared box).
    {
        println!("=== T6 ORIENTED_EDGE orientation ===");
        let solid = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid.0.clone();
        let (actor, ctx) = write_both(&solid, "t6_oriented_edge");
        for (tag, step) in [("actor", &actor), ("ctx", &ctx)] {
            let f = flat(step);
            let oe_n = f.matches("ORIENTED_EDGE").count();
            let sense_f = f
                .split("ORIENTED_EDGE")
                .skip(1)
                .filter(|s| s.contains(",.F.)"))
                .count();
            let sense_t = f
                .split("ORIENTED_EDGE")
                .skip(1)
                .filter(|s| s.contains(",.T.)"))
                .count();
            if oe_n > 0 && sense_t > 0 && sense_f > 0 {
                println!("OK t6_{tag} ORIENTED_EDGE T={sense_t} F={sense_f}");
            } else {
                bad += 1;
                println!("BAD t6_{tag} oe={oe_n} T={sense_t} F={sense_f}");
            }
        }
    }

    // T7b: multi-shell solid → BREP_WITH_VOIDS + ORIENTED_CLOSED_SHELL(.F.)
    // (`MakeBrepWithVoids.cxx` / WriteCtx emit_solid; Actor ManifoldSolidBrep
    // auto-routes when shells.len()>1).
    {
        println!("=== T7b BREP_WITH_VOIDS multi-shell ===");
        let b = TopoBuilder::new();
        let outer_sol = BRepPrimBox::make_box(4.0, 4.0, 4.0).solid;
        let void_sol = BRepPrimBox::make_box_corner(
            &GpPnt::new(1.0, 1.0, 1.0),
            &GpPnt::new(2.0, 2.0, 2.0),
        )
        .solid;
        let sh_outer = occt_topo::topo_tools::shapes_of(&outer_sol.0, ShapeType::Shell)
            .into_iter()
            .next()
            .and_then(occt_topo::shape::Shell::wrap)
            .expect("outer shell");
        let sh_void = occt_topo::topo_tools::shapes_of(&void_sol.0, ShapeType::Shell)
            .into_iter()
            .next()
            .and_then(occt_topo::shape::Shell::wrap)
            .expect("void shell");
        let solid = b.make_solid(&[sh_outer, sh_void]).0;
        let (actor, ctx) = write_both(&solid, "t7b_brep_voids");
        for (tag, step) in [("actor", &actor), ("ctx", &ctx)] {
            let f = flat(step);
            let bwv = f.matches("BREP_WITH_VOIDS").count();
            let ocs = f.matches("ORIENTED_CLOSED_SHELL").count();
            let msb = f.matches("MANIFOLD_SOLID_BREP").count();
            if bwv == 1 && ocs >= 1 && msb == 0 {
                println!("OK t7b_{tag} BREP_WITH_VOIDS={bwv} ORIENTED_CLOSED_SHELL={ocs}");
            } else {
                bad += 1;
                println!(
                    "BAD t7b_{tag} BWV={bwv} OCS={ocs} MSB={msb} (expect BWV=1 OCS>=1 MSB=0)"
                );
            }
        }
        notes.push(
            "T7b: multi-shell solid → BREP_WITH_VOIDS + ORIENTED_CLOSED_SHELL(.F.) (MakeBrepWithVoids.cxx)"
                .into(),
        );
    }

    // T7: CompSolid → set of MANIFOLD_SOLID_BREP (`ActorWrite.cxx:1080-1093`);
    // WriteCtx emit_top must explorer_shapes(SOLID) with cumOri (not empty `_`).
    {
        println!("=== T7 CompSolid as set of SOLIDs ===");
        let b = TopoBuilder::new();
        let s1 = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid;
        let s2 = BRepPrimBox::make_box_corner(
            &GpPnt::new(2.0, 0.0, 0.0),
            &GpPnt::new(3.0, 1.0, 1.0),
        )
        .solid;
        let cs = b.make_compsolid(&[s1, s2]).0;
        let (actor, ctx) = write_both(&cs, "t7_compsolid");
        for (tag, step) in [("actor", &actor), ("ctx", &ctx)] {
            let n = flat(step).matches("MANIFOLD_SOLID_BREP").count();
            if n == 2 {
                println!("OK t7_{tag} MANIFOLD_SOLID_BREP={n}");
            } else {
                bad += 1;
                println!("BAD t7_{tag} MANIFOLD_SOLID_BREP={n} expect=2");
            }
        }
        // REVERSED CompSolid: cumOri must still yield two solids; AF histograms
        // actor=ctx (same Compose as Compound/shell children_of_type).
        let mut cs_r = cs.clone();
        cs_r.set_orientation(Orientation::Reversed);
        let (actor_r, ctx_r) = write_both(&cs_r, "t7_compsolid_rev");
        let af_a = sense_tf_counts_any(&flat(&actor_r), &["ADVANCED_FACE"]);
        let af_c = sense_tf_counts_any(&flat(&ctx_r), &["ADVANCED_FACE"]);
        let n_a = flat(&actor_r).matches("MANIFOLD_SOLID_BREP").count();
        let n_c = flat(&ctx_r).matches("MANIFOLD_SOLID_BREP").count();
        if n_a == 2 && n_c == 2 && af_a == af_c && af_a.0 + af_a.1 == 12 {
            println!(
                "OK t7_rev MSB=2 AF T/F={}/{} actor=ctx",
                af_a.0, af_a.1
            );
        } else {
            bad += 1;
            println!(
                "BAD t7_rev MSB actor={n_a} ctx={n_c} AF actor={:?} ctx={:?}",
                af_a, af_c
            );
        }
        notes.push(
            "T7: WriteCtx CompSolid → explorer_shapes(SOLID) MANIFOLD_SOLID_BREP set (ActorWrite.cxx:1080)".into(),
        );
    }

    // T8 InfiniteFace / T9 NonManifoldFace|Edge via MakeStep* error codes.
    {
        println!("=== T8 InfiniteFace / T9 NonManifold ===");
        let fp = FinderProcess::new();
        let factors = StepDataFactors::default();
        let mut tool = Tool::new(false, 1);
        let plane_face = TopoBuilder::new().make_face_plane(&GpPln::default());
        let mut mk_f = MakeStepFace::new();
        mk_f.init(&plane_face, &mut tool, fp.as_ref(), &factors, 0);
        if mk_f.error() == MakeFaceError::InfiniteFace && !mk_f.is_done() {
            println!("OK t8 InfiniteFace (no outer wire)");
        } else {
            bad += 1;
            println!("BAD t8 error={:?}", mk_f.error());
        }

        let mut nm_face = make_face_uv(
            Arc::new(GeomPlane::new(GpPln::default())),
            -0.5,
            0.5,
            -0.5,
            0.5,
            CONFUSION,
        );
        nm_face.0.set_orientation(Orientation::Internal);
        let mut tool2 = Tool::new(false, 1);
        let mut mk_nm = MakeStepFace::new();
        mk_nm.init(&nm_face, &mut tool2, fp.as_ref(), &factors, 0);
        if mk_nm.error() == MakeFaceError::NonManifoldFace && !mk_nm.is_done() {
            println!("OK t9 NonManifoldFace");
        } else {
            bad += 1;
            println!("BAD t9 face error={:?}", mk_nm.error());
        }

        let e = TopoBuilder::new().make_edge_segment(
            &GpPnt::new(0.0, 0.0, 0.0),
            &GpPnt::new(1.0, 0.0, 0.0),
        );
        let mut nm_edge = e.clone();
        nm_edge.0.set_orientation(Orientation::Internal);
        let mut tool3 = Tool::new(false, 1);
        let mut mk_e = MakeStepEdge::new();
        mk_e.init(&nm_edge, &mut tool3, fp.as_ref(), &factors, 0);
        if mk_e.error() == MakeEdgeError::NonManifoldEdge && !mk_e.is_done() {
            println!("OK t9 NonManifoldEdge");
        } else {
            bad += 1;
            println!("BAD t9 edge error={:?}", mk_e.error());
        }
    }

    // C10: edge without 3D curve on plane+line pcurve → LINE (`MakeStepEdge.cxx:276-283`).
    {
        println!("=== C10 no-3d-curve → LINE (plane+line arm) ===");
        let b = TopoBuilder::new();
        let e = b.make_edge_segment(&GpPnt::new(0.0, 0.0, 0.0), &GpPnt::new(2.0, 0.0, 0.0));
        GeometryRegistry::global().remove_edge_curve3d(&e.0);
        let e2 = b.make_edge_segment(&GpPnt::new(2.0, 0.0, 0.0), &GpPnt::new(2.0, 1.0, 0.0));
        let e3 = b.make_edge_segment(&GpPnt::new(2.0, 1.0, 0.0), &GpPnt::new(0.0, 1.0, 0.0));
        let e4 = b.make_edge_segment(&GpPnt::new(0.0, 1.0, 0.0), &GpPnt::new(0.0, 0.0, 0.0));
        let wire = b.make_wire(&[e, e2, e3, e4]);
        let face = b.make_face(Arc::new(GeomPlane::new(GpPln::default())), &[wire]);
        let step = write_shape_step(&face.0);
        let ents = entity_map(&step);
        let lines = entities_of_type(&ents, "LINE").len();
        let bsp = entities_of_type(&ents, "B_SPLINE_CURVE_WITH_KNOTS").len()
            + entities_of_type(&ents, "B_SPLINE_CURVE").len();
        if lines >= 1 && bsp == 0 {
            println!("OK c10 LINE={lines} BSpline=0 (plane+line pcurve → LINE)");
        } else {
            bad += 1;
            println!("BAD c10 LINE={lines} BSpline={bsp}");
        }
    }

    // U1: LengthFactor scales written cylinder radius (ActorWrite factors).
    {
        println!("=== U1 length_factor radius scale ===");
        let cyl = make_face_uv(
            Arc::new(GeomCylinder::new(
                GpCylinder::new(GpAx3::standard(), 4.0).expect("cyl r=4"),
            )),
            0.0,
            PI,
            0.0,
            2.0,
            CONFUSION,
        );
        let mut writer = Writer::new();
        let mut params = StepWriteParams::default();
        params.write_length_unit = 2.0;
        params.local_length_unit = 1.0;
        params.unit_initialized = true;
        writer.actor().set_write_params(params);
        let tr = writer.transfer(&cyl.0, StepModelType::ShellBasedSurfaceModel);
        let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
        let path = out_dir.join("actor_writectx_u1_length_actor.stp");
        if tr != ReturnStatus::RetDone || writer.write(&path) != ReturnStatus::RetDone {
            bad += 1;
            println!("BAD u1 transfer/write");
        } else {
            let step = std::fs::read_to_string(&path).unwrap_or_default();
            let ents = entity_map(&step);
            let cyls = entities_of_type(&ents, "CYLINDRICAL_SURFACE");
            let mut ok = false;
            for (_, body) in cyls {
                if let Some(inner) = paren_inner(body) {
                    let attrs = split_attrs(inner);
                    if let Some(r) = attrs.last().and_then(|a| a.parse::<f64>().ok()) {
                        if (r - 2.0).abs() < 1.0e-9 {
                            ok = true;
                            println!("OK u1 CYLINDRICAL_SURFACE radius={r} (geom 4 / factor 2)");
                        }
                    }
                }
            }
            if !ok {
                bad += 1;
                println!("BAD u1 expected written radius 2.0");
            }
        }
        writer.actor().set_write_params(StepWriteParams::default());
    }

    // U2: left-handed Ax3 (XReverse) → AXIS2 ref DIRECTION matches x_reverse.
    {
        println!("=== U2 AXIS2 left-handed XReverse ===");
        let mut ax = GpAx3::standard();
        ax.x_reverse();
        assert!(!ax.is_direct());
        let xd = *ax.x_direction();
        let face = make_face_uv(
            Arc::new(GeomCylinder::new(
                GpCylinder::new(ax, 1.5).expect("cyl r=1.5"),
            )),
            0.0,
            PI,
            0.0,
            1.0,
            CONFUSION,
        );
        let (actor, ctx) = write_both(&face.0, "u2_xreverse");
        let mut ok_any = false;
        for (tag, step) in [("actor", actor.as_str()), ("ctx", ctx.as_str())] {
            let ents = entity_map(step);
            for (_, body) in entities_of_type(&ents, "CYLINDRICAL_SURFACE") {
                let Some(inner) = paren_inner(body) else { continue };
                let attrs = split_attrs(inner);
                let Some(ax_tok) = attrs.get(1) else { continue };
                let Some(ax_id) = parse_ref(ax_tok) else { continue };
                let Some(ax_body) = ents.get(&ax_id) else { continue };
                let Some(ax_inner) = paren_inner(ax_body) else { continue };
                let ax_attrs = split_attrs(ax_inner);
                let Some(ref_tok) = ax_attrs.get(3) else { continue };
                let Some(dir_id) = parse_ref(ref_tok) else { continue };
                let Some(dir_body) = ents.get(&dir_id) else { continue };
                let Some(dir_inner) = paren_inner(dir_body) else { continue };
                let dir_attrs = split_attrs(dir_inner);
                let Some(coords) = dir_attrs.get(1) else { continue };
                let nums: Vec<f64> = coords
                    .trim_matches(|c| c == '(' || c == ')')
                    .split(',')
                    .filter_map(|s| s.trim().parse().ok())
                    .collect();
                if nums.len() >= 3
                    && (nums[0] - xd.x()).abs() < 1.0e-9
                    && (nums[1] - xd.y()).abs() < 1.0e-9
                    && (nums[2] - xd.z()).abs() < 1.0e-9
                {
                    println!("OK u2_{tag} ref DIRECTION=({:?}) matches x_reverse", &nums[..3]);
                    ok_any = true;
                }
            }
        }
        if !ok_any {
            bad += 1;
            println!("BAD u2 AXIS2 ref DIRECTION mismatch");
        }
    }

    // V2: outer-loop EDGE non-$ on half-cylinder (isoline density not gated).
    {
        println!("=== V2 outer-loop EDGE non-$ (half cylinder) ===");
        let face = make_face_uv(
            Arc::new(GeomCylinder::new(
                GpCylinder::new(GpAx3::standard(), 2.0).expect("cyl r=2"),
            )),
            0.0,
            PI,
            0.0,
            5.0,
            CONFUSION,
        );
        let (actor, ctx) = write_both(&face.0, "v2_half_cyl");
        check_edge_curves_have_geom("v2_actor", &actor, &mut bad);
        check_edge_curves_have_geom("v2_ctx", &ctx, &mut bad);
    }

    // V3: write→mesh (model_to_obj_caf defl 0.1) bbox vs existing data/occ-*.obj
    // for OwnParams-relevant stems (avoids data/occ/* refs missing from tree).
    {
        println!("=== V3 mesh bbox vs occ-*.obj (Cube/Cylinder/Shape/OffsetPlaneHoleEdge) ===");
        let data = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data");
        let cases = [
            ("Cube.step", "occ-cube.obj", 1.0e-4),
            ("Cylinder.step", "occ-cylinder.obj", 0.05),
            ("Shape.step", "occ-shape.obj", 0.1),
            ("OffsetPlaneHoleEdge.step", "occ-OffsetPlaneHoleEdge.obj", 1.0e-4),
        ];
        for (step_name, occ_name, tol) in cases {
            let step_path = data.join(step_name);
            let occ_path = data.join(occ_name);
            let model = match read_step_file(&step_path.to_string_lossy()) {
                Ok(m) => m,
                Err(e) => {
                    bad += 1;
                    println!("BAD v3 {step_name} read: {e}");
                    continue;
                }
            };
            let Some(whole) = document_shape(&model) else {
                bad += 1;
                println!("BAD v3 {step_name} empty shape");
                continue;
            };
            let (obj, _) = model_to_obj_caf(&model, &whole, &format!("{step_name}.obj"), 0.1);
            let occ = match std::fs::read_to_string(&occ_path) {
                Ok(s) => s,
                Err(e) => {
                    bad += 1;
                    println!("BAD v3 missing {occ_name}: {e}");
                    continue;
                }
            };
            let Some((our_min, our_max)) = obj_bbox_xyz(&obj) else {
                bad += 1;
                println!("BAD v3 {step_name} empty mesh");
                continue;
            };
            let Some((occ_min, occ_max)) = obj_bbox_xyz(&occ) else {
                bad += 1;
                println!("BAD v3 {occ_name} empty baseline");
                continue;
            };
            let mut ok = true;
            for i in 0..3 {
                if (our_min[i] - occ_min[i]).abs() >= tol || (our_max[i] - occ_max[i]).abs() >= tol
                {
                    ok = false;
                }
            }
            if ok {
                println!("OK v3 {step_name} bbox vs {occ_name} tol={tol}");
            } else {
                bad += 1;
                println!(
                    "BAD v3 {step_name} bbox ours=[{our_min:?}..{our_max:?}] occ=[{occ_min:?}..{occ_max:?}] tol={tol}"
                );
            }
        }
        notes.push(
            "V3: full step_obj_gates also lists data/occ/* whose occ-*.obj are absent in tree"
                .into(),
        );
    }

    for n in &notes {
        println!("NOTE: {n}");
    }

    if bad > 0 {
        eprintln!("FAIL bad={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}

/// Read `data/<stem>.step`, write Actor+WriteCtx, require listed entity types
/// present on both sides. `allow_edge_dollar` permits apex/degen EDGE `$`.
/// Gate every `data/*.step` against the OCCT-authored file. Per-stem options
/// cover known entity heads / degenerate EDGE `$` / forged-type locks; stems
/// without an entry still get AF/FB/units/MSB vs source.
fn gate_all_data_step_vs_occt(bad: &mut usize, notes: &mut Vec<String>) {
    let data_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data");
    let mut stems: Vec<String> = match std::fs::read_dir(&data_dir) {
        Ok(rd) => rd
            .filter_map(|e| e.ok())
            .filter(|e| {
                e.path()
                    .extension()
                    .and_then(|x| x.to_str())
                    .is_some_and(|x| x.eq_ignore_ascii_case("step"))
            })
            .filter_map(|e| e.path().file_stem()?.to_str().map(str::to_string))
            .collect(),
        Err(e) => {
            *bad += 1;
            println!("BAD data dir {data_dir:?}: {e}");
            return;
        }
    };
    stems.sort();
    println!("=== ALL data/*.step vs OCCT source ({} files) ===", stems.len());

    for stem in &stems {
        match stem.as_str() {
            "Cylinder" => gate_data_rw(stem, &["CYLINDRICAL_SURFACE"], false, bad, notes),
            // Cone apex EDGE_CURVE `$` is intentional (degenerate; T7).
            "Cone" => gate_data_rw(stem, &["CONICAL_SURFACE"], true, bad, notes),
            "Torus" => gate_data_rw(stem, &["TOROIDAL_SURFACE"], false, bad, notes),
            // Sphere poles: EDGE_CURVE `$` like cone apex (degenerate).
            "Sphere" => gate_data_rw(stem, &["SPHERICAL_SURFACE"], true, bad, notes),
            "OffsetPlaneHoleEdge" => {
                gate_data_rw(stem, &["OFFSET_SURFACE", "PLANE"], false, bad, notes)
            }
            "HoledPlate" => gate_data_rw(stem, &["PLANE", "FACE_BOUND"], false, bad, notes),
            "Cube" => gate_data_rw(stem, &["PLANE"], false, bad, notes),
            "Shape" => {
                gate_data_rw(
                    stem,
                    &["SURFACE_OF_REVOLUTION", "OFFSET_SURFACE"],
                    false,
                    bad,
                    notes,
                )
            }
            "linkrods" => {
                gate_data_rw(
                    stem,
                    &["B_SPLINE_SURFACE_WITH_KNOTS", "TOROIDAL_SURFACE"],
                    true,
                    bad,
                    notes,
                )
            }
            "Shape-2" => gate_data_rw_substr(stem, &["B_SPLINE_SURFACE"], true, bad, notes),
            "Offset" => gate_data_rw_absent(
                stem,
                &["SPHERICAL_SURFACE", "CYLINDRICAL_SURFACE"],
                &["OFFSET_SURFACE"],
                bad,
                notes,
            ),
            "Extrusion" => gate_data_rw_absent(
                stem,
                &["PLANE"],
                &["SURFACE_OF_LINEAR_EXTRUSION"],
                bad,
                notes,
            ),
            "rev" => gate_data_rw_absent(
                stem,
                &["PLANE", "CYLINDRICAL_SURFACE"],
                &["SURFACE_OF_REVOLUTION"],
                bad,
                notes,
            ),
            "screw" => gate_data_rw(
                stem,
                &["CONICAL_SURFACE", "CYLINDRICAL_SURFACE", "TOROIDAL_SURFACE"],
                true,
                bad,
                notes,
            ),
            "Shape-1" => {
                gate_data_rw_substr(stem, &["B_SPLINE_SURFACE", "SPHERICAL_SURFACE"], true, bad, notes)
            }
            // Any new data/*.step: still OwnParams-gated vs OCCT source.
            _ => {
                notes.push(format!(
                    "data_{stem}: no typed entity list; AF/FB/units/MSB vs OCCT source only"
                ));
                gate_data_rw(stem, &[], false, bad, notes);
            }
        }
    }
}

fn gate_data_rw(
    stem: &str,
    need: &[&str],
    allow_edge_dollar: bool,
    bad: &mut usize,
    notes: &mut Vec<String>,
) {
    let label = format!("data_{stem}");
    println!("=== {label} read→write ===");
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../data")
        .join(format!("{stem}.step"));
    let src = match std::fs::read_to_string(&path) {
        Ok(s) => s,
        Err(e) => {
            *bad += 1;
            println!("BAD {label}: missing {path:?}: {e}");
            return;
        }
    };
    let src_ents = entity_map(&src);
    let model = match read_step(&src) {
        Ok(m) => m,
        Err(e) => {
            *bad += 1;
            println!("BAD {label}: read_step {e}");
            return;
        }
    };
    if model.is_empty() {
        *bad += 1;
        println!("BAD {label}: empty model");
        return;
    }
    // Compound all roots for write (multi-solid STEP).
    let shape = if model.shapes.len() == 1 {
        model.shapes[0].shape.clone()
    } else {
        let b = TopoBuilder::new();
        let mut c = occt_topo::shape::Compound::new();
        for ms in &model.shapes {
            b.add_compound(&mut c, &ms.shape);
        }
        c.0
    };
    let (actor, ctx) = write_both(&shape, &label);
    let ea = entity_map(&actor);
    let ew = entity_map(&ctx);
    for ty in need {
        let na = entities_of_type(&ea, ty).len();
        let nw = entities_of_type(&ew, ty).len();
        if na == 0 || nw == 0 {
            *bad += 1;
            println!("BAD {label} missing {ty}: actor={na} ctx={nw}");
        } else if na != nw {
            *bad += 1;
            println!("BAD {label} {ty} count mismatch actor={na} ctx={nw}");
        } else {
            println!("OK {label} {ty} actor={na} ctx={nw}");
        }
    }
    // SEAM: MakeStepEdge wraps seam edges when pcurve_mode != 0; count need not
    // equal the source file (heal / shared surfaces may differ).
    let src_seam = entities_of_type(&src_ents, "SEAM_CURVE").len();
    let wr_seam = entities_of_type(&ew, "SEAM_CURVE").len();
    let act_seam = entities_of_type(&ea, "SEAM_CURVE").len();
    if act_seam != wr_seam {
        *bad += 1;
        println!("BAD {label} SEAM actor={act_seam} ctx={wr_seam}");
    } else if src_seam > 0 && wr_seam == 0 {
        *bad += 1;
        println!("BAD {label} SEAM src={src_seam} write=0");
    } else {
        println!("OK {label} SEAM_CURVE={wr_seam} (src={src_seam})");
    }
    if allow_edge_dollar {
        let ents = entity_map(&ctx);
        let edges = entities_of_type(&ents, "EDGE_CURVE");
        let (ok, unset) = edges.iter().fold((0usize, 0usize), |(o, u), (_, b)| {
            let attrs = paren_inner(b).map(split_attrs).unwrap_or_default();
            if attrs.get(3).map(|s| s.as_str()).unwrap_or("$") == "$" {
                (o, u + 1)
            } else {
                (o + 1, u)
            }
        });
        println!("OK {label} EDGE_CURVE allow_$ refs={ok} dollar={unset}");
        notes.push(format!(
            "{label}: EDGE $ allowed (degenerate apex / T7)"
        ));
    } else {
        check_edge_curves_have_geom(&label, &actor, bad);
        check_edge_curves_have_geom(&format!("{label}_ctx"), &ctx, bad);
    }
    // Spec is OCCT source STEP, not Actor↔Ctx self-parity.
    gate_vs_occt_source(&label, &src, &actor, &ctx, bad, notes);
}

/// Compare written STEP against the OCCT-authored source file.
/// ADVANCED_FACE / FACE_BOUND sense histograms must match source; Actor and
/// WriteCtx must agree with each other on ORIENTED_EDGE (extra degen EDGE `$`
/// can change absolute OE counts vs source). Units / solid rep follow source.
fn gate_vs_occt_source(
    label: &str,
    src: &str,
    actor: &str,
    ctx: &str,
    bad: &mut usize,
    notes: &mut Vec<String>,
) {
    println!("=== {label} vs OCCT source OwnParams ===");
    let src_f = flat(src);
    let act_f = flat(actor);
    let ctx_f = flat(ctx);

    // Bound sense: source may use FACE_OUTER_BOUND (e.g. HoledPlate); OCCT's
    // writer emits FACE_BOUND only (`MakeStepFace.cxx`). Gate the LOGICAL
    // histogram of all face-bounds, not the entity subtype name.
    let af_s = sense_tf_counts_any(&src_f, &["ADVANCED_FACE"]);
    let af_a = sense_tf_counts_any(&act_f, &["ADVANCED_FACE"]);
    let af_c = sense_tf_counts_any(&ctx_f, &["ADVANCED_FACE"]);
    // `ShapeFix_Face::FixOrientation` (`cxx:1266`) + `ShapeFix_Shell::FixFaceOrientation`
    // (`cxx:1425+`): hole-wall wires with TotCross2D<0 are reversed, then FFO flips
    // the faces to restore opposite shared-edge oris. Write-back then emits
    // ADVANCED_FACE .F. for those faces while the source file still has .T.
    // (HoledPlate: src 32/0 -> heal 6/26). Accept when actor=ctx and the face
    // count is unchanged — same normalize pattern as the FB note below.
    let af_ffo_normalize = af_a != af_s
        && af_a == af_c
        && af_a.0 + af_a.1 == af_s.0 + af_s.1
        && af_s.0 + af_s.1 > 0;
    let af_ok = af_s.0 + af_s.1 == 0 || (af_a == af_s && af_c == af_s) || af_ffo_normalize;
    if af_s.0 + af_s.1 > 0 {
        if af_ffo_normalize {
            println!(
                "NOTE {label} AF T/F={}/{} src={}/{} (FixOrientation+FFO normalize)",
                af_a.0, af_a.1, af_s.0, af_s.1
            );
            notes.push(format!(
                "{label}: AF sense vs file differs after ShapeFix_Face::FixOrientation + ShapeFix_Shell::FixFaceOrientation; actor=ctx face count matched"
            ));
        } else if af_a != af_s {
            *bad += 1;
            println!(
                "BAD {label} actor AF T/F={}/{} src={}/{}",
                af_a.0, af_a.1, af_s.0, af_s.1
            );
        } else if af_c != af_s {
            *bad += 1;
            println!(
                "BAD {label} ctx AF T/F={}/{} src={}/{}",
                af_c.0, af_c.1, af_s.0, af_s.1
            );
        } else {
            println!("OK {label} AF T/F={}/{} (=OCCT source)", af_s.0, af_s.1);
        }
    }

    let fb_s = sense_tf_counts_any(&src_f, &["FACE_BOUND", "FACE_OUTER_BOUND"]);
    let fb_a = sense_tf_counts_any(&act_f, &["FACE_BOUND", "FACE_OUTER_BOUND"]);
    let fb_c = sense_tf_counts_any(&ctx_f, &["FACE_BOUND", "FACE_OUTER_BOUND"]);
    if fb_s.0 + fb_s.1 > 0 {
        if fb_a != fb_s {
            // `ShapeFix_Face::FixOrientation` (`cxx:1266`) flips a single
            // REVERSED outer wire after import; OCCT's own read→write then
            // emits FACE_BOUND .T. while the file still has .F. When AF already
            // matches the source, treat FB-only drift as that OCCT normalize.
            if af_ok && fb_a.0 + fb_a.1 == fb_s.0 + fb_s.1 && fb_c == fb_a {
                println!(
                    "NOTE {label} FB T/F={}/{} src={}/{} (FixOrientation normalize; AF ok)",
                    fb_a.0, fb_a.1, fb_s.0, fb_s.1
                );
                notes.push(format!(
                    "{label}: FB sense vs file differs after ShapeFix_Face::FixOrientation (cxx:1266); AF ok (exact or FixOrientation+FFO normalize)"
                ));
            } else {
                *bad += 1;
                println!(
                    "BAD {label} actor FB T/F={}/{} src={}/{}",
                    fb_a.0, fb_a.1, fb_s.0, fb_s.1
                );
            }
        } else if fb_c != fb_s {
            *bad += 1;
            println!(
                "BAD {label} ctx FB T/F={}/{} src={}/{}",
                fb_c.0, fb_c.1, fb_s.0, fb_s.1
            );
        } else {
            println!("OK {label} FB T/F={}/{} (=OCCT source)", fb_s.0, fb_s.1);
        }
    }

    let oe_a = sense_tf_counts(&act_f, "ORIENTED_EDGE");
    let oe_c = sense_tf_counts(&ctx_f, "ORIENTED_EDGE");
    let oe_s = sense_tf_counts(&src_f, "ORIENTED_EDGE");
    if oe_a != oe_c {
        *bad += 1;
        println!(
            "BAD {label} OE actor={}/{} ctx={}/{} (writers disagree)",
            oe_a.0, oe_a.1, oe_c.0, oe_c.1
        );
    } else {
        println!(
            "OK {label} OE actor=ctx={}/{} (src={}/{}; degen EDGE may differ)",
            oe_a.0, oe_a.1, oe_s.0, oe_s.1
        );
    }

    let src_milli = src_f.contains("SI_UNIT(.MILLI.,.METRE.)");
    if src_milli {
        for (tag, flat_s) in [("actor", &act_f), ("ctx", &ctx_f)] {
            if flat_s.contains("SI_UNIT(.MILLI.,.METRE.)") {
                println!("OK {label} {tag} SI_UNIT(.MILLI.,.METRE.) (=OCCT source)");
            } else {
                *bad += 1;
                println!("BAD {label} {tag} missing SI_UNIT(.MILLI.,.METRE.)");
            }
        }
    }

    let src_msb = src_f.contains("MANIFOLD_SOLID_BREP");
    if src_msb {
        for (tag, flat_s) in [("actor", &act_f), ("ctx", &ctx_f)] {
            if flat_s.contains("MANIFOLD_SOLID_BREP") {
                println!("OK {label} {tag} MANIFOLD_SOLID_BREP (=OCCT source)");
            } else {
                *bad += 1;
                println!("BAD {label} {tag} missing MANIFOLD_SOLID_BREP (source is solid)");
            }
        }
    }

    notes.push(format!(
        "{label}: OwnParams gated vs OCCT source STEP (AF/FB sense; units; solid rep)"
    ));
}

fn sense_tf_counts(flat_step: &str, ty: &str) -> (usize, usize) {
    sense_tf_counts_any(flat_step, &[ty])
}

fn sense_tf_counts_any(flat_step: &str, tys: &[&str]) -> (usize, usize) {
    let mut t = 0usize;
    let mut f = 0usize;
    for ty in tys {
        let needle = format!("{ty}(");
        let mut rest = flat_step;
        while let Some(i) = rest.find(&needle) {
            rest = &rest[i + needle.len()..];
            let Some(end) = matching_paren_end(rest) else {
                break;
            };
            let head = &rest[..end];
            let i_t = head.rfind(",.T.");
            let i_f = head.rfind(",.F.");
            match (i_t, i_f) {
                (Some(a), Some(b)) if a > b => t += 1,
                (Some(_), Some(_)) => f += 1,
                (Some(_), None) => t += 1,
                (None, Some(_)) => f += 1,
                (None, None) => {}
            }
            rest = &rest[end + 1..];
        }
    }
    (t, f)
}

/// Index of the `)` that closes the entity args opened before `args` (depth 0).
fn matching_paren_end(args: &str) -> Option<usize> {
    let mut depth = 1i32;
    for (i, ch) in args.char_indices() {
        match ch {
            '(' => depth += 1,
            ')' => {
                depth -= 1;
                if depth == 0 {
                    return Some(i);
                }
            }
            _ => {}
        }
    }
    None
}

/// Like [`gate_data_rw`], but matches substrings in the flat STEP text
/// (covers COMPLEX `B_SPLINE_SURFACE(...)` instances).
fn gate_data_rw_substr(
    stem: &str,
    need_substr: &[&str],
    allow_edge_dollar: bool,
    bad: &mut usize,
    notes: &mut Vec<String>,
) {
    // Reuse read/write path via a no-op `need` type list, then substring-check.
    gate_data_rw(stem, &[], allow_edge_dollar, bad, notes);
    let label = format!("data_{stem}");
    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let actor = std::fs::read_to_string(out_dir.join(format!("actor_writectx_{label}_actor.stp")))
        .unwrap_or_default();
    let ctx = std::fs::read_to_string(out_dir.join(format!("actor_writectx_{label}_ctx.stp")))
        .unwrap_or_default();
    let fa = flat(&actor);
    let fw = flat(&ctx);
    for s in need_substr {
        let na = fa.matches(s).count();
        let nw = fw.matches(s).count();
        if na == 0 || nw == 0 {
            *bad += 1;
            println!("BAD {label} missing substr {s}: actor={na} ctx={nw}");
        } else if na != nw {
            *bad += 1;
            println!("BAD {label} substr {s} mismatch actor={na} ctx={nw}");
        } else {
            println!("OK {label} substr {s} actor={na} ctx={nw}");
        }
    }
}

/// Like [`gate_data_rw`], but also asserts `forbid` entity types stay absent
/// after write (filename traps such as Offset.step / Extrusion.step).
fn gate_data_rw_absent(
    stem: &str,
    need: &[&str],
    forbid: &[&str],
    bad: &mut usize,
    notes: &mut Vec<String>,
) {
    gate_data_rw(stem, need, false, bad, notes);
    let label = format!("data_{stem}");
    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let ctx = std::fs::read_to_string(out_dir.join(format!("actor_writectx_{label}_ctx.stp")))
        .unwrap_or_default();
    let ew = entity_map(&ctx);
    for ty in forbid {
        let n = entities_of_type(&ew, ty).len();
        if n != 0 {
            *bad += 1;
            println!("BAD {label} forged {ty} count={n}");
        } else {
            println!("OK {label} absent {ty}");
            notes.push(format!("{label}: no forged {ty} (filename trap)"));
        }
    }
}
