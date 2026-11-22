//! Diff ActorWrite vs WriteCtx OwnParams for elementary solids
//! (cylinder / sphere / cone / torus): surface schemas + AXIS2 of the
//! CYLINDRICAL/SPHERICAL/CONICAL/TOROIDAL entities, plus EDGE_CURVE/SEAM_CURVE
//! OwnParams bags. Also proves write_shape_step -> read_step solid semantics:
//! SurfaceKind, axis, radius, and (cone) positive semi_angle.
//!
//! Run: cargo run --manifest-path crates/occt-exchange/Cargo.toml --example actor_writectx_elementary_parity --offline

use std::collections::BTreeMap;
use std::path::PathBuf;

use occt_exchange::if_select::enums::ReturnStatus;
use occt_exchange::step::control::{StepModelType, Writer};
use occt_exchange::step::{read_step, write_shape_step};
use occt_topo::brep_surface::{classify_surface, SurfaceKind};
use occt_topo::primitives::{BRepPrimCone, BRepPrimCylinder, BRepPrimSphere, BRepPrimTorus};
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

fn surface_payload(ents: &BTreeMap<usize, String>, ty: &str) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, ty) {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        // name, axis2, radius[, ...]
        if attrs.len() < 3 {
            continue;
        }
        let Some(ax_id) = parse_ref(&attrs[1]) else {
            continue;
        };
        let Some(ax_body) = ents.get(&ax_id) else {
            continue;
        };
        let ax_attrs = match paren_inner(ax_body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if ax_attrs.len() < 4 {
            continue;
        }
        let (Some(p), Some(z), Some(x)) = (
            parse_ref(&ax_attrs[1]),
            parse_ref(&ax_attrs[2]),
            parse_ref(&ax_attrs[3]),
        ) else {
            continue;
        };
        let coord = |id: usize| -> Option<[f64; 3]> {
            let b = ents.get(&id)?;
            let a = paren_inner(b).map(split_attrs)?;
            parse_coord_list(a.get(1)?)
        };
        let (Some(pc), Some(zc), Some(xc)) = (coord(p), coord(z), coord(x)) else {
            continue;
        };
        let reals: Vec<String> = attrs
            .iter()
            .skip(2)
            .filter_map(|a| parse_f64(a).map(|v| format!("{v:.12}")))
            .collect();
        out.push(format!(
            "p={pc:?} z={zc:?} x={xc:?} r=[{}]",
            reals.join(",")
        ));
    }
    out
}

fn edge_bag(ents: &BTreeMap<usize, String>) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, "EDGE_CURVE") {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if attrs.len() < 5 {
            continue;
        }
        let geom_ty = parse_ref(&attrs[3])
            .and_then(|id| ents.get(&id))
            .map(|b| head_type(b))
            .unwrap_or("?");
        out.push(format!("geom={geom_ty} sense={}", attrs[4]));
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

fn axis_z_ok(dx: f64, dy: f64, dz: f64) -> bool {
    near(dx, 0.0) && near(dy, 0.0) && near(dz.abs(), 1.0)
}

fn write_both(shape: &TopoShape, stem: &str) -> (String, String) {
    let writectx = write_shape_step(shape);
    let mut writer = Writer::new();
    let tr = writer.transfer(shape, StepModelType::ManifoldSolidBrep);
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
    // Spec = OCCT GeomToStep OwnParams, not Actor↔Ctx agreement alone.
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
    for (side, n) in [("actor", sa.len()), ("ctx", sw.len())] {
        if n != expect_n {
            println!("BAD {label} {side} {surf_ty} count={n} expect={expect_n} (OCCT schema)");
            *bad += 1;
        }
    }
    compare_sorted(&format!("{label} {surf_ty} schema"), &sa, &sw, bad);
    compare_sorted(
        &format!("{label} {surf_ty} payload"),
        &surface_payload(&ea, surf_ty),
        &surface_payload(&ew, surf_ty),
        bad,
    );

    let eca: Vec<String> = entities_of_type(&ea, "EDGE_CURVE")
        .into_iter()
        .map(|(_, b)| schema_of(b, &ea))
        .collect();
    let ecw: Vec<String> = entities_of_type(&ew, "EDGE_CURVE")
        .into_iter()
        .map(|(_, b)| schema_of(b, &ew))
        .collect();
    compare_sorted(&format!("{label} EDGE_CURVE schema"), &eca, &ecw, bad);
    compare_sorted(
        &format!("{label} EDGE_CURVE bag"),
        &edge_bag(&ea),
        &edge_bag(&ew),
        bad,
    );

    let sca: Vec<String> = entities_of_type(&ea, "SEAM_CURVE")
        .into_iter()
        .map(|(_, b)| schema_of(b, &ea))
        .collect();
    let scw: Vec<String> = entities_of_type(&ew, "SEAM_CURVE")
        .into_iter()
        .map(|(_, b)| schema_of(b, &ew))
        .collect();
    compare_sorted(&format!("{label} SEAM_CURVE schema"), &sca, &scw, bad);

    writectx
}

fn check_roundtrip_cylinder(radius: f64, height: f64, step: &str, bad: &mut usize) {
    let _ = height;
    println!("=== cylinder write->read solid semantics ===");
    let model = match read_step(step) {
        Ok(m) => m,
        Err(e) => {
            println!("BAD cylinder read_step: {e}");
            *bad += 1;
            return;
        }
    };
    if model.len() != 1 {
        println!("BAD cylinder model.len={} expect=1", model.len());
        *bad += 1;
        return;
    }
    let faces = faces_of(&model.shapes[0].shape);
    let mut found = 0usize;
    for f in &faces {
        let Some(surf) = GeometryRegistry::global().face_surface(&f.0) else {
            continue;
        };
        if classify_surface(surf.as_ref()) != SurfaceKind::Cylinder {
            continue;
        }
        found += 1;
        let Some(cy) = surf.gp_cylinder() else {
            println!("BAD cylinder: SurfaceKind::Cylinder but gp_cylinder missing");
            *bad += 1;
            continue;
        };
        let d = cy.position().direction();
        let ok_r = near(cy.radius(), radius);
        let ok_ax = axis_z_ok(d.x(), d.y(), d.z());
        if ok_r && ok_ax {
            println!(
                "OK cylinder: kind=Cylinder radius={} axis=({:.12},{:.12},{:.12})",
                cy.radius(),
                d.x(),
                d.y(),
                d.z()
            );
        } else {
            *bad += 1;
            println!(
                "BAD cylinder: radius={} (expect {radius}) axis=({:.12},{:.12},{:.12})",
                cy.radius(),
                d.x(),
                d.y(),
                d.z()
            );
        }
    }
    if found != 1 {
        println!("BAD cylinder: found {found} cylindrical faces expect=1");
        *bad += 1;
    }
}

fn check_roundtrip_sphere(radius: f64, step: &str, bad: &mut usize) {
    println!("=== sphere write->read solid semantics ===");
    let model = match read_step(step) {
        Ok(m) => m,
        Err(e) => {
            println!("BAD sphere read_step: {e}");
            *bad += 1;
            return;
        }
    };
    if model.len() != 1 {
        println!("BAD sphere model.len={} expect=1", model.len());
        *bad += 1;
        return;
    }
    let faces = faces_of(&model.shapes[0].shape);
    let mut found = 0usize;
    for f in &faces {
        let Some(surf) = GeometryRegistry::global().face_surface(&f.0) else {
            continue;
        };
        if classify_surface(surf.as_ref()) != SurfaceKind::Sphere {
            continue;
        }
        found += 1;
        let Some(sp) = surf.gp_sphere() else {
            println!("BAD sphere: SurfaceKind::Sphere but gp_sphere missing");
            *bad += 1;
            continue;
        };
        let loc = sp.location();
        let d = sp.position().direction();
        let ok_r = near(sp.radius(), radius);
        let ok_loc = near(loc.x(), 0.0) && near(loc.y(), 0.0) && near(loc.z(), 0.0);
        let ok_ax = axis_z_ok(d.x(), d.y(), d.z());
        if ok_r && ok_loc && ok_ax {
            println!(
                "OK sphere: kind=Sphere radius={} loc=({:.12},{:.12},{:.12}) axis=({:.12},{:.12},{:.12})",
                sp.radius(),
                loc.x(),
                loc.y(),
                loc.z(),
                d.x(),
                d.y(),
                d.z()
            );
        } else {
            *bad += 1;
            println!(
                "BAD sphere: radius={} loc=({:.12},{:.12},{:.12}) axis=({:.12},{:.12},{:.12})",
                sp.radius(),
                loc.x(),
                loc.y(),
                loc.z(),
                d.x(),
                d.y(),
                d.z()
            );
        }
    }
    if found != 1 {
        println!("BAD sphere: found {found} spherical faces expect=1");
        *bad += 1;
    }
}

fn check_roundtrip_cone(radius: f64, height: f64, step: &str, bad: &mut usize) {
    println!("=== cone write->read solid semantics ===");
    let expect_ang = (radius / height).atan();
    let model = match read_step(step) {
        Ok(m) => m,
        Err(e) => {
            println!("BAD cone read_step: {e}");
            *bad += 1;
            return;
        }
    };
    if model.len() != 1 {
        println!("BAD cone model.len={} expect=1", model.len());
        *bad += 1;
        return;
    }
    let faces = faces_of(&model.shapes[0].shape);
    let mut found = 0usize;
    for f in &faces {
        let Some(surf) = GeometryRegistry::global().face_surface(&f.0) else {
            continue;
        };
        if classify_surface(surf.as_ref()) != SurfaceKind::Cone {
            continue;
        }
        found += 1;
        let Some(co) = surf.gp_cone() else {
            println!("BAD cone: SurfaceKind::Cone but gp_cone missing");
            *bad += 1;
            continue;
        };
        let d = co.position().direction();
        let ang = co.semi_angle();
        let ok_r = near(co.radius(), radius);
        let ok_ang = ang > 0.0 && near(ang, expect_ang);
        let ok_ax = axis_z_ok(d.x(), d.y(), d.z());
        if ok_r && ok_ang && ok_ax {
            println!(
                "OK cone: kind=Cone radius={} semi_angle={:.12} (>0) axis=({:.12},{:.12},{:.12})",
                co.radius(),
                ang,
                d.x(),
                d.y(),
                d.z()
            );
        } else {
            *bad += 1;
            println!(
                "BAD cone: radius={} (expect {radius}) semi_angle={:.12} (expect +{:.12}) axis=({:.12},{:.12},{:.12})",
                co.radius(),
                ang,
                expect_ang,
                d.x(),
                d.y(),
                d.z()
            );
        }
    }
    if found != 1 {
        println!("BAD cone: found {found} conical faces expect=1");
        *bad += 1;
    }
}

fn check_roundtrip_torus(major: f64, minor: f64, step: &str, bad: &mut usize) {
    println!("=== torus write->read solid semantics ===");
    let model = match read_step(step) {
        Ok(m) => m,
        Err(e) => {
            println!("BAD torus read_step: {e}");
            *bad += 1;
            return;
        }
    };
    if model.len() != 1 {
        println!("BAD torus model.len={} expect=1", model.len());
        *bad += 1;
        return;
    }
    let faces = faces_of(&model.shapes[0].shape);
    let mut found = 0usize;
    for f in &faces {
        let Some(surf) = GeometryRegistry::global().face_surface(&f.0) else {
            continue;
        };
        if classify_surface(surf.as_ref()) != SurfaceKind::Torus {
            continue;
        }
        found += 1;
        let Some(to) = surf.gp_torus() else {
            println!("BAD torus: SurfaceKind::Torus but gp_torus missing");
            *bad += 1;
            continue;
        };
        let d = to.position().direction();
        let ok_maj = near(to.major_radius(), major);
        let ok_min = near(to.minor_radius(), minor);
        let ok_ax = axis_z_ok(d.x(), d.y(), d.z());
        if ok_maj && ok_min && ok_ax {
            println!(
                "OK torus: kind=Torus major={} minor={} axis=({:.12},{:.12},{:.12})",
                to.major_radius(),
                to.minor_radius(),
                d.x(),
                d.y(),
                d.z()
            );
        } else {
            *bad += 1;
            println!(
                "BAD torus: major={} minor={} (expect {major}/{minor}) axis=({:.12},{:.12},{:.12})",
                to.major_radius(),
                to.minor_radius(),
                d.x(),
                d.y(),
                d.z()
            );
        }
    }
    if found != 1 {
        println!("BAD torus: found {found} toroidal faces expect=1");
        *bad += 1;
    }
}

fn main() {
    let mut bad = 0usize;

    let cyl = BRepPrimCylinder::make_cylinder(2.0, 10.0).solid.0;
    let cyl_step = check_ownparams("cylinder", &cyl, "CYLINDRICAL_SURFACE", 1, &mut bad);
    check_roundtrip_cylinder(2.0, 10.0, &cyl_step, &mut bad);

    let sph = BRepPrimSphere::make_sphere(3.0).solid.0;
    let sph_step = check_ownparams("sphere", &sph, "SPHERICAL_SURFACE", 1, &mut bad);
    check_roundtrip_sphere(3.0, &sph_step, &mut bad);

    let cone = BRepPrimCone::make_cone(3.0, 12.0).solid.0;
    let cone_step = check_ownparams("cone", &cone, "CONICAL_SURFACE", 1, &mut bad);
    check_roundtrip_cone(3.0, 12.0, &cone_step, &mut bad);

    let tor = BRepPrimTorus::make_torus(5.0, 1.0).solid.0;
    let tor_step = check_ownparams("torus", &tor, "TOROIDAL_SURFACE", 1, &mut bad);
    check_roundtrip_torus(5.0, 1.0, &tor_step, &mut bad);

    if bad > 0 {
        eprintln!("FAIL bad={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}
