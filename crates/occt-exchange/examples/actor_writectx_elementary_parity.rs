//! Diff ActorWrite vs WriteCtx OwnParams for elementary solids
//! (cylinder / sphere / cone / torus): surface schemas + AXIS2 of the
//! CYLINDRICAL/SPHERICAL/CONICAL/TOROIDAL entities.
//!
//! Run: cargo run --manifest-path crates/occt-exchange/Cargo.toml --example actor_writectx_elementary_parity --offline

use std::collections::BTreeMap;
use std::path::PathBuf;

use occt_exchange::if_select::enums::ReturnStatus;
use occt_exchange::step::control::{StepModelType, Writer};
use occt_exchange::step::write_shape_step;
use occt_topo::primitives::{BRepPrimCone, BRepPrimCylinder, BRepPrimSphere, BRepPrimTorus};
use occt_topo::shape::TopoShape;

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

fn check_case(label: &str, shape: &TopoShape, surf_ty: &str, expect_n: usize, bad: &mut usize) {
    println!("=== {label} ({surf_ty}) ===");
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
    compare_sorted(
        &format!("{label} {surf_ty} payload"),
        &surface_payload(&ea, surf_ty),
        &surface_payload(&ew, surf_ty),
        bad,
    );
}

fn main() {
    let mut bad = 0usize;
    check_case(
        "cylinder",
        &BRepPrimCylinder::make_cylinder(2.0, 10.0).solid.0,
        "CYLINDRICAL_SURFACE",
        1,
        &mut bad,
    );
    check_case(
        "sphere",
        &BRepPrimSphere::make_sphere(3.0).solid.0,
        "SPHERICAL_SURFACE",
        1,
        &mut bad,
    );
    check_case(
        "cone",
        &BRepPrimCone::make_cone(3.0, 12.0).solid.0,
        "CONICAL_SURFACE",
        1,
        &mut bad,
    );
    check_case(
        "torus",
        &BRepPrimTorus::make_torus(5.0, 1.0).solid.0,
        "TOROIDAL_SURFACE",
        1,
        &mut bad,
    );

    if bad > 0 {
        eprintln!("FAIL bad={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}
