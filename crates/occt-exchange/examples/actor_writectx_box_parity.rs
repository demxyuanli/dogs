//! Diff ActorWrite session WriteFile vs WriteCtx on a unit box.
//!
//! Compares type counts plus OwnParams arg/ref schemas and resolved geometry
//! bags for FACE / EDGE / AXIS / POINT (not only the type histogram).
//!
//! Run: cargo run --manifest-path crates/occt-exchange/Cargo.toml --example actor_writectx_box_parity --offline

use std::collections::BTreeMap;
use std::path::PathBuf;

use occt_exchange::if_select::enums::ReturnStatus;
use occt_exchange::step::control::{StepModelType, Writer};
use occt_exchange::step::write_shape_step;
use occt_topo::primitives::BRepPrimBox;

fn type_hist(step: &str) -> BTreeMap<String, usize> {
    let mut m = BTreeMap::new();
    for line in step.lines() {
        let line = line.trim();
        let Some(rest) = line.strip_prefix('#') else {
            continue;
        };
        let Some((_, body)) = rest.split_once('=') else {
            continue;
        };
        let ty = body.split('(').next().unwrap_or(body).trim();
        if ty.is_empty() {
            continue;
        }
        *m.entry(ty.to_string()).or_default() += 1;
    }
    m
}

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
    let mut vals = [0.0; 3];
    let parts: Vec<_> = inner.split(',').collect();
    if parts.len() < 3 {
        return None;
    }
    for i in 0..3 {
        vals[i] = parse_f64(parts[i])?;
        if vals[i] == 0.0 {
            vals[i] = 0.0; // collapse -0.0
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
    if t.starts_with('(') {
        // LIST of refs -> peek first element type if homogeneous refs.
        let inner = t.trim().trim_start_matches('(').trim_end_matches(')');
        if inner.is_empty() {
            return "LIST".into();
        }
        let first = inner.split(',').next().unwrap_or("");
        if let Some(id) = parse_ref(first) {
            if let Some(body) = ents.get(&id) {
                return format!("LIST@{}", head_type(body));
            }
        }
        return "LIST".into();
    }
    "OTHER".into()
}

fn schema_of(body: &str, ents: &BTreeMap<usize, String>) -> String {
    let ty = head_type(body);
    if ty == "COMPLEX_INSTANCE" {
        let mut s = body.to_string();
        let mut ids: Vec<usize> = ents.keys().copied().collect();
        ids.sort_by(|a, b| b.cmp(a));
        for id in ids {
            if s.contains(&format!("#{id}")) {
                if let Some(b) = ents.get(&id) {
                    s = s.replace(&format!("#{id}"), &format!("@{}", head_type(b)));
                }
            }
        }
        return format!("COMPLEX:{s}");
    }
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

fn compare_sorted(label: &str, a: &[String], w: &[String], bad: &mut usize) {
    let mut aa = a.to_vec();
    let mut ww = w.to_vec();
    aa.sort();
    ww.sort();
    if aa == ww {
        println!("OK {label}: {} entries", aa.len());
    } else {
        *bad += 1;
        println!("BAD {label}:");
        let ga: BTreeMap<_, _> = aa.iter().fold(BTreeMap::new(), |mut m, s| {
            *m.entry(s.clone()).or_insert(0usize) += 1;
            m
        });
        let gw: BTreeMap<_, _> = ww.iter().fold(BTreeMap::new(), |mut m, s| {
            *m.entry(s.clone()).or_insert(0usize) += 1;
            m
        });
        let mut keys: BTreeMap<String, ()> = BTreeMap::new();
        for k in ga.keys().chain(gw.keys()) {
            keys.insert(k.clone(), ());
        }
        for k in keys.keys() {
            let ca = *ga.get(k).unwrap_or(&0);
            let cw = *gw.get(k).unwrap_or(&0);
            if ca != cw {
                println!("  diff {k}: {ca} | {cw}");
            }
        }
    }
}

fn coord_bag(ents: &BTreeMap<usize, String>, ty: &str) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, ty) {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        let Some(coords) = attrs.get(1).and_then(|a| parse_coord_list(a)) else {
            continue;
        };
        out.push(format!(
            "{:.12},{:.12},{:.12}",
            coords[0], coords[1], coords[2]
        ));
    }
    out
}

fn axis2_bag(ents: &BTreeMap<usize, String>) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, "AXIS2_PLACEMENT_3D") {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if attrs.len() < 4 {
            continue;
        }
        let (Some(p), Some(z), Some(x)) = (
            parse_ref(&attrs[1]),
            parse_ref(&attrs[2]),
            parse_ref(&attrs[3]),
        ) else {
            continue;
        };
        let Some(pb) = ents.get(&p) else { continue };
        let Some(zb) = ents.get(&z) else { continue };
        let Some(xb) = ents.get(&x) else { continue };
        let Some(pc) = paren_inner(pb)
            .map(split_attrs)
            .and_then(|a| a.get(1).cloned())
            .and_then(|a| parse_coord_list(&a))
        else {
            continue;
        };
        let Some(zc) = paren_inner(zb)
            .map(split_attrs)
            .and_then(|a| a.get(1).cloned())
            .and_then(|a| parse_coord_list(&a))
        else {
            continue;
        };
        let Some(xc) = paren_inner(xb)
            .map(split_attrs)
            .and_then(|a| a.get(1).cloned())
            .and_then(|a| parse_coord_list(&a))
        else {
            continue;
        };
        out.push(format!(
            "p={pc:?} z={zc:?} x={xc:?}"
        ));
    }
    out
}

fn face_bag(ents: &BTreeMap<usize, String>) -> Vec<String> {
    let mut out = Vec::new();
    for (_, body) in entities_of_type(ents, "ADVANCED_FACE") {
        let attrs = match paren_inner(body).map(split_attrs) {
            Some(a) => a,
            None => continue,
        };
        if attrs.len() < 4 {
            continue;
        }
        let nbounds = attrs[1]
            .trim()
            .trim_start_matches('(')
            .trim_end_matches(')')
            .split(',')
            .filter(|s| !s.is_empty())
            .count();
        let surf_ty = parse_ref(&attrs[2])
            .and_then(|id| ents.get(&id))
            .map(|b| head_type(b))
            .unwrap_or("?");
        out.push(format!(
            "bounds={nbounds} surf={surf_ty} sense={}",
            attrs[3]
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

fn main() {
    let shape = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid.0.clone();

    let writectx = write_shape_step(&shape);

    let mut writer = Writer::new();
    let tr = writer.transfer(&shape, StepModelType::ManifoldSolidBrep);
    eprintln!("transfer status: {tr:?}");
    if tr != ReturnStatus::RetDone {
        eprintln!("FAIL: transfer did not complete");
        std::process::exit(1);
    }

    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let _ = std::fs::create_dir_all(&out_dir);
    let actor_path: PathBuf = out_dir.join("actor_writectx_box_actor.stp");
    let wr = writer.write(&actor_path);
    eprintln!("write status: {wr:?} path={}", actor_path.display());
    if wr != ReturnStatus::RetDone {
        eprintln!("FAIL: WriteFile did not complete");
        std::process::exit(1);
    }
    let actor = std::fs::read_to_string(&actor_path).unwrap_or_default();
    if actor.is_empty() {
        eprintln!("FAIL: empty ActorWrite file");
        std::process::exit(1);
    }

    let ha = type_hist(&actor);
    let hw = type_hist(&writectx);

    let mut keys: BTreeMap<String, ()> = BTreeMap::new();
    for k in ha.keys().chain(hw.keys()) {
        keys.insert(k.clone(), ());
    }

    println!("=== type histogram (ActorWrite | WriteCtx | delta) ===");
    let mut bad = 0usize;
    let mut mismatches = 0usize;
    for k in keys.keys() {
        let a = *ha.get(k).unwrap_or(&0);
        let w = *hw.get(k).unwrap_or(&0);
        let mark = if a == w { " " } else { "*" };
        if a != w {
            mismatches += 1;
            bad += 1;
        }
        println!("{mark} {k}: {a} | {w} | {:+}", a as i64 - w as i64);
    }
    println!("mismatch_types={mismatches}");
    println!(
        "actor_ents={} writectx_ents={}",
        ha.values().sum::<usize>(),
        hw.values().sum::<usize>()
    );

    let ea = entity_map(&actor);
    let ew = entity_map(&writectx);

    println!("=== OwnParams arg/ref schemas ===");
    for ty in [
        "EDGE_CURVE",
        "ORIENTED_EDGE",
        "EDGE_LOOP",
        "FACE_BOUND",
        "ADVANCED_FACE",
        "PLANE",
        "AXIS2_PLACEMENT_3D",
        "LINE",
        "VECTOR",
        "VERTEX_POINT",
        "CLOSED_SHELL",
        "MANIFOLD_SOLID_BREP",
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
    ] {
        let sa: Vec<String> = entities_of_type(&ea, ty)
            .into_iter()
            .map(|(_, b)| schema_of(b, &ea))
            .collect();
        let sw: Vec<String> = entities_of_type(&ew, ty)
            .into_iter()
            .map(|(_, b)| schema_of(b, &ew))
            .collect();
        compare_sorted(&format!("{ty} schema"), &sa, &sw, &mut bad);
    }

    println!("=== OwnParams geometry bags ===");
    compare_sorted(
        "CARTESIAN_POINT coords",
        &coord_bag(&ea, "CARTESIAN_POINT"),
        &coord_bag(&ew, "CARTESIAN_POINT"),
        &mut bad,
    );
    compare_sorted(
        "DIRECTION coords",
        &coord_bag(&ea, "DIRECTION"),
        &coord_bag(&ew, "DIRECTION"),
        &mut bad,
    );
    compare_sorted("AXIS2 placements", &axis2_bag(&ea), &axis2_bag(&ew), &mut bad);
    compare_sorted("ADVANCED_FACE", &face_bag(&ea), &face_bag(&ew), &mut bad);
    compare_sorted("EDGE_CURVE", &edge_bag(&ea), &edge_bag(&ew), &mut bad);

    let ctx_path = out_dir.join("actor_writectx_box_ctx.stp");
    let _ = std::fs::write(&ctx_path, &writectx);
    println!("wrote {} and {}", actor_path.display(), ctx_path.display());

    if bad > 0 {
        eprintln!("FAIL bad={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}
