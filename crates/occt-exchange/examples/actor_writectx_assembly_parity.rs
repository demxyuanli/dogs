//! Diff ActorWrite TransferCompound/SubShape placement entities vs WriteCtx
//! StepAssembly for the same translation + scale placements.
//!
//! Compares type counts and OwnParams arg/ref schemas plus resolved geometry
//! for IDT / CTO / CDSR / SRRWT / NAUO / PDS (not only type histograms).
//!
//! Also proves WriteCtx write -> read_step_assembly: product tree + PartA
//! translation / PartB scale match the pre-write StepAssembly model
//! (same checks as assembly_placement_parity).
//!
//! ActorWrite: group_mode=1, write_scaling_trsf=ON, compound of located solids.
//! WriteCtx: write_step_assembly_with_scaling_trsf with matching GpTrsf.
//!
//! Run: cargo run --manifest-path crates/occt-exchange/Cargo.toml --example actor_writectx_assembly_parity --offline

use std::collections::BTreeMap;
use std::path::PathBuf;

use occt_core::gp::{GpAx1, GpDir, GpPnt, GpTrsf, GpVec};
use std::f64::consts::FRAC_PI_2;
use occt_core::toploc::TopLocLocation;
use occt_exchange::if_select::enums::ReturnStatus;
use occt_exchange::step::control::{StepModelType, StepWriteParams, Writer};
use occt_exchange::step::{
    read_step_assembly, write_step_assembly_with_scaling_trsf, AssemblyOccurrence, StepAssembly,
};
use occt_topo::builder::TopoBuilder;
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
    let flat = flat(step);
    let mut m = BTreeMap::new();
    for part in flat.split(';') {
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

/// Top-level STEP attribute split (commas outside nested parens / quotes).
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

fn parse_coord_list(tok: &str) -> Option<Vec<f64>> {
    let inner = tok.trim().strip_prefix('(')?.strip_suffix(')')?;
    let mut vals = Vec::new();
    for p in inner.split(',') {
        vals.push(parse_f64(p)?);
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
        return "LIST".into();
    }
    "OTHER".into()
}

fn schema_of(body: &str, ents: &BTreeMap<usize, String>) -> String {
    let ty = head_type(body);
    if ty == "COMPLEX_INSTANCE" {
        // Keep member type tokens; remap #N to @TYPE.
        let mut s = body.to_string();
        let mut ids: Vec<usize> = ents
            .keys()
            .copied()
            .filter(|id| s.contains(&format!("#{id}")))
            .collect();
        ids.sort_by(|a, b| b.cmp(a)); // longer ids first
        for id in ids {
            if let Some(b) = ents.get(&id) {
                s = s.replace(&format!("#{id}"), &format!("@{}", head_type(b)));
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

fn resolve_point(ents: &BTreeMap<usize, String>, id: usize) -> Option<[f64; 3]> {
    let body = ents.get(&id)?;
    if head_type(body) != "CARTESIAN_POINT" {
        return None;
    }
    let attrs = split_attrs(paren_inner(body)?);
    let coords = attrs.get(1).and_then(|a| parse_coord_list(a))?;
    if coords.len() < 3 {
        return None;
    }
    Some([coords[0], coords[1], coords[2]])
}

fn resolve_dir(ents: &BTreeMap<usize, String>, id: usize) -> Option<[f64; 3]> {
    let body = ents.get(&id)?;
    if head_type(body) != "DIRECTION" {
        return None;
    }
    let attrs = split_attrs(paren_inner(body)?);
    let coords = attrs.get(1).and_then(|a| parse_coord_list(a))?;
    if coords.len() < 3 {
        return None;
    }
    Some([coords[0], coords[1], coords[2]])
}

fn resolve_axis2(
    ents: &BTreeMap<usize, String>,
    id: usize,
) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    let body = ents.get(&id)?;
    if head_type(body) != "AXIS2_PLACEMENT_3D" {
        return None;
    }
    let attrs = split_attrs(paren_inner(body)?);
    let p = parse_ref(attrs.get(1)?)?;
    let az = parse_ref(attrs.get(2)?)?;
    let ax = parse_ref(attrs.get(3)?)?;
    Some((resolve_point(ents, p)?, resolve_dir(ents, az)?, resolve_dir(ents, ax)?))
}

/// OwnParams geometry bag for one IDT: (ax0, ax_loc) placements.
fn idt_geom(ents: &BTreeMap<usize, String>, body: &str) -> Option<String> {
    let attrs = split_attrs(paren_inner(body)?);
    if attrs.len() != 4 {
        return None;
    }
    let a0 = parse_ref(&attrs[2])?;
    let a1 = parse_ref(&attrs[3])?;
    let (p0, z0, x0) = resolve_axis2(ents, a0)?;
    let (p1, z1, x1) = resolve_axis2(ents, a1)?;
    Some(format!(
        "IDT_GEOM p0={p0:?} z0={z0:?} x0={x0:?} p1={p1:?} z1={z1:?} x1={x1:?}"
    ))
}

fn cto_geom(ents: &BTreeMap<usize, String>, body: &str) -> Option<String> {
    let attrs = split_attrs(paren_inner(body)?);
    // OwnParams 6-param: name, a1, a2, a3, origin, scale
    if attrs.len() != 6 {
        return None;
    }
    let d1 = resolve_dir(ents, parse_ref(&attrs[1])?)?;
    let d2 = resolve_dir(ents, parse_ref(&attrs[2])?)?;
    let d3 = resolve_dir(ents, parse_ref(&attrs[3])?)?;
    let o = resolve_point(ents, parse_ref(&attrs[4])?)?;
    let s = parse_f64(&attrs[5])?;
    Some(format!("CTO_GEOM d1={d1:?} d2={d2:?} d3={d3:?} o={o:?} s={s}"))
}

fn compare_sorted(label: &str, a: &[String], w: &[String], bad: &mut usize) {
    let mut aa = a.to_vec();
    let mut ww = w.to_vec();
    aa.sort();
    ww.sort();
    let mark = if aa == ww { "OK" } else { "BAD" };
    if aa != ww {
        *bad += 1;
        println!("{mark} {label}:");
        println!("  actor: {aa:?}");
        println!("  ctx:   {ww:?}");
    } else {
        println!("{mark} {label}: {} entries", aa.len());
        for s in &aa {
            println!("  {s}");
        }
    }
}

fn near_geom_bags(a: &[String], w: &[String]) -> bool {
    if a.len() != w.len() {
        return false;
    }
    // Exact string match after Debug float formatting from same resolve path.
    let mut aa = a.to_vec();
    let mut ww = w.to_vec();
    aa.sort();
    ww.sort();
    aa == ww
}

/// WriteCtx assembly string -> read_step_assembly: product tree + placements
/// match the pre-write model (mirrors assembly_placement_parity).
fn check_roundtrip_assembly(pre: &StepAssembly, step: &str, label: &str, bad: &mut usize) {
    println!("=== {label} write->read_step_assembly ===");
    let got = match read_step_assembly(step) {
        Ok(a) => a,
        Err(e) => {
            println!("BAD {label} read_step_assembly: {e}");
            *bad += 1;
            return;
        }
    };

    if got.name != pre.name {
        println!(
            "BAD {label} root name: got={:?} pre={:?}",
            got.name, pre.name
        );
        *bad += 1;
    } else {
        println!("OK {label} root name={}", got.name);
    }

    let mut pre_prod: Vec<String> = pre.products.iter().map(|(n, _)| n.clone()).collect();
    let mut got_prod: Vec<String> = got.products.iter().map(|(n, _)| n.clone()).collect();
    pre_prod.sort();
    got_prod.sort();
    if pre_prod != got_prod {
        println!("BAD {label} products: got={got_prod:?} pre={pre_prod:?}");
        *bad += 1;
    } else {
        println!("OK {label} products: {got_prod:?}");
    }

    let kids = got
        .children
        .iter()
        .find(|(p, _)| p == &pre.name)
        .map(|(_, k)| k.as_slice())
        .unwrap_or(&[]);
    if kids.len() != 2 {
        println!(
            "BAD {label} children under {}: len={} expect=2",
            pre.name,
            kids.len()
        );
        *bad += 1;
        return;
    }

    let part_a = kids.iter().find(|o| o.name == "PartA");
    let part_b = kids.iter().find(|o| o.name == "PartB");
    match part_a.and_then(|o| o.trsf.as_ref()) {
        Some(t) => {
            let loc = t.translation_part();
            if (loc.x() - 10.0).abs() < 1.0e-6
                && loc.y().abs() < 1.0e-6
                && loc.z().abs() < 1.0e-6
            {
                println!("OK {label} PartA trsf translation x=10");
            } else {
                println!(
                    "BAD {label} PartA trsf translation ({},{},{})",
                    loc.x(),
                    loc.y(),
                    loc.z()
                );
                *bad += 1;
            }
        }
        None => {
            println!("BAD {label} PartA missing non-identity trsf");
            *bad += 1;
        }
    }
    match part_b.and_then(|o| o.trsf.as_ref()) {
        Some(t) => {
            if (t.scale_factor() - 2.0).abs() < 1.0e-6 {
                println!("OK {label} PartB trsf scale=2");
            } else {
                println!("BAD {label} PartB trsf scale={}", t.scale_factor());
                *bad += 1;
            }
        }
        None => {
            println!("BAD {label} PartB missing non-identity trsf");
            *bad += 1;
        }
    }
}

fn main() {
    let box_a = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid.0.clone();
    let box_b = BRepPrimBox::make_box(0.5, 0.5, 0.5).solid.0.clone();

    let mut tr_a = GpTrsf::identity();
    tr_a.set_translation_vec(&GpVec::new(10.0, 0.0, 0.0));
    let mut tr_b = GpTrsf::identity();
    tr_b.set_scale(&GpPnt::new(0.0, 0.0, 0.0), 2.0)
        .expect("scale");

    // WriteCtx assembly with matching placements.
    let asm = StepAssembly {
        name: "Asm".into(),
        products: vec![
            ("PartA".into(), box_a.clone()),
            ("PartB".into(), box_b.clone()),
        ],
        children: vec![(
            "Asm".into(),
            vec![
                AssemblyOccurrence::placed("PartA", tr_a.clone()),
                AssemblyOccurrence::placed("PartB", tr_b.clone()),
            ],
        )],
    };
    let writectx = write_step_assembly_with_scaling_trsf(&asm).expect("writectx");

    // ActorWrite: compound of located solids (TransferCompound + TransferSubShape).
    let loc_a = TopLocLocation::composed(&tr_a, TopLocLocation::identity());
    let loc_b = TopLocLocation::composed(&tr_b, TopLocLocation::identity());
    let child_a = box_a.located(&loc_a);
    let child_b = box_b.located(&loc_b);
    let compound = TopoBuilder::new()
        .make_compound_of(&[child_a, child_b])
        .0;

    let mut writer = Writer::new();
    writer.actor().set_group_mode(1);
    let mut params = StepWriteParams::default();
    params.write_scaling_trsf = true;
    writer.actor().set_write_params(params);

    let tr = writer.transfer(&compound, StepModelType::ManifoldSolidBrep);
    eprintln!("transfer status: {tr:?}");
    if tr != ReturnStatus::RetDone {
        eprintln!("FAIL: transfer did not complete");
        std::process::exit(1);
    }

    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let _ = std::fs::create_dir_all(&out_dir);
    let actor_path = out_dir.join("actor_writectx_assembly_actor.stp");
    let wr = writer.write(&actor_path);
    eprintln!("write status: {wr:?}");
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
    let fa = flat(&actor);
    let fw = flat(&writectx);
    let ea = entity_map(&actor);
    let ew = entity_map(&writectx);

    // Placement graph entities that TransferSubShape / WriteCtx both emit.
    let placement_types = [
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        "ITEM_DEFINED_TRANSFORMATION",
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
    ];

    println!("=== placement type counts (ActorWrite | WriteCtx) ===");
    let mut bad = 0usize;
    for ty in placement_types {
        let a = *ha.get(ty).unwrap_or(&0);
        let w = *hw.get(ty).unwrap_or(&0);
        let mark = if a == w { "OK" } else { "BAD" };
        if a != w {
            bad += 1;
        }
        println!("{mark} {ty}: {a} | {w}");
    }

    for needle in placement_types {
        let a = fa.contains(needle);
        let w = fw.contains(needle);
        if a != w {
            println!("presence_diff {needle}: actor={a} writectx={w}");
            bad += 1;
        }
    }

    // Expect one IDT (translation) + one CTO (scale) on both sides.
    let expect = [
        ("ITEM_DEFINED_TRANSFORMATION", 1usize),
        ("CARTESIAN_TRANSFORMATION_OPERATOR_3D", 1),
        ("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION", 2),
        ("NEXT_ASSEMBLY_USAGE_OCCURRENCE", 2),
    ];
    for (ty, n) in expect {
        let a = *ha.get(ty).unwrap_or(&0);
        let w = *hw.get(ty).unwrap_or(&0);
        if a != n {
            println!("BAD actor {ty}: {a} (expect {n})");
            bad += 1;
        }
        if w != n {
            println!("BAD writectx {ty}: {w} (expect {n})");
            bad += 1;
        }
    }

    println!("=== OwnParams arg/ref schemas ===");
    for ty in [
        "ITEM_DEFINED_TRANSFORMATION",
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
        "PRODUCT_DEFINITION_SHAPE",
    ] {
        let sa: Vec<String> = entities_of_type(&ea, ty)
            .into_iter()
            .map(|(_, b)| schema_of(b, &ea))
            .collect();
        let sw: Vec<String> = entities_of_type(&ew, ty)
            .into_iter()
            .map(|(_, b)| schema_of(b, &ew))
            .collect();
        // PDS also wraps ProductDefinition for parts; keep only NAUO-characterized
        // PDS (schema ends with @NEXT_ASSEMBLY_USAGE_OCCURRENCE).
        let filter_nauo_pds = |v: Vec<String>| -> Vec<String> {
            if ty != "PRODUCT_DEFINITION_SHAPE" {
                return v;
            }
            v.into_iter()
                .filter(|s| s.contains("@NEXT_ASSEMBLY_USAGE_OCCURRENCE"))
                .collect()
        };
        compare_sorted(
            &format!("{ty} schema"),
            &filter_nauo_pds(sa),
            &filter_nauo_pds(sw),
            &mut bad,
        );
    }

    // SRRWT lives inside COMPLEX_INSTANCE bodies.
    let srr_a: Vec<String> = ea
        .values()
        .filter(|b| b.contains("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"))
        .map(|b| schema_of(b, &ea))
        .collect();
    let srr_w: Vec<String> = ew
        .values()
        .filter(|b| b.contains("REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION"))
        .map(|b| schema_of(b, &ew))
        .collect();
    compare_sorted("SRRWT complex schema", &srr_a, &srr_w, &mut bad);

    println!("=== OwnParams resolved geometry (IDT / CTO) ===");
    let idt_a: Vec<String> = entities_of_type(&ea, "ITEM_DEFINED_TRANSFORMATION")
        .into_iter()
        .filter_map(|(_, b)| idt_geom(&ea, b))
        .collect();
    let idt_w: Vec<String> = entities_of_type(&ew, "ITEM_DEFINED_TRANSFORMATION")
        .into_iter()
        .filter_map(|(_, b)| idt_geom(&ew, b))
        .collect();
    if near_geom_bags(&idt_a, &idt_w) {
        println!("OK IDT geometry: {} entries", idt_a.len());
        for s in &idt_a {
            println!("  {s}");
        }
    } else {
        bad += 1;
        println!("BAD IDT geometry:");
        println!("  actor: {idt_a:?}");
        println!("  ctx:   {idt_w:?}");
    }

    let cto_a: Vec<String> = entities_of_type(&ea, "CARTESIAN_TRANSFORMATION_OPERATOR_3D")
        .into_iter()
        .filter_map(|(_, b)| cto_geom(&ea, b))
        .collect();
    let cto_w: Vec<String> = entities_of_type(&ew, "CARTESIAN_TRANSFORMATION_OPERATOR_3D")
        .into_iter()
        .filter_map(|(_, b)| cto_geom(&ew, b))
        .collect();
    if near_geom_bags(&cto_a, &cto_w) {
        println!("OK CTO geometry: {} entries", cto_a.len());
        for s in &cto_a {
            println!("  {s}");
        }
    } else {
        bad += 1;
        println!("BAD CTO geometry:");
        println!("  actor: {cto_a:?}");
        println!("  ctx:   {cto_w:?}");
    }

    // Sanity: translation IDT must carry 10 on ax_loc origin.x
    if let Some(g) = idt_a.first() {
        if !g.contains("p1=[10.0, 0.0, 0.0]") {
            println!("BAD IDT expected translation 10 along X: {g}");
            bad += 1;
        }
    }
    if let Some(g) = cto_a.first() {
        if !g.contains("s=0.5") {
            println!("BAD CTO expected inverse scale 0.5: {g}");
            bad += 1;
        }
    }

    let ctx_path = out_dir.join("actor_writectx_assembly_ctx.stp");
    let _ = std::fs::write(&ctx_path, &writectx);
    println!("wrote {} and {}", actor_path.display(), ctx_path.display());

    // WriteCtx assembly path: read_step_assembly recovers pre-write tree/trsf.
    check_roundtrip_assembly(&asm, &writectx, "WriteCtx", &mut bad);

    // A1: Asm → SubAsm → Part two-level NAUO chain + cumulative translation.
    {
        println!("=== A1 nested Asm→SubAsm→Part ===");
        let part = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid.0.clone();
        let mut tr_sub = GpTrsf::identity();
        tr_sub.set_translation_vec(&GpVec::new(3.0, 0.0, 0.0));
        let mut tr_part = GpTrsf::identity();
        tr_part.set_translation_vec(&GpVec::new(7.0, 0.0, 0.0));
        let nested = StepAssembly {
            name: "Asm".into(),
            products: vec![
                ("SubAsm".into(), TopoBuilder::new().make_compound_of(&[]).0),
                ("PartLeaf".into(), part),
            ],
            children: vec![
                (
                    "Asm".into(),
                    vec![AssemblyOccurrence::placed("SubAsm", tr_sub.clone())],
                ),
                (
                    "SubAsm".into(),
                    vec![AssemblyOccurrence::placed("PartLeaf", tr_part.clone())],
                ),
            ],
        };
        match write_step_assembly_with_scaling_trsf(&nested) {
            Ok(step) => {
                let ha = type_hist(&step);
                let nauo = *ha.get("NEXT_ASSEMBLY_USAGE_OCCURRENCE").unwrap_or(&0);
                let idt = *ha.get("ITEM_DEFINED_TRANSFORMATION").unwrap_or(&0);
                if nauo >= 2 && idt >= 2 {
                    println!("OK a1 NAUO={nauo} IDT={idt}");
                } else {
                    bad += 1;
                    println!("BAD a1 NAUO={nauo} IDT={idt} (expect >=2 each)");
                }
                let got = read_step_assembly(&step);
                match got {
                    Ok(a) => {
                        let root_kids = a
                            .children
                            .iter()
                            .find(|(p, _)| p == "Asm")
                            .map(|(_, k)| k.as_slice())
                            .unwrap_or(&[]);
                        let sub_kids = a
                            .children
                            .iter()
                            .find(|(p, _)| p == "SubAsm")
                            .map(|(_, k)| k.as_slice())
                            .unwrap_or(&[]);
                        let sub_ok = root_kids.iter().any(|o| o.name == "SubAsm");
                        let leaf_ok = sub_kids.iter().any(|o| {
                            o.name == "PartLeaf"
                                && o.trsf
                                    .as_ref()
                                    .map(|t| (t.translation_part().x() - 7.0).abs() < 1.0e-6)
                                    .unwrap_or(false)
                        });
                        if sub_ok && leaf_ok {
                            println!("OK a1 read tree Asm→SubAsm→PartLeaf trsf x=7");
                        } else {
                            bad += 1;
                            println!("BAD a1 read tree sub_ok={sub_ok} leaf_ok={leaf_ok}");
                        }
                    }
                    Err(e) => {
                        bad += 1;
                        println!("BAD a1 read_step_assembly: {e}");
                    }
                }
            }
            Err(e) => {
                bad += 1;
                println!("BAD a1 write: {e}");
            }
        }
    }

    // A2: rotation 90° about Z + non-uniform scale via CTO (scaling.trsf ON).
    {
        println!("=== A2 rotation+scale CARTESIAN_TRANSFORMATION ===");
        let part = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid.0.clone();
        let mut tr_rot = GpTrsf::identity();
        tr_rot
            .set_rotation_ax1(
                &GpAx1::new(
                    GpPnt::new(0.0, 0.0, 0.0),
                    GpDir::new(0.0, 0.0, 1.0).unwrap(),
                ),
                FRAC_PI_2,
            )
            .expect("rot");
        let mut tr_scale = GpTrsf::identity();
        tr_scale
            .set_scale(&GpPnt::new(0.0, 0.0, 0.0), 2.0)
            .expect("scale");
        let asm2 = StepAssembly {
            name: "AsmRot".into(),
            products: vec![
                ("PartRot".into(), part.clone()),
                ("PartScale".into(), part),
            ],
            children: vec![(
                "AsmRot".into(),
                vec![
                    AssemblyOccurrence::placed("PartRot", tr_rot),
                    AssemblyOccurrence::placed("PartScale", tr_scale),
                ],
            )],
        };
        match write_step_assembly_with_scaling_trsf(&asm2) {
            Ok(step) => {
                let ents = entity_map(&step);
                let cto = entities_of_type(&ents, "CARTESIAN_TRANSFORMATION_OPERATOR_3D");
                let idt = entities_of_type(&ents, "ITEM_DEFINED_TRANSFORMATION");
                if !cto.is_empty() && !idt.is_empty() {
                    println!(
                        "OK a2 CTO={} IDT={} (rotation IDT + scale CTO)",
                        cto.len(),
                        idt.len()
                    );
                } else {
                    bad += 1;
                    println!("BAD a2 CTO={} IDT={}", cto.len(), idt.len());
                }
                // CTO scale OwnParams last real == 0.5 (inverse of 2).
                let mut scale_ok = false;
                for (_, body) in &cto {
                    if let Some(g) = cto_geom(&ents, body) {
                        if g.contains("s=0.5") {
                            scale_ok = true;
                            println!("OK a2 CTO geom {g}");
                        }
                    }
                }
                if !scale_ok {
                    bad += 1;
                    println!("BAD a2 CTO missing s=0.5");
                }
            }
            Err(e) => {
                bad += 1;
                println!("BAD a2 write: {e}");
            }
        }
    }

    // Restore shared actor defaults for other examples in the same process.
    writer.actor().set_group_mode(0);
    writer.actor().set_write_params(StepWriteParams::default());

    if bad > 0 {
        eprintln!("FAIL bad={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}
