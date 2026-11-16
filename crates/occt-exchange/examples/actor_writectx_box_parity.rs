//! Diff ActorWrite session WriteFile vs WriteCtx on a unit box.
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
    let mut mismatches = 0usize;
    for k in keys.keys() {
        let a = *ha.get(k).unwrap_or(&0);
        let w = *hw.get(k).unwrap_or(&0);
        let mark = if a == w { " " } else { "*" };
        if a != w {
            mismatches += 1;
        }
        println!("{mark} {k}: {a} | {w} | {:+}", a as i64 - w as i64);
    }
    println!("mismatch_types={mismatches}");
    println!("actor_ents={} writectx_ents={}", ha.values().sum::<usize>(), hw.values().sum::<usize>());

    // Spot-check key geometry layouts present in both.
    for needle in [
        "CARTESIAN_POINT",
        "DIRECTION",
        "AXIS2_PLACEMENT_3D",
        "LINE",
        "PLANE",
        "ADVANCED_FACE",
        "FACE_BOUND",
        "CLOSED_SHELL",
        "MANIFOLD_SOLID_BREP",
        "SHAPE_REPRESENTATION",
        "GEOMETRIC_REPRESENTATION_CONTEXT",
        "SI_UNIT",
        "COMPLEX_INSTANCE",
    ] {
        let a = actor.contains(needle);
        let w = writectx.contains(needle);
        if a != w {
            println!("presence_diff {needle}: actor={a} writectx={w}");
        }
    }

    let ctx_path = out_dir.join("actor_writectx_box_ctx.stp");
    let _ = std::fs::write(&ctx_path, &writectx);
    println!("wrote {} and {}", actor_path.display(), ctx_path.display());
}
