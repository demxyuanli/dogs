//! Diff ActorWrite TransferCompound/SubShape placement entities vs WriteCtx
//! StepAssembly for the same translation + scale placements.
//!
//! ActorWrite: group_mode=1, write_scaling_trsf=ON, compound of located solids.
//! WriteCtx: write_step_assembly_with_scaling_trsf with matching GpTrsf.
//!
//! Run: cargo run --manifest-path crates/occt-exchange/Cargo.toml --example actor_writectx_assembly_parity --offline

use std::collections::BTreeMap;
use std::path::PathBuf;

use occt_core::gp::{GpPnt, GpTrsf, GpVec};
use occt_core::toploc::TopLocLocation;
use occt_exchange::if_select::enums::ReturnStatus;
use occt_exchange::step::control::{StepModelType, StepWriteParams, Writer};
use occt_exchange::step::{
    write_step_assembly_with_scaling_trsf, AssemblyOccurrence, StepAssembly,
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

    let ctx_path = out_dir.join("actor_writectx_assembly_ctx.stp");
    let _ = std::fs::write(&ctx_path, &writectx);
    println!("wrote {} and {}", actor_path.display(), ctx_path.display());

    // Restore shared actor defaults for other examples in the same process.
    writer.actor().set_group_mode(0);
    writer.actor().set_write_params(StepWriteParams::default());

    if bad > 0 {
        eprintln!("FAIL bad={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}
