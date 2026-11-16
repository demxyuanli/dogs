//! Diff WriteCtx assembly scaffolding type histogram against a single-shape
//! WriteCtx MakeSDR baseline (same Part/ContextTool branch).
//!
//! Run: cargo run --manifest-path crates/occt-exchange/Cargo.toml --example assembly_scaffold_parity --offline

use std::collections::BTreeMap;
use std::path::PathBuf;

use occt_exchange::step::{write_shape_step, write_step_assembly, StepAssembly};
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
    let box_a = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid.0.clone();
    let box_b = BRepPrimBox::make_box(0.5, 0.5, 0.5).solid.0.clone();

    let asm = StepAssembly {
        name: "Asm".into(),
        products: vec![("PartA".into(), box_a.clone()), ("PartB".into(), box_b)],
        children: vec![("Asm".into(), vec!["PartA".into(), "PartB".into()])],
    };
    let out = write_step_assembly(&asm).expect("assembly write");

    let single = write_shape_step(&box_a);

    let required = [
        "APPLICATION_CONTEXT",
        "APPLICATION_PROTOCOL_DEFINITION",
        "PRODUCT_RELATED_PRODUCT_CATEGORY",
        "SI_UNIT",
        "DIMENSIONAL_EXPONENTS",
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
        "SHAPE_REPRESENTATION",
        "AXIS2_PLACEMENT_3D",
        "MANIFOLD_SOLID_BREP",
        "SHAPE_DEFINITION_REPRESENTATION",
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
        "ITEM_DEFINED_TRANSFORMATION",
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
        "PRODUCT_DEFINITION",
    ];
    // STEP physical-file lines wrap at 72 cols (OCCT StepWriter); flatten
    // before substring presence checks so mid-token wraps do not false-miss.
    let flat: String = out.chars().filter(|c| *c != '\n' && *c != '\r').collect();
    let mut missing = 0usize;
    for t in required {
        if !flat.contains(t) {
            println!("MISSING {t}");
            missing += 1;
        }
    }

    let ha = type_hist(&out);
    println!("=== assembly type counts ===");
    for (k, v) in &ha {
        println!("  {k}: {v}");
    }

    // Two parts + root SR; 2 MSB; 3 PRODUCT/PRPC; 1 APD; 2 NAUO + 2 CDSR + 2 IDT.
    let checks = [
        ("ADVANCED_BREP_SHAPE_REPRESENTATION", 2usize),
        ("SHAPE_REPRESENTATION", 1),
        ("MANIFOLD_SOLID_BREP", 2),
        ("PRODUCT", 3),
        ("PRODUCT_RELATED_PRODUCT_CATEGORY", 3),
        ("APPLICATION_PROTOCOL_DEFINITION", 1),
        ("NEXT_ASSEMBLY_USAGE_OCCURRENCE", 2),
        ("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION", 2),
        ("ITEM_DEFINED_TRANSFORMATION", 2),
        ("SI_UNIT", 2),
    ];
    let mut bad = 0usize;
    for (ty, expect) in checks {
        let got = *ha.get(ty).unwrap_or(&0);
        let mark = if got == expect { "OK" } else { "BAD" };
        if got != expect {
            bad += 1;
        }
        println!("{mark} {ty}: {got} (expect {expect})");
    }

    // ShapeRep items include default_axis: assembly AXIS2 count >= single + parts' planes.
    let single_ax = *type_hist(&single).get("AXIS2_PLACEMENT_3D").unwrap_or(&0);
    let asm_ax = *ha.get("AXIS2_PLACEMENT_3D").unwrap_or(&0);
    // PartA mirrors single (7 axes); PartB same size class (7); total 14.
    println!("AXIS2 single={single_ax} assembly={asm_ax}");

    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let _ = std::fs::create_dir_all(&out_dir);
    let path = out_dir.join("assembly_scaffold_parity.stp");
    let _ = std::fs::write(&path, &out);
    println!("wrote {}", path.display());

    if missing > 0 || bad > 0 {
        eprintln!("FAIL missing={missing} bad_counts={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}
