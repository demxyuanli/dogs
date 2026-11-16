//! WriteCtx assembly edges with non-identity AxLoc / CTO, and
//! `read_step_assembly` CDSR/SRRWT placement round-trip.
//!
//! Run: cargo run --manifest-path crates/occt-exchange/Cargo.toml --example assembly_placement_parity --offline

use std::path::PathBuf;

use occt_core::gp::{GpPnt, GpTrsf, GpVec};
use occt_exchange::step::{
    read_step_assembly, write_step_assembly_with_scaling_trsf, AssemblyOccurrence, StepAssembly,
};
use occt_topo::primitives::BRepPrimBox;

fn main() {
    let box_a = BRepPrimBox::make_box(1.0, 1.0, 1.0).solid.0.clone();
    let box_b = BRepPrimBox::make_box(0.5, 0.5, 0.5).solid.0.clone();

    let mut tr_a = GpTrsf::identity();
    tr_a.set_translation_vec(&GpVec::new(10.0, 0.0, 0.0));

    let mut tr_b = GpTrsf::identity();
    tr_b.set_scale(&GpPnt::new(0.0, 0.0, 0.0), 2.0)
        .expect("scale");

    let asm = StepAssembly {
        name: "Asm".into(),
        products: vec![("PartA".into(), box_a), ("PartB".into(), box_b)],
        children: vec![(
            "Asm".into(),
            vec![
                AssemblyOccurrence::placed("PartA", tr_a.clone()),
                AssemblyOccurrence::placed("PartB", tr_b.clone()),
            ],
        )],
    };
    let out = write_step_assembly_with_scaling_trsf(&asm).expect("assembly write");
    let flat: String = out.chars().filter(|c| *c != '\n' && *c != '\r').collect();

    let mut bad = 0usize;
    for t in [
        "NEXT_ASSEMBLY_USAGE_OCCURRENCE",
        "ITEM_DEFINED_TRANSFORMATION",
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
        "CONTEXT_DEPENDENT_SHAPE_REPRESENTATION",
        "REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION",
    ] {
        if !flat.contains(t) {
            println!("MISSING {t}");
            bad += 1;
        } else {
            println!("OK present {t}");
        }
    }

    // Axis-pair arm: translated PartA -> IDT + non-origin AxLoc point.
    let idt_n = flat.matches("ITEM_DEFINED_TRANSFORMATION").count();
    let cto_n = flat.matches("CARTESIAN_TRANSFORMATION_OPERATOR_3D").count();
    if idt_n != 1 {
        println!("BAD ITEM_DEFINED_TRANSFORMATION count={idt_n} (expect 1)");
        bad += 1;
    } else {
        println!("OK ITEM_DEFINED_TRANSFORMATION count=1");
    }
    if cto_n != 1 {
        println!("BAD CARTESIAN_TRANSFORMATION_OPERATOR_3D count={cto_n} (expect 1)");
        bad += 1;
    } else {
        println!("OK CARTESIAN_TRANSFORMATION_OPERATOR_3D count=1");
    }
    if !flat.contains("CARTESIAN_POINT('',(10") && !flat.contains("CARTESIAN_POINT('',(1.E+01") {
        // Accept either decimal form from step_real.
        if !flat.contains("(10.") && !flat.contains("(10,") {
            println!("BAD missing translated AxLoc point near x=10");
            bad += 1;
        } else {
            println!("OK translated AxLoc coords present");
        }
    } else {
        println!("OK translated AxLoc CARTESIAN_POINT present");
    }

    // Read-back: CDSR -> SRRWT -> IDT|CTO -> GpTrsf on AssemblyOccurrence.
    let got = read_step_assembly(&out).expect("read assembly");
    let kids = got
        .children
        .iter()
        .find(|(p, _)| p == "Asm")
        .map(|(_, k)| k.as_slice())
        .unwrap_or(&[]);
    let part_a = kids.iter().find(|o| o.name == "PartA");
    let part_b = kids.iter().find(|o| o.name == "PartB");
    match part_a.and_then(|o| o.trsf.as_ref()) {
        Some(t) => {
            let loc = t.translation_part();
            if (loc.x() - 10.0).abs() < 1.0e-6
                && loc.y().abs() < 1.0e-6
                && loc.z().abs() < 1.0e-6
            {
                println!("OK PartA trsf translation x=10");
            } else {
                println!(
                    "BAD PartA trsf translation ({},{},{})",
                    loc.x(),
                    loc.y(),
                    loc.z()
                );
                bad += 1;
            }
        }
        None => {
            println!("BAD PartA missing non-identity trsf");
            bad += 1;
        }
    }
    match part_b.and_then(|o| o.trsf.as_ref()) {
        Some(t) => {
            if (t.scale_factor() - 2.0).abs() < 1.0e-6 {
                println!("OK PartB trsf scale=2");
            } else {
                println!("BAD PartB trsf scale={}", t.scale_factor());
                bad += 1;
            }
        }
        None => {
            println!("BAD PartB missing non-identity trsf");
            bad += 1;
        }
    }

    let out_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data/output");
    let _ = std::fs::create_dir_all(&out_dir);
    let path = out_dir.join("assembly_placement_parity.stp");
    let _ = std::fs::write(&path, &out);
    println!("wrote {}", path.display());

    if bad > 0 {
        eprintln!("FAIL bad={bad}");
        std::process::exit(1);
    }
    println!("PASS");
}
