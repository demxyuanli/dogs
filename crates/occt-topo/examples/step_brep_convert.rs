//! STEP <-> BREP mutual conversion using existing read/write APIs.
//!
//! Default (no args): every `data/*.step` / `*.stp` runs STEP<->BREP census
//! hops and writes `data/output/<stem>.brep`. Optional directory args (repo-
//! relative) replace `data/` — e.g. `data/occ`. Existing STEP fixtures only;
//! no new `#[test]`.
//!
//! Convert one file:
//! ```text
//! rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example step_brep_convert -- in.step out.brep
//! rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example step_brep_convert -- in.brep out.step
//! ```
//!
//! Oracle batch:
//! ```text
//! rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example step_brep_convert
//! rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example step_brep_convert -- data/occ
//! ```

use std::fs;
use std::path::{Path, PathBuf};

use occt_exchange::brep_exchange::document_shape;
use occt_exchange::step::{read_step, read_step_file, write_shape_step};
use occt_topo::abs::ShapeType;
use occt_topo::bin_tools::{read_shape_from_bytes, write_shape_to_bytes};
use occt_topo::brep_tools_io::{
    read_brep_file, read_shape_from_string, write_brep_file, write_shape_to_string,
};
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::shape_counts;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Counts {
    v: usize,
    e: usize,
    w: usize,
    f: usize,
    sh: usize,
    so: usize,
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..");

    if args.len() == 2 {
        let src = Path::new(&args[0]);
        let dst = Path::new(&args[1]);
        // File convert when the first path is not a STEP source directory.
        let src_as_dir = if src.is_dir() {
            src.to_path_buf()
        } else {
            root.join(src)
        };
        if !src_as_dir.is_dir() {
            if let Err(e) = convert_one(src, dst) {
                eprintln!("err: {e}");
                std::process::exit(1);
            }
            return;
        }
    }

    let scan_dirs: Vec<PathBuf> = if args.is_empty() {
        vec![root.join("data")]
    } else {
        args.iter()
            .map(|a| {
                let p = PathBuf::from(a);
                if p.is_dir() {
                    p
                } else {
                    root.join(a)
                }
            })
            .collect()
    };
    for d in &scan_dirs {
        if !d.is_dir() {
            eprintln!("usage: step_brep_convert [data/occ ...] | in.ext out.ext");
            eprintln!("err: not a directory: {}", d.display());
            std::process::exit(2);
        }
    }

    let out_root = root.join("data").join("output");
    let mut fails: Vec<String> = Vec::new();
    let mut ok = 0usize;
    let mut total = 0usize;

    for dir in &scan_dirs {
        let mut steps: Vec<PathBuf> = fs::read_dir(dir)
            .unwrap_or_else(|e| panic!("read {}: {e}", dir.display()))
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .filter(|p| {
                p.extension()
                    .and_then(|e| e.to_str())
                    .map(|e| e.eq_ignore_ascii_case("step") || e.eq_ignore_ascii_case("stp"))
                    .unwrap_or(false)
            })
            .collect();
        steps.sort();

        // Keep occ dumps under data/output/occ/ when scanning data/occ.
        let out_dir = if dir.ends_with("occ") {
            out_root.join("occ")
        } else {
            out_root.clone()
        };
        fs::create_dir_all(&out_dir)
            .unwrap_or_else(|e| panic!("create {}: {e}", out_dir.display()));

        for step in &steps {
            total += 1;
            let stem = step.file_stem().unwrap().to_string_lossy();
            let brep_path = out_dir.join(format!("{stem}.brep"));
            match roundtrip_one(step) {
                Ok(report) => {
                    if let Err(e) = write_brep_file(&report.shape, &brep_path) {
                        fails.push(format!("{stem}: write {}: {e}", brep_path.display()));
                        eprintln!("FAIL {stem}: write {}: {e}", brep_path.display());
                        continue;
                    }
                    if let Some(warn) = report.warn {
                        fails.push(format!("{stem}: {warn}"));
                        eprintln!("FAIL {stem}: {warn} (wrote {})", brep_path.display());
                    } else {
                        ok += 1;
                        println!("ok  {stem}: {} -> {}", report.msg, brep_path.display());
                    }
                }
                Err(e) => {
                    fails.push(format!("{stem}: {e}"));
                    eprintln!("FAIL {stem}: {e}");
                }
            }
        }
    }

    if fails.is_empty() {
        println!("STEP-BREP PASS ({ok} files, ascii+bin+step hops)");
    } else {
        eprintln!("STEP-BREP FAIL ({} of {total})", fails.len());
        for f in &fails {
            eprintln!("  {f}");
        }
        std::process::exit(1);
    }
}

fn convert_one(src: &Path, dst: &Path) -> Result<(), String> {
    let src_ext = ext_lower(src);
    let dst_ext = ext_lower(dst);
    match (src_ext.as_str(), dst_ext.as_str()) {
        ("step" | "stp", "brep") => {
            let model = read_step_file(&src.to_string_lossy())?;
            let shape = document_shape(&model).ok_or_else(|| "STEP has no shapes".to_string())?;
            write_brep_file(&shape, dst).map_err(|e| e.to_string())?;
            println!(
                "ok  {} -> {}  {}",
                src.display(),
                dst.display(),
                fmt_counts(&rust_counts(&shape))
            );
            Ok(())
        }
        ("brep", "step" | "stp") => {
            let shape = read_brep_file(src)
                .map_err(|e| e.to_string())?
                .ok_or_else(|| "BREP read returned None".to_string())?;
            let text = write_shape_step(&shape);
            fs::write(dst, text).map_err(|e| e.to_string())?;
            println!(
                "ok  {} -> {}  {}",
                src.display(),
                dst.display(),
                fmt_counts(&rust_counts(&shape))
            );
            Ok(())
        }
        ("step" | "stp", "binbrep") => {
            let model = read_step_file(&src.to_string_lossy())?;
            let shape = document_shape(&model).ok_or_else(|| "STEP has no shapes".to_string())?;
            let bytes = write_shape_to_bytes(&shape);
            fs::write(dst, bytes).map_err(|e| e.to_string())?;
            println!(
                "ok  {} -> {}  {}",
                src.display(),
                dst.display(),
                fmt_counts(&rust_counts(&shape))
            );
            Ok(())
        }
        ("binbrep", "step" | "stp") => {
            let data = fs::read(src).map_err(|e| e.to_string())?;
            let shape = read_shape_from_bytes(&data).map_err(|e| e.to_string())?;
            let text = write_shape_step(&shape);
            fs::write(dst, text).map_err(|e| e.to_string())?;
            println!(
                "ok  {} -> {}  {}",
                src.display(),
                dst.display(),
                fmt_counts(&rust_counts(&shape))
            );
            Ok(())
        }
        _ => Err(format!(
            "unsupported pair .{src_ext} -> .{dst_ext} (use step<->brep or step<->binbrep)"
        )),
    }
}

struct RoundtripReport {
    shape: TopoShape,
    msg: String,
    /// Set when STEP->BREP is green but a later hop mismatches.
    warn: Option<String>,
}

fn roundtrip_one(step: &Path) -> Result<RoundtripReport, String> {
    let model = read_step_file(&step.to_string_lossy())?;
    let shape0 = document_shape(&model).ok_or_else(|| "parsed to no shapes".to_string())?;
    let c0 = rust_counts(&shape0);

    // STEP -> ASCII BREP -> shape
    let ascii = write_shape_to_string(&shape0);
    let from_ascii = read_shape_from_string(&ascii)
        .ok_or_else(|| format!("ascii BREP Read None (write {} bytes)", ascii.len()))?;
    let ca = rust_counts(&from_ascii);
    if ca != c0 {
        return Err(format!(
            "STEP->ascii BREP census drift: {} -> {}",
            fmt_counts(&c0),
            fmt_counts(&ca)
        ));
    }

    // STEP -> binary BREP -> shape
    let bytes = write_shape_to_bytes(&shape0);
    let from_bin = read_shape_from_bytes(&bytes)
        .map_err(|e| format!("bin BREP Read: {e} (write {} bytes)", bytes.len()))?;
    let cb = rust_counts(&from_bin);
    if cb != c0 {
        return Err(format!(
            "STEP->bin BREP census drift: {} -> {}",
            fmt_counts(&c0),
            fmt_counts(&cb)
        ));
    }

    // BREP shape -> STEP -> read_step -> shape
    let step_text = write_shape_step(&from_ascii);
    let model2 = read_step(&step_text)?;
    let shape2 = document_shape(&model2).ok_or_else(|| {
        format!(
            "BREP->STEP->read empty (write {} bytes)",
            step_text.len()
        )
    })?;
    let c2 = rust_counts(&shape2);
    let msg = format!(
        "{} | ascii={} bin={} step_out={}",
        fmt_counts(&c0),
        ascii.len(),
        bytes.len(),
        step_text.len()
    );
    let warn = if c2 != c0 {
        Some(format!(
            "BREP->STEP->read census drift: {} -> {} (STEP->BREP ascii+bin OK)",
            fmt_counts(&c0),
            fmt_counts(&c2)
        ))
    } else {
        None
    };

    Ok(RoundtripReport {
        shape: shape0,
        msg,
        warn,
    })
}

fn rust_counts(shape: &TopoShape) -> Counts {
    let m = shape_counts(shape);
    let n = |t: ShapeType| m.get(&t).copied().unwrap_or(0);
    Counts {
        v: n(ShapeType::Vertex),
        e: n(ShapeType::Edge),
        w: n(ShapeType::Wire),
        f: n(ShapeType::Face),
        sh: n(ShapeType::Shell),
        so: n(ShapeType::Solid),
    }
}

fn fmt_counts(c: &Counts) -> String {
    format!(
        "V={} E={} W={} F={} SH={} SO={}",
        c.v, c.e, c.w, c.f, c.sh, c.so
    )
}

fn ext_lower(path: &Path) -> String {
    path.extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase()
}
