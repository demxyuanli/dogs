//! G0-RT: build modeling prims → ASCII / binary `.brep` Write → Read → L1/L2 vs
//! `data/modeling/*.txt` (same observables as `modeling_gates`, no new `#[test]`).
//!
//! G0-XR (when fixtures exist): Read OCCT `modeling_probe` dumps
//! `data/modeling/<prim>.brep` / `<prim>.binbrep` and WithTriangles variants
//! `<prim>.tri.brep` / `<prim>.tri.binbrep` → same L1/L2.
//!
//! ```text
//! rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_g0_roundtrip
//! ```

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

use occt_core::gp::{GpPnt, GpVec};
use occt_topo::abs::ShapeType;
use occt_topo::bin_tools::{read_shape_from_bytes, write_shape_to_bytes};
use occt_topo::brep_builder_api::make_face_from_polygon;
use occt_topo::brep_check::Analyzer;
use occt_topo::brep_gprop_full::{surface_properties, volume_properties};
use occt_topo::brep_tools_io::{read_brep_file, read_shape_from_string, write_shape_to_string};
use occt_topo::primitives::{
    BRepPrimBox, BRepPrimCone, BRepPrimCylinder, BRepPrimSphere, BRepPrimTorus,
};
use occt_topo::shape::TopoShape;
use occt_topo::topo_tools::shape_counts;

const MODELS: &[&str] = &[
    "prim-box",
    "prim-cylinder",
    "prim-cone",
    "prim-sphere",
    "prim-torus",
    "prim-prism",
];

const GPROP_REL: f64 = 1e-9;
const CENTROID_ABS: f64 = 1e-7;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Counts {
    v: usize,
    e: usize,
    w: usize,
    f: usize,
    sh: usize,
    so: usize,
}

struct Oracle {
    counts: Counts,
    valid: bool,
    volume: f64,
    area: f64,
    centroid: [f64; 3],
}

fn main() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..");
    let modeling = root.join("data").join("modeling");
    let mut fails: Vec<String> = Vec::new();
    let mut xr_seen = 0usize;

    for name in MODELS {
        let o = load_oracle(&modeling.join(format!("{name}.txt")), name);
        let built = build(name);

        // ASCII roundtrip
        let text = write_shape_to_string(&built);
        match read_shape_from_string(&text) {
            Some(round) => check_against_oracle(name, "ascii", &round, &o, text.len(), &mut fails),
            None => fails.push(format!("{name}/ascii: Read returned None (Write len={})", text.len())),
        }

        // Binary roundtrip
        let bytes = write_shape_to_bytes(&built);
        match read_shape_from_bytes(&bytes) {
            Ok(round) => check_against_oracle(name, "bin", &round, &o, bytes.len(), &mut fails),
            Err(e) => fails.push(format!("{name}/bin: Read error {e} (Write len={})", bytes.len())),
        }

        // G0-XR: OCCT modeling_probe fixtures (optional until committed).
        let ascii_xr = modeling.join(format!("{name}.brep"));
        if ascii_xr.is_file() {
            xr_seen += 1;
            let len = fs::metadata(&ascii_xr).map(|m| m.len() as usize).unwrap_or(0);
            match read_brep_file(&ascii_xr) {
                Ok(Some(shape)) => check_against_oracle(name, "xr-ascii", &shape, &o, len, &mut fails),
                Ok(None) => fails.push(format!("{name}/xr-ascii: Read returned None (len={len})")),
                Err(e) => fails.push(format!("{name}/xr-ascii: io {e}")),
            }
        }
        let bin_xr = modeling.join(format!("{name}.binbrep"));
        if bin_xr.is_file() {
            xr_seen += 1;
            match fs::read(&bin_xr) {
                Ok(data) => match read_shape_from_bytes(&data) {
                    Ok(shape) => {
                        check_against_oracle(name, "xr-bin", &shape, &o, data.len(), &mut fails)
                    }
                    Err(e) => fails.push(format!("{name}/xr-bin: Read error {e} (len={})", data.len())),
                },
                Err(e) => fails.push(format!("{name}/xr-bin: io {e}")),
            }
        }

        // G0-XR-tri: WithTriangles=true OCCT dumps (mesh present; L1/L2 unchanged).
        let tri_ascii = modeling.join(format!("{name}.tri.brep"));
        if tri_ascii.is_file() {
            xr_seen += 1;
            let len = fs::metadata(&tri_ascii).map(|m| m.len() as usize).unwrap_or(0);
            match read_brep_file(&tri_ascii) {
                Ok(Some(shape)) => {
                    check_against_oracle(name, "xr-tri-ascii", &shape, &o, len, &mut fails)
                }
                Ok(None) => fails.push(format!("{name}/xr-tri-ascii: Read returned None (len={len})")),
                Err(e) => fails.push(format!("{name}/xr-tri-ascii: io {e}")),
            }
        }
        let tri_bin = modeling.join(format!("{name}.tri.binbrep"));
        if tri_bin.is_file() {
            xr_seen += 1;
            match fs::read(&tri_bin) {
                Ok(data) => match read_shape_from_bytes(&data) {
                    Ok(shape) => {
                        check_against_oracle(name, "xr-tri-bin", &shape, &o, data.len(), &mut fails)
                    }
                    Err(e) => {
                        fails.push(format!("{name}/xr-tri-bin: Read error {e} (len={})", data.len()))
                    }
                },
                Err(e) => fails.push(format!("{name}/xr-tri-bin: io {e}")),
            }
        }
    }

    if fails.is_empty() {
        eprintln!("G0-RT PASS ascii+bin ({} models)", MODELS.len());
        if xr_seen > 0 {
            eprintln!("G0-XR PASS ({} fixture reads)", xr_seen);
        } else {
            eprintln!("G0-XR SKIP (no .brep/.binbrep fixtures under data/modeling)");
        }
    } else {
        eprintln!("G0 FAIL:\n{}", fails.join("\n"));
        std::process::exit(1);
    }
}

fn check_against_oracle(
    name: &str,
    mode: &str,
    round: &TopoShape,
    o: &Oracle,
    write_len: usize,
    fails: &mut Vec<String>,
) {
    let tag = format!("{name}/{mode}");
    let c = rust_counts(round);
    if c != o.counts {
        fails.push(format!("{tag}: L1 census after RT ours {c:?} oracle {:?}", o.counts));
    }

    let valid = Analyzer::new(round.clone()).is_valid();
    if valid != o.valid {
        fails.push(format!("{tag}: L1 valid after RT ours {valid} oracle {}", o.valid));
    }

    match volume_properties(round) {
        Ok(vol) => {
            let rv = vol.mass();
            if !rel_ok(rv, o.volume, GPROP_REL) {
                fails.push(format!(
                    "{tag}: L2 volume after RT ours={rv:.12} oracle={:.12}",
                    o.volume
                ));
            }
            let c0 = vol.center();
            let d = ((c0.x() - o.centroid[0]).powi(2)
                + (c0.y() - o.centroid[1]).powi(2)
                + (c0.z() - o.centroid[2]).powi(2))
            .sqrt();
            if d > CENTROID_ABS {
                fails.push(format!(
                    "{tag}: L2 centroid after RT dist={d:.3e} oracle={:?}",
                    o.centroid
                ));
            }
        }
        Err(e) => fails.push(format!("{tag}: volume_properties after RT: {e}")),
    }

    match surface_properties(round) {
        Ok((surf, _)) => {
            let ra = surf.mass();
            if !rel_ok(ra, o.area, GPROP_REL) {
                fails.push(format!(
                    "{tag}: L2 area after RT ours={ra:.12} oracle={:.12}",
                    o.area
                ));
            }
        }
        Err(e) => fails.push(format!("{tag}: surface_properties after RT: {e}")),
    }

    eprintln!(
        "[{tag}] Write {write_len} bytes | L1 census {:?} valid={valid} | oracle {:?}",
        c, o.counts
    );
}

fn rel_ok(a: f64, b: f64, rel: f64) -> bool {
    let den = b.abs().max(1.0);
    (a - b).abs() / den <= rel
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

fn build(name: &str) -> TopoShape {
    match name {
        "prim-box" => BRepPrimBox::make_box(10.0, 10.0, 10.0).solid.0,
        "prim-cylinder" => BRepPrimCylinder::make_cylinder(2.0, 10.0).solid.0,
        "prim-cone" => BRepPrimCone::make_cone(4.0, 10.0).solid.0,
        "prim-sphere" => BRepPrimSphere::make_sphere(5.0).solid.0,
        "prim-torus" => BRepPrimTorus::make_torus(10.0, 2.0).solid.0,
        "prim-prism" => {
            let profile = [
                GpPnt::new(0.0, 0.0, 0.0),
                GpPnt::new(2.0, 0.0, 0.0),
                GpPnt::new(2.0, 3.0, 0.0),
                GpPnt::new(0.0, 3.0, 0.0),
            ];
            let face = make_face_from_polygon(&profile).expect("prim-prism profile face");
            occt_topo::brep_sweep::sweep_make_prism(&face.0, &GpVec::new(0.0, 0.0, 4.0))
                .expect("prim-prism sweep")
        }
        other => panic!("unknown model {other}"),
    }
}

fn load_oracle(path: &PathBuf, name: &str) -> Oracle {
    let text = std::fs::read_to_string(path)
        .unwrap_or_else(|e| panic!("missing oracle {}: {e}", path.display()));
    let mut counts = None;
    let mut valid = None;
    let mut volume = None;
    let mut area = None;
    let mut centroid = None;
    for line in text.lines() {
        let Some((key, rest)) = line.split_once(' ') else {
            continue;
        };
        match key {
            "COUNTS" => {
                let map: HashMap<&str, usize> = rest
                    .split_whitespace()
                    .filter_map(|t| t.split_once('='))
                    .map(|(k, v)| (k, v.parse().unwrap()))
                    .collect();
                counts = Some(Counts {
                    v: map["V"],
                    e: map["E"],
                    w: map["W"],
                    f: map["FA"],
                    sh: map["SH"],
                    so: map["SO"],
                });
            }
            "VALID" => valid = Some(rest.trim() == "1"),
            "VOLUME" => volume = Some(rest.trim().parse().unwrap()),
            "AREA" => area = Some(rest.trim().parse().unwrap()),
            "CENTROID" => {
                let v: Vec<f64> = rest.split_whitespace().map(|t| t.parse().unwrap()).collect();
                centroid = Some([v[0], v[1], v[2]]);
            }
            _ => {}
        }
    }
    Oracle {
        counts: counts.unwrap_or_else(|| panic!("{name}: no COUNTS")),
        valid: valid.unwrap_or_else(|| panic!("{name}: no VALID")),
        volume: volume.unwrap_or_else(|| panic!("{name}: no VOLUME")),
        area: area.unwrap_or_else(|| panic!("{name}: no AREA")),
        centroid: centroid.unwrap_or_else(|| panic!("{name}: no CENTROID")),
    }
}
