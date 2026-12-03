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
use std::sync::Arc;

use occt_core::gp::{GpPnt, GpVec};
use occt_core::poly::triangulation::{Triangle, Triangulation};
use occt_topo::abs::ShapeType;
use occt_topo::bin_tools::{
    read_shape_from_bytes, write_shape_to_bytes, write_shape_to_bytes_ex, FormatVersion,
    FORMAT_VERSION_CURRENT,
};
use occt_topo::brep_builder_api::make_face_from_polygon;
use occt_topo::brep_check::Analyzer;
use occt_topo::brep_gprop_full::{surface_properties, volume_properties};
use occt_topo::brep_tool::BRepTool;
use occt_topo::brep_tools_io::{
    read_brep_file, read_shape_from_string, write_shape_to_string, write_shape_to_string_ex,
    BrepReadError,
};
use occt_topo::primitives::{
    BRepPrimBox, BRepPrimCone, BRepPrimCylinder, BRepPrimSphere, BRepPrimTorus,
};
use occt_topo::shape::{Face, TopoShape};
use occt_topo::topo_tools::{explorer_shapes, shape_counts};
use occt_topo::TopoBuilder;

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

        // Diagnostic only (stdout, not graded): dump the ASCII BREP of the shape
        // this example built, so `record_dump <file> --faceuv` can inspect its
        // pcurves. The same `DUMP_BREP` style as `DUMP_OBJ` in `modeling_gates`.
        if std::env::var_os("DUMP_BREP").is_some() {
            let path = PathBuf::from("target").join(format!("{name}-built.brep"));
            if let Some(dir) = path.parent() {
                let _ = fs::create_dir_all(dir);
            }
            let _ = fs::write(&path, write_shape_to_string(&built));
        }

        // ASCII roundtrip
        let text = write_shape_to_string(&built);
        match read_shape_from_string(&text) {
            Ok(round) => check_against_oracle(name, "ascii", &round, &o, text.len(), &mut fails),
            Err(e) => fails.push(format!("{name}/ascii: Read {e} (Write len={})", text.len())),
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
                Ok(shape) => check_against_oracle(name, "xr-ascii", &shape, &o, len, &mut fails),
                Err(e) => fails.push(format!("{name}/xr-ascii: Read {e}")),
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
                Ok(shape) => {
                    check_against_oracle(name, "xr-tri-ascii", &shape, &o, len, &mut fails)
                }
                Err(e) => fails.push(format!("{name}/xr-tri-ascii: Read {e}")),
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

        // A-04: default Write wrappers keep triangulation (OCCT WithTriangles=true).
        if tri_ascii.is_file() {
            match read_brep_file(&tri_ascii) {
                Ok(shape) => {
                    let before = faces_with_triangulation(&shape);
                    if before == 0 {
                        fails.push(format!(
                            "{name}/a04-ascii: fixture has 0 face triangulations"
                        ));
                    } else {
                        let text = write_shape_to_string(&shape);
                        match read_shape_from_string(&text) {
                            Ok(round) => {
                                let after = faces_with_triangulation(&round);
                                if after != before {
                                    fails.push(format!(
                                        "{name}/a04-ascii: default Write dropped mesh faces {before}->{after}"
                                    ));
                                } else {
                                    eprintln!(
                                        "{name}/a04-ascii: mesh faces={after} (default WithTriangles)"
                                    );
                                }
                            }
                            Err(e) => fails.push(format!("{name}/a04-ascii: Read after default Write {e}")),
                        }
                    }
                }
                Err(e) => fails.push(format!("{name}/a04-ascii: Read {e}")),
            }
        }
        if tri_bin.is_file() {
            match fs::read(&tri_bin) {
                Ok(data) => match read_shape_from_bytes(&data) {
                    Ok(shape) => {
                        let before = faces_with_triangulation(&shape);
                        if before == 0 {
                            fails.push(format!(
                                "{name}/a04-bin: fixture has 0 face triangulations"
                            ));
                        } else {
                            let bytes = write_shape_to_bytes(&shape);
                            match read_shape_from_bytes(&bytes) {
                                Ok(round) => {
                                    let after = faces_with_triangulation(&round);
                                    if after != before {
                                        fails.push(format!(
                                            "{name}/a04-bin: default Write dropped mesh faces {before}->{after}"
                                        ));
                                    } else {
                                        eprintln!(
                                            "{name}/a04-bin: mesh faces={after} (default WithTriangles)"
                                        );
                                    }
                                }
                                Err(e) => fails.push(format!("{name}/a04-bin: Read after Write {e}")),
                            }
                        }
                    }
                    Err(e) => fails.push(format!("{name}/a04-bin: Read fixture {e}")),
                },
                Err(e) => fails.push(format!("{name}/a04-bin: io {e}")),
            }
        }
    }

    // A-06: ASCII real write preserves tiny / huge magnitudes (ostream precision 17).
    {
        use occt_core::format_ostream_real;
        for &v in &[1e-30, 1e300, -2.4492935982947064e-16] {
            let s = format_ostream_real(v);
            if s.contains("0.00000000000000000") {
                fails.push(format!("a06: {v} flushed to fixed zeros ({s})"));
            }
            match s.parse::<f64>() {
                Ok(back) => {
                    let ok = if v.abs() > 1e200 {
                        (back / v - 1.0).abs() < 1e-15
                    } else {
                        (back - v).abs() <= v.abs() * 1e-15 || (back - v).abs() < 1e-45
                    };
                    if !ok {
                        fails.push(format!("a06: {v} -> {s} -> {back} roundtrip fail"));
                    }
                }
                Err(e) => fails.push(format!("a06: parse {s}: {e}")),
            }
        }
        if fails.iter().all(|f| !f.starts_with("a06:")) {
            eprintln!("a06: format_ostream_real tiny/huge roundtrip ok");
        }
    }

    // A-16: ASCII FormatNb==2 writes 4 UV reals after each CurveOnSurface
    // record (`BRepTools_ShapeSet.cxx:681-696`); Read consumes them (`:998-1007`).
    // Missing those tokens misaligns the rest of the edge geometry table.
    {
        let built = build("prim-box");
        let text = write_shape_to_string_ex(&built, false, false, 2);
        if !text.contains("CASCADE Topology V2") {
            fails.push("a16: V2 write missing CASCADE Topology V2 banner".into());
        }
        let mut uv_blocks = 0usize;
        let lines: Vec<&str> = text.lines().collect();
        let mut i = 0usize;
        while i < lines.len() {
            let t = lines[i].trim_start();
            let tag = t.split_whitespace().next();
            let is_cos = matches!(tag, Some("2") | Some("3"))
                && t.split_whitespace().count() >= 6;
            if is_cos {
                let next = lines.get(i + 1).map(|s| s.trim()).unwrap_or("");
                let nfloat = next
                    .split_whitespace()
                    .filter(|tok| tok.parse::<f64>().is_ok())
                    .count();
                if nfloat < 4 {
                    fails.push(format!(
                        "a16: COS line not followed by 4 UV reals: {t:?} / next={next:?}"
                    ));
                    break;
                }
                uv_blocks += 1;
                i += 2;
                continue;
            }
            i += 1;
        }
        if uv_blocks == 0 {
            fails.push("a16: no CurveOnSurface UV blocks in V2 write".into());
        }
        match read_shape_from_string(&text) {
            Ok(back) => {
                let a = rust_counts(&built);
                let b = rust_counts(&back);
                if a != b {
                    fails.push(format!("a16: V2 roundtrip census {a:?} vs {b:?}"));
                } else if fails.iter().all(|f| !f.starts_with("a16:")) {
                    eprintln!("a16: ASCII V2 UV Points write/read ok ({uv_blocks} blocks)");
                }
            }
            Err(e) => fails.push(format!("a16: V2 Read {e}")),
        }
    }

    // A-17: ASCII ReadGeometry uses the file banner's format_nb. V2 triangulation
    // rows omit the hasNormals flag (`BRepTools_ShapeSet.cxx:1799-1808`); reading
    // them with a stale default of 3 consumes the deflection as hasNormals and
    // shifts every subsequent token.
    {
        let mut tri = Triangulation::new(
            vec![
                GpPnt::new(0.0, 0.0, 0.0),
                GpPnt::new(1.0, 0.0, 0.0),
                GpPnt::new(0.0, 1.0, 0.0),
            ],
            vec![Triangle::new(0, 1, 2)],
        );
        tri.set_deflection(0.1);
        let face = TopoBuilder::new().make_face_from_triangulation(Arc::new(tri));
        let text = write_shape_to_string_ex(&face.0, true, false, 2);
        // Avoid matching the "Triangulations" substring inside PolygonOnTriangulation.
        let mut tri_hdr = None;
        let mut tri_row = None;
        let mut lines = text.lines();
        while let Some(line) = lines.next() {
            if line.starts_with("Triangulations ") {
                tri_hdr = Some(line);
                tri_row = lines.next().map(|s| s.to_string());
                break;
            }
        }
        if tri_hdr.is_none() {
            fails.push("a17: V2 write missing Triangulations table".into());
        } else if let Some(row) = tri_row {
            // V2: nbNodes nbTriangles hasUV deflection → 4 tokens.
            // V3 inserts hasNormals between hasUV and deflection → 5.
            let n = row.split_whitespace().count();
            if n != 4 {
                fails.push(format!(
                    "a17: V2 triangulation header row token count {n} want 4 ({row:?})"
                ));
            }
        } else {
            fails.push("a17: Triangulations section has no data row".into());
        }
        match read_shape_from_string(&text) {
            Ok(back) => {
                let faces = explorer_shapes(&back, ShapeType::Face);
                match faces.first().and_then(|f| BRepTool::face_triangulation(&Face(f.clone()))) {
                    Some(got) if got.nb_triangles() == 1 && got.nb_nodes() == 3 => {
                        if fails.iter().all(|f| !f.starts_with("a17:")) {
                            eprintln!("a17: ASCII V2 triangulation Read uses file format_nb ok");
                        }
                    }
                    Some(got) => fails.push(format!(
                        "a17: V2 roundtrip tri nodes={} tris={}",
                        got.nb_nodes(),
                        got.nb_triangles()
                    )),
                    None => fails.push("a17: V2 Read lost face triangulation".into()),
                }
            }
            Err(e) => fails.push(format!("a17: V2 triangulation Read {e}")),
        }
    }

    // A-18: failed/null ReadCurve still occupies a 1-based slot so later indices
    // stay aligned (`GeomTools_CurveSet.cxx:974-975` unconditional Add).
    {
        use occt_geom::geom_tools::CurveSet;
        // Slot 1 = unknown type 0 (null); slot 2 = LINE origin+dir.
        let input = "Curves 2\n0\n1 0 0 0 1 0 0\n";
        let mut set = CurveSet::new();
        set.read(input);
        if set.extent() != 2 {
            fails.push(format!("a18: extent {} want 2 after null+line", set.extent()));
        } else if set.curve(1).is_some() {
            fails.push("a18: slot 1 should be null".into());
        } else if set.curve(2).is_none() {
            fails.push("a18: slot 2 LINE missing (index shifted?)".into());
        } else if fails.iter().all(|f| !f.starts_with("a18:")) {
            eprintln!("a18: ASCII geom null slot preserves 1-based index ok");
        }
    }

    // A-08: unknown DynamicType must not silently write tag 0.
    // Binary: `BinTools_CurveSet.cxx:307-309` throws — port panics.
    // ASCII compact: default UndefinedTypeHandler writes to cout only.
    {
        use occt_geom::curve::Curve;
        use occt_geom::geom_tools::print_curve;
        use occt_topo::bin_tools::{write_curve, BinOStream};
        use std::panic::{catch_unwind, AssertUnwindSafe};

        struct UnknownCurve;
        impl Curve for UnknownCurve {
            fn d0(&self, _: f64) -> GpPnt {
                GpPnt::new(0.0, 0.0, 0.0)
            }
            fn d1(&self, _: f64) -> (GpPnt, GpVec) {
                (self.d0(0.0), GpVec::zero())
            }
            fn d2(&self, _: f64) -> (GpPnt, GpVec, GpVec) {
                (self.d0(0.0), GpVec::zero(), GpVec::zero())
            }
            fn first_parameter(&self) -> f64 {
                0.0
            }
            fn last_parameter(&self) -> f64 {
                1.0
            }
            fn continuity(&self) -> u8 {
                0
            }
            fn transform(&mut self, _: &occt_core::gp::GpTrsf) {}
            fn reverse(&mut self) {}
            fn clone_dyn(&self) -> Box<dyn Curve> {
                Box::new(UnknownCurve)
            }
        }

        let mut out = BinOStream::new();
        let prev_hook = std::panic::take_hook();
        std::panic::set_hook(Box::new(|_| {}));
        let panicked = catch_unwind(AssertUnwindSafe(|| {
            write_curve(&UnknownCurve, &mut out);
        }))
        .is_err();
        std::panic::set_hook(prev_hook);
        if !panicked {
            fails.push("a08: binary write_curve unknown type did not throw".into());
        } else if !out.into_vec().is_empty() {
            fails.push("a08: binary unknown wrote bytes before throw (want empty)".into());
        }

        let mut ascii = String::new();
        print_curve(&UnknownCurve, &mut ascii, true);
        if ascii.contains('0') || !ascii.is_empty() {
            fails.push(format!(
                "a08: ASCII compact unknown must not write stream tokens ({ascii:?})"
            ));
        }
        if fails.iter().all(|f| !f.starts_with("a08:")) {
            eprintln!("a08: unknown type binary throw + ASCII handler no tag 0 ok");
        }
    }

    // A-20: zero-length direction → null slot, not a silent unit-X substitute.
    {
        use occt_geom::geom_tools::{read_curve, CurveSet};
        let mut toks = ["1", "0", "0", "0", "0", "0", "0"]
            .into_iter()
            .map(str::to_string);
        // LINE + origin + zero dir.
        if read_curve(&mut toks).is_some() {
            fails.push("a20: zero dir LINE must return None".into());
        }
        let mut set = CurveSet::new();
        set.read("Curves 2\n1 0 0 0 0 0 0\n1 0 0 0 1 0 0\n");
        if set.extent() != 2 {
            fails.push(format!("a20: extent {} want 2", set.extent()));
        } else if set.curve(1).is_some() {
            fails.push("a20: slot 1 zero-dir should be null".into());
        } else if set.curve(2).is_none() {
            fails.push("a20: slot 2 valid LINE shifted".into());
        } else if fails.iter().all(|f| !f.starts_with("a20:")) {
            eprintln!("a20: illegal dir → null slot (no silent default axis) ok");
        }
    }

    // A-15: ASCII Read returns distinguishable BrepReadError; no silent last-shape
    // fallback when the root ref is missing (`BRepTools.cxx:621-629`).
    {
        match read_shape_from_string("") {
            Err(BrepReadError::EmptyInput) => {}
            other => fails.push(format!("a15: empty input want EmptyInput got {other:?}")),
        }
        match read_shape_from_string("not-a-brep\n") {
            Err(BrepReadError::MissingVersionOrShapes) => {}
            other => fails.push(format!(
                "a15: junk banner want MissingVersionOrShapes got {other:?}"
            )),
        }
        // Valid ShapeSet body (box) with the trailing root-ref line stripped.
        let full = write_shape_to_string(&build("prim-box"));
        let no_root = {
            let mut lines: Vec<&str> = full.lines().collect();
            while lines
                .last()
                .map(|l| l.trim().is_empty())
                .unwrap_or(false)
            {
                lines.pop();
            }
            if !lines.is_empty() {
                lines.pop();
            }
            let mut s = lines.join("\n");
            s.push('\n');
            s
        };
        match read_shape_from_string(&no_root) {
            Err(BrepReadError::MissingRootRef) => {}
            Ok(_) => fails.push(
                "a15: missing root ref must not fall back to last shape".into(),
            ),
            other => fails.push(format!("a15: missing root want MissingRootRef got {other:?}")),
        }
        if fails.iter().all(|f| !f.starts_with("a15:")) {
            eprintln!("a15: BrepReadError distinguishes empty/banner/root-ref ok");
        }
    }

    // S-03: LocationSet Write emits FirstPower from LocNode (not always 1).
    {
        use occt_core::gp::{GpTrsf, GpVec};
        use occt_core::toploc::{LocationSet, TopLocLocation};
        let mut t = GpTrsf::identity();
        t.set_translation_vec(&GpVec::new(1.0, 0.0, 0.0));
        let elem = TopLocLocation::composed(&t, TopLocLocation::identity());
        let powered = elem.powered(2);
        let mut set = LocationSet::new();
        set.add(&powered);
        let mut out = String::new();
        set.write(&mut out);
        // Compact form: elementary L1 + complex "2  1 2  0".
        let has_power2 = out.split_whitespace().collect::<Vec<_>>().windows(3).any(|w| {
            w[0] == "2" && w[1] == "1" && w[2] == "2"
        });
        if powered.first_power() != 2 {
            fails.push(format!(
                "s03: powered(2).first_power={} want 2",
                powered.first_power()
            ));
        } else if !has_power2 {
            fails.push(format!("s03: Write missing Power=2 tokens (out={out:?})"));
        } else {
            let mut back = LocationSet::new();
            back.read(&out);
            if back.extent() < 2 || back.location(2).first_power() != 2 {
                fails.push(format!(
                    "s03: Read back first_power={} extent={}",
                    back.location(2).first_power(),
                    back.extent()
                ));
            } else if fails.iter().all(|f| !f.starts_with("s03:")) {
                eprintln!("s03: LocationSet Power=2 Read/Write fidelity ok");
            }
        }
    }

    // A-19: binary V2/V3 write real UV endpoints (`BinTools_ShapeSet.cxx:708-728`),
    // not four zeros. Cylinder lateral pcurves use U in [0, 2pi]; that magnitude
    // is absent from the 3D curve table of a r=1 cylinder, so a 2pi f64 in the
    // stream means UV was evaluated rather than zero-filled.
    {
        let built = build("prim-cylinder");
        let bytes = write_shape_to_bytes_ex(&built, false, false, FormatVersion::V3.as_i32());
        let two_pi = std::f64::consts::TAU.to_ne_bytes();
        let has_tau = bytes.windows(8).any(|w| w == two_pi);
        if !has_tau {
            // Also accept -2pi (unwrapped seam) or 2pi within 1 ulp of print.
            let neg = (-std::f64::consts::TAU).to_ne_bytes();
            if !bytes.windows(8).any(|w| w == neg) {
                fails.push(
                    "a19: V3 binary missing ±2pi UV (still writing 0,0,0,0 on pcurves?)"
                        .into(),
                );
            }
        }
        match read_shape_from_bytes(&bytes) {
            Ok(back) => {
                let a = rust_counts(&built);
                let b = rust_counts(&back);
                if a != b {
                    fails.push(format!("a19: V3 binary roundtrip census {a:?} vs {b:?}"));
                } else if fails.iter().all(|f| !f.starts_with("a19:")) {
                    eprintln!("a19: binary V3 UV Points write/read ok");
                }
            }
            Err(e) => fails.push(format!("a19: V3 binary Read {e}")),
        }
    }

    // A-05: binary CURRENT=V4; triangulation-only + WithNormals keeps normals.
    if FORMAT_VERSION_CURRENT != FormatVersion::V4 {
        fails.push(format!(
            "a05: FORMAT_VERSION_CURRENT={:?} want V4",
            FORMAT_VERSION_CURRENT
        ));
    } else {
        let mut tri = Triangulation::new(
            vec![
                GpPnt::new(0.0, 0.0, 0.0),
                GpPnt::new(1.0, 0.0, 0.0),
                GpPnt::new(0.0, 1.0, 0.0),
            ],
            vec![Triangle::new(0, 1, 2)],
        );
        tri.normals = Some(vec![
            GpPnt::new(0.0, 0.0, 1.0),
            GpPnt::new(0.0, 0.0, 1.0),
            GpPnt::new(0.0, 0.0, 1.0),
        ]);
        let face = TopoBuilder::new().make_face_from_triangulation(Arc::new(tri));
        let bytes = write_shape_to_bytes_ex(&face.0, true, true, FormatVersion::V4.as_i32());
        let banner = b"Open CASCADE Topology V4";
        if !bytes.windows(banner.len()).any(|w| w == banner) {
            fails.push("a05: default/V4 write missing Topology V4 banner".into());
        }
        match read_shape_from_bytes(&bytes) {
            Ok(round) => {
                let faces = explorer_shapes(&round, ShapeType::Face);
                if let Some(f0) = faces.first() {
                    match BRepTool::face_triangulation(&Face(f0.clone())) {
                        Some(got) => match &got.normals {
                            Some(ns) if ns.len() == 3 => {
                                let z = ns[0].z();
                                if (z - 1.0).abs() > 1e-5 {
                                    fails.push(format!("a05: normal z={z} want ~1"));
                                } else {
                                    eprintln!("a05: V4+WithNormals triangulation-only normals ok");
                                }
                            }
                            _ => {
                                fails.push(
                                    "a05: normals missing after V4 WithNormals roundtrip".into(),
                                )
                            }
                        },
                        None => fails.push("a05: face triangulation missing after Read".into()),
                    }
                } else {
                    fails.push("a05: Read returned no face".into());
                }
            }
            Err(e) => fails.push(format!("a05: Read after V4 Write: {e}")),
        }
    }

    if fails.is_empty() {
        eprintln!("G0-RT PASS ascii+bin ({} models)", MODELS.len());
        if xr_seen > 0 {
            eprintln!("G0-XR PASS ({} fixture reads)", xr_seen);
        } else {
            eprintln!("G0-XR SKIP (no .brep/.binbrep fixtures under data/modeling)");
        }
        eprintln!("A-04 PASS default WithTriangles mesh roundtrip");
        eprintln!("A-05 PASS binary CURRENT=V4 + WithNormals");
        eprintln!("A-06 PASS ASCII ostream precision(17) reals");
    } else {
        eprintln!("G0 FAIL:\n{}", fails.join("\n"));
        std::process::exit(1);
    }
}

fn faces_with_triangulation(shape: &TopoShape) -> usize {
    explorer_shapes(shape, ShapeType::Face)
        .into_iter()
        .filter(|f| BRepTool::face_triangulation(&Face(f.clone())).is_some())
        .count()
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
