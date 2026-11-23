//! STEP -> OBJ gates: bbox parity, mesh-area parity and export validity over
//! the shared 23-model table (tests/common/mod.rs).
//!
//! All checks live in one test binary and share a OnceLock cache of the
//! read+exported OBJ texts, so the 23 STEP files are parsed and tessellated once
//! per run instead of once per gate.

mod common;

use std::sync::OnceLock;

use common::{
    data_dir, export, mtl_newmtl, obj_area, obj_bbox, obj_counts, obj_mtllib, obj_usemtl,
    occ_counts, occ_text, output_path, stem, write_output, MODELS,
};
use occt_core::io::obj::{read_obj_file, ObjMesh};

/// One model, read and exported once, plus its OCCT reference text.
struct Case {
    step: &'static str,
    bbox_tol: Option<f64>,
    area_tol: Option<f64>,
    obj: String,
    mtl: String,
    reference: String,
}

/// Read + export every model exactly once for the whole test binary.
///
/// Emits per-model progress on stderr: the OnceLock init is the long pole
/// (~minutes for 23 STEP files) and previously printed nothing until the first
/// gate assertion, which made a mid-run kill look like a hang with empty logs.
/// Do **not** wrap this binary in `rtk cargo test` (failures-only filters all
/// progress); use plain `cargo test --test step_obj_gates -- --nocapture`.
fn cases() -> &'static [Case] {
    static CASES: OnceLock<Vec<Case>> = OnceLock::new();
    CASES.get_or_init(|| {
        use std::io::Write;
        use std::time::Instant;
        let n = MODELS.len();
        let wall = Instant::now();
        eprintln!("[step_obj_gates] exporting {n} STEP models (shared OnceLock) ...");
        let _ = std::io::stderr().flush();
        let out: Vec<Case> = MODELS
            .iter()
            .enumerate()
            .map(|(i, m)| {
                eprint!("[step_obj_gates]   [{}/{}] {} ... ", i + 1, n, m.step);
                let _ = std::io::stderr().flush();
                let t0 = Instant::now();
                let (obj, mtl) = export(m.step);
                eprintln!("{:.1}s", t0.elapsed().as_secs_f64());
                let _ = std::io::stderr().flush();
                Case {
                    step: m.step,
                    bbox_tol: m.bbox_tol,
                    area_tol: m.area_tol,
                    obj,
                    mtl,
                    reference: occ_text(m.occ),
                }
            })
            .collect();
        eprintln!(
            "[step_obj_gates] export done in {:.1}s",
            wall.elapsed().as_secs_f64()
        );
        let _ = std::io::stderr().flush();
        out
    })
}

/// step_obj_parity: bounding box of the exported mesh vs the OCCT reference.
#[test]
fn step_obj_parity_bboxes_match_occt() {
    for c in cases() {
        let (nv, nf) = obj_counts(&c.obj);
        assert!(nv > 0 && nf > 0, "{}: degenerate OBJ v={nv} f={nf}", c.step);
        let (our_min, our_max) = obj_bbox(&c.obj).expect("our OBJ has vertices");
        let (occ_min, occ_max) = obj_bbox(&c.reference).expect("reference OBJ has vertices");
        let (ov, of) = occ_counts(&c.reference);
        eprintln!(
            "[{}] ours v={nv} f={nf} | occ v={ov} f={of} | f-ratio {:.2}",
            c.step,
            nf as f64 / of as f64
        );
        if let Some(tol) = c.bbox_tol {
            for i in 0..3 {
                assert!(
                    (our_min[i] - occ_min[i]).abs() < tol,
                    "{}: bbox min[{i}] ours={} occ={} (tol {tol})",
                    c.step, our_min[i], occ_min[i]
                );
                assert!(
                    (our_max[i] - occ_max[i]).abs() < tol,
                    "{}: bbox max[{i}] ours={} occ={} (tol {tol})",
                    c.step, our_max[i], occ_max[i]
                );
            }
        }
    }
}

/// step_obj_area: mesh surface area vs the OCCT reference.
#[test]
fn step_obj_area_matches_occt() {
    for c in cases() {
        let our = obj_area(&ObjMesh::parse(&c.obj).expect("parse our OBJ"));
        let occ = ObjMesh::parse(&c.reference).expect("parse reference OBJ");
        let occ_area = obj_area(&occ);
        let ratio = our / occ_area;
        eprintln!("[{}] our={our:.2} occ={occ_area:.2} ratio={ratio:.4}", c.step);
        if let Some(tol) = c.area_tol {
            assert!(
                (ratio - 1.0).abs() < tol,
                "{}: area ratio {ratio:.4} outside tolerance {tol} (ours {our:.2}, occ {occ_area:.2})",
                c.step
            );
        }
    }
}

/// step_to_obj: every export is a non-degenerate, finite OBJ; write it to
/// `data/output/gates/<stem>.obj` (plus its `.mtl` sidecar) and read it back
/// through the OBJ reader. The material records must be self-consistent: a
/// `mtllib` names exactly the sidecar that was written, and every `usemtl` is
/// declared by a `newmtl` (an undeclared material breaks any viewer).
#[test]
fn step_to_obj_exports_valid_obj() {
    for c in cases() {
        let (nv, nf) = obj_counts(&c.obj);
        assert!(nv > 0 && nf > 0, "{}: degenerate OBJ v={nv} f={nf}", c.step);
        let (min, max) = obj_bbox(&c.obj).expect("our OBJ has vertices");
        assert!(
            min.iter().chain(max.iter()).all(|v| v.is_finite()),
            "{}: non-finite bbox {min:?} {max:?}",
            c.step
        );
        write_output(c.step, &c.obj, &c.mtl);
        let out = output_path(c.step);
        let mesh = read_obj_file(&out.to_string_lossy())
            .unwrap_or_else(|e| panic!("round-trip {}: {e}", out.display()));
        assert!(!mesh.vertices.is_empty(), "{}: round-trip lost vertices", c.step);
        assert!(!mesh.faces.is_empty(), "{}: round-trip lost faces", c.step);

        match obj_mtllib(&c.obj) {
            Some(lib) => {
                assert_eq!(
                    lib,
                    format!("{}.mtl", stem(c.step)),
                    "{}: mtllib does not name the sidecar",
                    c.step
                );
                assert!(
                    !c.mtl.is_empty(),
                    "{}: mtllib {lib} emitted without a material library",
                    c.step
                );
                let declared = mtl_newmtl(&c.mtl);
                for used in obj_usemtl(&c.obj) {
                    assert!(
                        declared.contains(&used),
                        "{}: usemtl {used} is not declared by any newmtl ({declared:?})",
                        c.step
                    );
                }
            }
            None => assert!(
                c.mtl.is_empty(),
                "{}: material library written without a mtllib record",
                c.step
            ),
        }
    }
}

/// Regression: a full-cylinder face's UV u-domain must span the whole period.
/// The u-window comes from `BRepTools::UVBounds` (via
/// [`crate::brep_tools::uv_bounds`]); the full circle's p-curve is unwrapped
/// monotonically (u 0 -> -2pi) so `BndLib_Add2dCurve` reports the whole period
/// rather than collapsing it, and the faithful `BRepMesh_FaceDiscret` +
/// `BRepMesh_Delaun` pipeline covers the last wedge. A sampled window used to
/// reach only 7pi/4, dropping a pi/4 wedge and ~12.5% of the lateral area
/// (133.9 vs 150.8).
#[test]
fn cylinder_step_mesh_covers_full_u_period() {
    let model = occt_exchange::step::read_step_file(
        &data_dir().join("Cylinder.step").to_string_lossy(),
    )
    .unwrap_or_else(|e| panic!("read Cylinder.step: {e}"));
    let shape = &model.shapes[0].shape;
    let mesh = occt_topo::shape_mesh::mesh_shape(shape, 0.1);
    let area = occt_topo::mesh::shape_mesh_surface_area(&mesh);
    // Analytic: 2*pi*r^2 + 2*pi*r*h with r=2, h=10 -> 48pi ~ 150.80. The mesh is a
    // chord approximation of the curved lateral, so allow 2% under.
    let expect = 48.0 * std::f64::consts::PI;
    assert!(
        (area - expect).abs() / expect < 0.02,
        "cylinder mesh area {area} vs analytic {expect}"
    );
}
