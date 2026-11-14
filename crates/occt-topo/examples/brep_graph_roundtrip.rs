//! BRepGraph parity harness — TopoDS count gate from OCCT `BRepGraph_Build_Test`.
//!
//! Pipeline (matches `TKBRep/GTests/BRepGraph_Build_Test.cxx` DefCounts_MatchTopExp,
//! plus Reconstruct count roundtrip on the rebuilt root):
//!
//! ```text
//! read_step_file(data/*.step)
//!   -> document_shape
//!   -> TopExp::MapShapes unique counts (Solid/Shell/Face/Wire/Edge/Vertex)
//!   -> BRepGraph::shapes_add (Populate::Perform)
//!   -> compare graph.Topo().*.Nb() to the unique counts
//!   -> shapes_reconstruct_root
//!   -> compare MapShapes on rebuilt shape to the same unique counts
//! ```
//!
//! Run: `rtk cargo run --manifest-path crates/occt-topo/Cargo.toml --offline --example brep_graph_roundtrip`

use std::fs;
use std::path::PathBuf;

use occt_exchange::brep_exchange::document_shape;
use occt_exchange::step::read_step_file;
use occt_topology::abs::ShapeType;
use occt_topology::brep_graph::{
    validate_perform, validate_perform_with, BRepGraph, FaceId, NodeKind, ShapesAddOptions,
    ValidateOptions, ValidateSeverity,
};
use occt_topology::brep_tool::BRepTool;
use occt_topology::shape::{Edge, TopoShape};
use occt_topology::topo_tools::{explorer_shapes, map_shapes};

fn count_unique(shape: &TopoShape, ty: ShapeType) -> u32 {
    map_shapes(shape, &[ty])
        .get(&ty)
        .map(|v| v.len() as u32)
        .unwrap_or(0)
}

fn check_one(stem: &str, shape: &TopoShape) -> Result<(), String> {
    let expect = [
        (
            ShapeType::Solid,
            count_unique(shape, ShapeType::Solid),
            "solids",
        ),
        (
            ShapeType::Shell,
            count_unique(shape, ShapeType::Shell),
            "shells",
        ),
        (ShapeType::Face, count_unique(shape, ShapeType::Face), "faces"),
        (ShapeType::Wire, count_unique(shape, ShapeType::Wire), "wires"),
        (ShapeType::Edge, count_unique(shape, ShapeType::Edge), "edges"),
        (
            ShapeType::Vertex,
            count_unique(shape, ShapeType::Vertex),
            "vertices",
        ),
    ];

    let mut graph = BRepGraph::new();
    let add = graph.shapes_add(shape);
    if !add.is_ok() {
        return Err(format!(
            "Populate Failed (status={:?}); expected TopExp counts solids={} shells={} faces={} wires={} edges={} vertices={}",
            add.status,
            expect[0].1,
            expect[1].1,
            expect[2].1,
            expect[3].1,
            expect[4].1,
            expect[5].1,
        ));
    }

    let got = [
        graph.nb_solids(),
        graph.nb_shells(),
        graph.nb_faces(),
        graph.nb_wires(),
        graph.nb_edges(),
        graph.nb_vertices(),
    ];
    for (i, (_ty, exp, name)) in expect.iter().enumerate() {
        if got[i] != *exp {
            return Err(format!("{name} Nb={} != TopExp MapShapes={exp}", got[i]));
        }
    }

    let rebuilt = graph.shapes_reconstruct_root();
    if rebuilt.shape_type() == ShapeType::Shape {
        return Err(format!("{stem}: Reconstruct returned empty shape"));
    }
    let rebuilt_got = [
        count_unique(&rebuilt, ShapeType::Solid),
        count_unique(&rebuilt, ShapeType::Shell),
        count_unique(&rebuilt, ShapeType::Face),
        count_unique(&rebuilt, ShapeType::Wire),
        count_unique(&rebuilt, ShapeType::Edge),
        count_unique(&rebuilt, ShapeType::Vertex),
    ];
    for (i, (_ty, exp, name)) in expect.iter().enumerate() {
        if rebuilt_got[i] != *exp {
            return Err(format!(
                "reconstruct {name} MapShapes={} != source={exp}",
                rebuilt_got[i]
            ));
        }
    }

    // Build_Test surface-type gates for known STEP stems + degenerate parity
    // against BRep_Tool on the same source shape (STEP may differ from MakeSphere).
    check_surface_type(stem, &graph)?;
    let src_degen = count_source_degenerated(shape);
    let graph_degen = graph.nb_degenerated_edges();
    if graph_degen != src_degen {
        return Err(format!(
            "degenerated edges graph={graph_degen} != BRep_Tool source={src_degen}"
        ));
    }

    // `NaturalBound_Sphere/Cylinder/Cone/Torus_HasWiresAndEdges`.
    check_natural_bound_wires(stem, &graph)?;

    // `AddFlatten_OnEmptyGraph_BuildsFlattenedGraph`: no Solid/Shell defs,
    // Face Nb matches TopExp faces.
    check_flatten_on_empty(stem, shape, expect[2].1)?;

    // `CleanGraph_NoIssues` — Lightweight + Audit on every STEP stem.
    check_validate_clean(stem, &graph)?;

    // `RootProductIds_Box_ReturnsOneProduct` / DisableAutoProduct / Flatten unchanged.
    check_root_product(stem, shape, &graph)?;

    println!(
        "ok  {stem}  solids={} shells={} faces={} wires={} edges={} vertices={} degen={} pcurves={}",
        got[0],
        got[1],
        got[2],
        got[3],
        got[4],
        got[5],
        graph_degen,
        graph.nb_coedge_pcurves()
    );
    Ok(())
}

/// Mirrors `NaturalBound_*_HasWiresAndEdges` for primitive STEP stems.
fn check_natural_bound_wires(stem: &str, graph: &BRepGraph) -> Result<(), String> {
    if !matches!(stem, "Sphere" | "Cylinder" | "Cone" | "Torus") {
        return Ok(());
    }
    let n = graph.nb_faces();
    if n == 0 {
        return Err(format!("{stem}: NaturalBound expects >=1 face"));
    }
    for i in 0..n {
        let nb = graph.face_nb_wires(FaceId::new(i));
        if nb == 0 {
            return Err(format!(
                "{stem}: face {i} NbWires=0 (NaturalBound expects explicit wires)"
            ));
        }
    }
    if graph.nb_wires() == 0 || graph.nb_edges() == 0 || graph.nb_vertices() == 0 {
        return Err(format!(
            "{stem}: NaturalBound expects wires/edges/vertices > 0"
        ));
    }
    Ok(())
}

/// Mirrors `RootProductIds_Box_ReturnsOneProduct`,
/// `BuildOptions_DisableAutoProduct_DoesNotCreateProducts`,
/// `RootProductIds_AddFlatten_ProductCountUnchanged`.
fn check_root_product(stem: &str, shape: &TopoShape, graph: &BRepGraph) -> Result<(), String> {
    if graph.root_product_ids().len() != 1 {
        return Err(format!(
            "{stem}: RootProductIds Nb={} want 1",
            graph.root_product_ids().len()
        ));
    }
    let product = graph.root_product_ids()[0];
    let shape_root = graph.product_shape_root(product);
    if !shape_root.is_valid() {
        return Err(format!("{stem}: Product ShapeRoot invalid"));
    }
    // Cube / solid STEP: ShapeRoot is Solid.
    if count_unique(shape, ShapeType::Solid) > 0 && shape_root.kind != NodeKind::Solid {
        return Err(format!(
            "{stem}: Product ShapeRoot kind={:?} want Solid",
            shape_root.kind
        ));
    }

    let mut no_prod = BRepGraph::new();
    let add = no_prod.shapes_add_with(shape, ShapesAddOptions::without_auto_product());
    if !add.is_ok() {
        return Err(format!("{stem}: DisableAutoProduct Add Failed"));
    }
    if no_prod.nb_products() != 0 || !no_prod.root_product_ids().is_empty() {
        return Err(format!(
            "{stem}: DisableAutoProduct products={} roots={}",
            no_prod.nb_products(),
            no_prod.root_product_ids().len()
        ));
    }

    let before = graph.root_product_ids().len();
    let mut flat_after = BRepGraph::new();
    let _ = flat_after.shapes_add(shape);
    let roots_before = flat_after.root_product_ids().len();
    let _ = flat_after.shapes_add_flatten(shape);
    if flat_after.root_product_ids().len() != roots_before || roots_before != before {
        return Err(format!(
            "{stem}: Flatten changed RootProductIds {} -> {}",
            roots_before,
            flat_after.root_product_ids().len()
        ));
    }
    Ok(())
}

/// Mirrors `BRepGraph_ValidateTest.CleanGraph_NoIssues`.
fn check_validate_clean(stem: &str, graph: &BRepGraph) -> Result<(), String> {
    let light = validate_perform(graph);
    if !light.is_valid() || light.nb_issues(ValidateSeverity::Error) != 0 {
        return Err(format!(
            "{stem}: Validate Lightweight errors={}",
            light.nb_issues(ValidateSeverity::Error)
        ));
    }
    let audit = validate_perform_with(graph, ValidateOptions::audit());
    if !audit.is_valid() || audit.nb_issues(ValidateSeverity::Error) != 0 {
        let sample = audit
            .issues
            .iter()
            .filter(|i| i.severity == ValidateSeverity::Error)
            .take(3)
            .map(|i| i.description.as_str())
            .collect::<Vec<_>>()
            .join("; ");
        return Err(format!(
            "{stem}: Validate Audit errors={} ({sample})",
            audit.nb_issues(ValidateSeverity::Error)
        ));
    }
    Ok(())
}

/// Mirrors `AddFlatten_OnEmptyGraph_BuildsFlattenedGraph`.
fn check_flatten_on_empty(stem: &str, shape: &TopoShape, expect_faces: u32) -> Result<(), String> {
    let mut flat = BRepGraph::new();
    let add = flat.shapes_add_flatten(shape);
    if !add.is_ok() {
        return Err(format!("{stem}: Flatten Add Failed ({:?})", add.status));
    }
    if flat.nb_solids() != 0 {
        return Err(format!(
            "{stem}: Flatten solids Nb={} want 0",
            flat.nb_solids()
        ));
    }
    if flat.nb_shells() != 0 {
        return Err(format!(
            "{stem}: Flatten shells Nb={} want 0",
            flat.nb_shells()
        ));
    }
    if flat.nb_faces() != expect_faces {
        return Err(format!(
            "{stem}: Flatten faces Nb={} want {expect_faces}",
            flat.nb_faces()
        ));
    }
    Ok(())
}

fn count_source_degenerated(shape: &TopoShape) -> u32 {
    let mut n = 0u32;
    for s in explorer_shapes(shape, ShapeType::Edge) {
        if let Some(e) = Edge::wrap(s) {
            if BRepTool::is_degenerated(&e) {
                n += 1;
            }
        }
    }
    n
}

/// Mirrors `Sphere_SurfaceType` / `Cylinder_SurfaceType` / `Cone_SurfaceType` /
/// `Torus_SurfaceType`.
fn check_surface_type(stem: &str, graph: &BRepGraph) -> Result<(), String> {
    let want = match stem {
        "Sphere" => Some("sphere"),
        "Cylinder" => Some("cylinder"),
        "Cone" => Some("cone"),
        "Torus" => Some("torus"),
        _ => None,
    };
    let Some(kind) = want else {
        return Ok(());
    };
    let mut found = false;
    for i in 0..graph.nb_faces() {
        let Some(surf) = graph.face_surface(FaceId::new(i)) else {
            continue;
        };
        found = match kind {
            "sphere" => surf.gp_sphere().is_some(),
            "cylinder" => surf.gp_cylinder().is_some(),
            "cone" => surf.gp_cone().is_some(),
            "torus" => surf.gp_torus().is_some(),
            _ => false,
        };
        if found {
            break;
        }
    }
    if !found {
        return Err(format!("{stem}: no FaceSurfaceRep of type {kind}"));
    }
    Ok(())
}

fn main() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("..")
        .join("..");
    let data = root.join("data");
    let mut steps: Vec<PathBuf> = fs::read_dir(&data)
        .unwrap_or_else(|e| panic!("read {}: {e}", data.display()))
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

    let mut failed = 0usize;
    for step in &steps {
        let stem = step.file_stem().unwrap().to_string_lossy();
        match read_step_file(&step.to_string_lossy()) {
            Ok(model) => match document_shape(&model) {
                Some(shape) => {
                    if let Err(e) = check_one(&stem, &shape) {
                        failed += 1;
                        eprintln!("err {stem}: {e}");
                    }
                }
                None => {
                    failed += 1;
                    eprintln!("err {stem}: parsed to no shapes");
                }
            },
            Err(e) => {
                failed += 1;
                eprintln!("err {stem}: {e}");
            }
        }
    }

    if failed > 0 {
        eprintln!("brep_graph_roundtrip: {failed} failed");
        std::process::exit(1);
    }
    println!("brep_graph_roundtrip: all ok");
}
