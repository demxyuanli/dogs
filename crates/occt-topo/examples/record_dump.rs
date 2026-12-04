//! RECORD v1 dump of one shape, in the exact layout
//! `specs/occt_probe/modes_record.cpp` writes, so a source-level parity run is
//! a field-by-field diff of two files rather than a comparison against a model
//! produced by an external application.
//!
//!   record_dump <input.step|.stp|.iges|.igs|.brep> <out.txt> [--defl <d>] [--angle <a>] [--statuses]
//!   record_dump <input> <out.txt> --rt iges|iges1|step|brep --mid <path> [--defl ..]
//!
//! `--rt iges` writes with `write_shape_iges` (faces, mode 0) and reads the file
//! back with `read_iges_shape`. `--rt iges1` uses `write_iges_with_mode(..., 1)`.
//! `--rt step` writes with `write_step` (the input model, or a one-shape model
//! when the input is not STEP). `--rt brep` uses `write_brep_file` /
//! `read_brep_file` (triangles on, normals off, format V3). The OCCT half is
//! `occt_probe <input> --record-rt <iges|iges1|step|brep> <mid> <out.txt>`.
//!
//! Fields (see modes_record.cpp for the table):
//!   RECORD / STAGE / INPUT / TYPE / COUNTS / VALID / VOLUME / CENTROID /
//!   AREA / BBOX / FACE... / MESH / END

use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;
use std::sync::Arc;

use occt_core::gp::GpVec;
use occt_topo::brep_bnd_lib::shape_bnd_box;
use occt_topo::brep_tools_io::{read_brep_file, write_brep_file};
use occt_topo::brep_check::Analyzer;
use occt_exchange::brep_exchange::document_shape;
use occt_topo::brep_gprop_full::{surface_properties, volume_properties, volume_properties_at};
use occt_topo::brep_tool::BRepTool;
use occt_exchange::iges::{write_iges_with_mode, write_shape_iges};
use occt_exchange::iges_read::read_iges_shape;
use occt_exchange::model::BRepModel;
use occt_topo::meshing::incremental_mesh::IncrementalMesh;
use occt_topo::meshing::range_splitter::{mesh_surface_type, MeshSurfaceType};
use occt_topo::shape::{Face, TopoShape};
use occt_exchange::step::control::{StepModelType, Writer as StepControlWriter};
use occt_exchange::step::read_step_file;
use occt_topo::topo_tools::{edges_of_wire, faces_of, shape_counts, shape_occurrences, shapes_of, wires_of_face};
use occt_topo::tgeometry::GeometryRegistry;
use occt_topo::abs::ShapeType;

fn tname(t: MeshSurfaceType) -> &'static str {
    match t {
        MeshSurfaceType::Plane => "Plane",
        MeshSurfaceType::Cylinder => "Cylinder",
        MeshSurfaceType::Cone => "Cone",
        MeshSurfaceType::Sphere => "Sphere",
        MeshSurfaceType::Torus => "Torus",
        MeshSurfaceType::SurfaceOfRevolution => "Rev",
        MeshSurfaceType::SurfaceOfExtrusion => "Extr",
        MeshSurfaceType::BezierSurface => "Bezier",
        MeshSurfaceType::BSplineSurface => "BSpline",
        MeshSurfaceType::OffsetSurface => "Offset",
        MeshSurfaceType::OtherSurface => "Other",
    }
}

fn type_name(t: ShapeType) -> &'static str {
    match t {
        ShapeType::Vertex => "Vertex",
        ShapeType::Edge => "Edge",
        ShapeType::Wire => "Wire",
        ShapeType::Face => "Face",
        ShapeType::Shell => "Shell",
        ShapeType::Solid => "Solid",
        ShapeType::CompSolid => "CompSolid",
        ShapeType::Compound => "Compound",
        ShapeType::Shape => "Shape",
    }
}

fn g17(v: f64) -> String {
    if v == 0.0 {
        return "0".to_string();
    }
    format!("{v:.17e}")
}

fn bbox_text(shape: &TopoShape) -> [f64; 6] {
    match shape_bnd_box(shape).get() {
        Some((x0, x1, y0, y1, z0, z1)) => [x0, y0, z0, x1, y1, z1],
        None => [0.0; 6],
    }
}

fn render(
    shape: &TopoShape,
    stage: &str,
    input: &str,
    out: &PathBuf,
    defl: f64,
    ang: f64,
    statuses: bool,
    facemesh: bool,
    facevol: bool,
    face_edges: Option<usize>,
    face_edges_all: &[usize],
    lack_rep: bool,
) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str("RECORD v1\n");
    s.push_str(&format!("STAGE {stage}\n"));
    s.push_str(&format!("INPUT {input}\n"));
    s.push_str(&format!("TYPE {}\n", type_name(shape.shape_type())));

    // `TopExp::MapShapes` counts the root when its type matches, and the port's
    // own census (`all_subshapes`) already includes it.
    let rt0 = std::time::Instant::now();
    let rmark = |tag: &str| {
        if std::env::var_os("RECORD_TIME").is_some() {
            eprintln!("RECORD_TIME render/{tag} {:.3}s", rt0.elapsed().as_secs_f64());
        }
    };
    let counts = shape_counts(shape);
    rmark("counts");
    let c = |t: ShapeType| counts.get(&t).copied().unwrap_or(0);
    s.push_str(&format!(
        "COUNTS V={} E={} W={} F={} SH={} SO={} CS={} C={}\n",
        c(ShapeType::Vertex),
        c(ShapeType::Edge),
        c(ShapeType::Wire),
        c(ShapeType::Face),
        c(ShapeType::Shell),
        c(ShapeType::Solid),
        c(ShapeType::CompSolid),
        c(ShapeType::Compound)
    ));
    // Occurrence census next to the distinct one: the gap is the sub-shape
    // sharing the shape carries, which is what a writer either reuses or
    // duplicates (see `shape_occurrences`).
    let occ = shape_occurrences(shape);
    let o = |t: ShapeType| occ.get(&t).copied().unwrap_or(0);
    s.push_str(&format!(
        "SHARING V={} E={} W={} F={} SH={} SO={} CS={} C={}\n",
        o(ShapeType::Vertex),
        o(ShapeType::Edge),
        o(ShapeType::Wire),
        o(ShapeType::Face),
        o(ShapeType::Shell),
        o(ShapeType::Solid),
        o(ShapeType::CompSolid),
        o(ShapeType::Compound)
    ));

    let analyzer = Analyzer::new(shape.clone());
    s.push_str(&format!("VALID {}\n", if analyzer.is_valid() { 1 } else { 0 }));
    rmark("analyzer");
    if statuses {
        // Diagnostic only (stdout, not the record): which sub-shape OCCT would
        // have accepted and the port rejects, and with which `BRepCheck_Status`.
        let reg = GeometryRegistry::global();
        let face_order: std::collections::HashMap<*const (), usize> = stored_faces(shape)
            .iter()
            .enumerate()
            .map(|(i, f)| (GeometryRegistry::shape_key(&f.0) as *const (), i + 1))
            .collect();
        for r in analyzer.results() {
            if r.is_valid() {
                continue;
            }
            let mut extra = String::new();
            if r.shape.shape_type() == ShapeType::Face {
                // Same six-number box the record prints for `FACE[...] bbox`,
                // so the rejected face can be found in the record.
                let f = occt_topo::shape::Face(r.shape.clone());
                let bb = shape_bnd_box(&f.0);
                extra = format!(
                    " bbox={} {} {} {} {} {}",
                    g17(bb.corner_min().x()),
                    g17(bb.corner_min().y()),
                    g17(bb.corner_min().z()),
                    g17(bb.corner_max().x()),
                    g17(bb.corner_max().y()),
                    g17(bb.corner_max().z())
                );
            }
            if r.shape.shape_type() == ShapeType::Edge {
                let e = occt_topo::shape::Edge(r.shape.clone());
                let geom = reg.edge_geom(&e);
                let c3d = reg
                    .edge_curve(&e.0)
                    .map(|c| {
                        let kind = if c.is_line() {
                            "line"
                        } else if c.gp_circ().is_some() {
                            "circle"
                        } else if c.nurbs_degree().is_some() {
                            "bspline"
                        } else {
                            "other"
                        };
                        let (f, l) = reg.edge_parameters(&e.0);
                        let d = c.d0(f).distance(&c.d0(l));
                        let (basis, s, e2) = match c.untrimmed_basis() {
                            Some((b, s, e2)) => (b, s, e2),
                            None => (c.clone(), f, l),
                        };
                        format!(
                            "{kind}(range=[{f:.6},{l:.6}] span={d:.3e} win=[{:.6},{:.6}] per={} p={:.6} bwin=[{s:.6},{e2:.6}])",
                            c.first_parameter(),
                            c.last_parameter(),
                            basis.is_periodic(),
                            basis.period()
                        )
                    })
                    .unwrap_or_else(|| "None".to_string());
                extra = format!(
                    " degenerated={} same_parameter={} same_range={} geom={} curve3d_null={} c3d={} pcurves={} reps={}",
                    reg.is_degenerated_edge(&e),
                    reg.same_parameter(&e),
                    reg.same_range(&e),
                    geom.is_some(),
                    geom.as_ref().map(|g| g.curve3d_null).unwrap_or(true),
                    c3d,
                    geom.as_ref().map(|g| g.pcurves.len()).unwrap_or(0),
                    reg.edge_pcurve_reps_with_location(&e.0)
                        .iter()
                        .map(|(s, pc, f, l, _)| format!(
                            "[surf={:p} range=({f:.9},{l:.9}) own=({:.9},{:.9})]",
                            Arc::as_ptr(s),
                            pc.first_parameter(),
                            pc.last_parameter()
                        ))
                        .collect::<Vec<_>>()
                        .join(",")
                );
            }
            let mut contexts: Vec<(String, String)> = r
                .context_results()
                .map(|(k, v)| (format!("{k:?}"), format!("{v:?}")))
                .collect();
            contexts.sort();
            let ctx = contexts
                .iter()
                .map(|(k, v)| format!("ctx={k}:{v}"))
                .collect::<Vec<_>>()
                .join(" ");
            println!(
                "INVALID type={} idx={} statuses={:?} nctx={} self_valid={}{extra} {ctx}",
                type_name(r.shape.shape_type()),
                face_order
                    .get(&(GeometryRegistry::shape_key(&r.shape) as *const ()))
                    .map(|i| i.to_string())
                    .unwrap_or_else(|| "-".to_string()),
                r.statuses,
                contexts.len(),
                r.is_valid()
            );
        }
    }

    match volume_properties(shape) {
        Ok(props) => {
            let c = props.center();
            s.push_str(&format!("VOLUME {}\n", g17(props.mass())));
            s.push_str(&format!(
                "CENTROID {} {} {}\n",
                g17(c.x()),
                g17(c.y()),
                g17(c.z())
            ));
        }
        Err(err) => {
            s.push_str("VOLUME nan\n");
            s.push_str(&format!("CENTROID nan nan nan # {err}\n"));
        }
    }
    match surface_properties(shape) {
        Ok((props, _)) => s.push_str(&format!("AREA {}\n", g17(props.mass()))),
        Err(err) => s.push_str(&format!("AREA nan # {err}\n")),
    }
    rmark("gprop_total");

    let b = bbox_text(shape);
    s.push_str(&format!(
        "BBOX {} {} {} {} {} {}\n",
        g17(b[0]),
        g17(b[1]),
        g17(b[2]),
        g17(b[3]),
        g17(b[4]),
        g17(b[5])
    ));

    // Face rows are compared as a multiset, so render then sort: traversal
    // order is not part of the record.
    let mut rows: Vec<String> = Vec::new();
    let mut row_faces: Vec<Face> = Vec::new();
    for face in faces_of(shape) {
        let ty = BRepTool::face_surface(&face)
            .as_ref()
            .map(|s| tname(mesh_surface_type(s.as_ref())))
            .unwrap_or("Other");
        let area = surface_properties(&face.0).map(|(p, _)| p.mass()).unwrap_or(f64::NAN);
        let wires = wires_of_face(&face);
        let edges: usize = wires.iter().map(|w| edges_of_wire(w).len()).sum();
        let fb = bbox_text(&face.0);
        rows.push(format!(
            "FACE type={ty} area={} wires={} edges={} bbox={} {} {} {} {} {}",
            g17(area),
            wires.len(),
            edges,
            g17(fb[0]),
            g17(fb[1]),
            g17(fb[2]),
            g17(fb[3]),
            g17(fb[4]),
            g17(fb[5])
        ));
        row_faces.push(face);
    }
    rmark("face_rows");
    // Sort rows together with their faces so `--facedges <n>` uses the same
    // index the parity diff prints (`FACE[n]`).
    let mut order: Vec<usize> = (0..rows.len()).collect();
    order.sort_by(|a, b| rows[*a].cmp(&rows[*b]));
    rows = order.iter().map(|i| rows[*i].clone()).collect();
    row_faces = order.iter().map(|i| row_faces[*i].clone()).collect();

    if let Some(idx) = face_edges {
        // Per-wire edge dump of `FACE[idx]` (stdout, not the record): the
        // wire/edge structure behind a `FACE[n] edges` STRUCT cell. `eid` is
        // `TShape::id`, so two occurrences with the same id are one edge
        // (a seam or a shared boundary); the `use` column is how many faces
        // of the shape carry that edge. `--facedges a,b,c` dumps several.
        let _ = idx;
        let mut use_count: std::collections::HashMap<u64, usize> =
            std::collections::HashMap::new();
        for f in faces_of(shape) {
            for w in wires_of_face(&f) {
                for e in edges_of_wire(&w) {
                    *use_count.entry(e.shape_id()).or_insert(0) += 1;
                }
            }
        }
        for &idx in face_edges_all {
            if idx >= row_faces.len() {
                println!("FACEDGES idx={idx} missing (n={})", row_faces.len());
                continue;
            }
            let face = &row_faces[idx];
            println!("FACEDGES idx={idx} {}", rows[idx]);
            let wires = wires_of_face(face);
            for (wi, w) in wires.iter().enumerate() {
                let we = edges_of_wire(w);
                println!(
                    "  WIRE wi={wi} closed={} edges={} ori={:?}",
                    w.is_closed() as u8,
                    we.len(),
                    w.0.orientation()
                );
                for (ei, e) in we.iter().enumerate() {
                    let curve = BRepTool::edge_curve_world(e);
                    let kind = match curve.as_ref() {
                        None => "none".to_string(),
                        Some(c) => {
                            if c.is_line() {
                                "line".to_string()
                            } else if c.gp_circ().is_some() {
                                "circle".to_string()
                            } else if c.bspline_poles().is_some() {
                                format!("bspline(np={})", c.bspline_poles().unwrap().len())
                            } else {
                                "other".to_string()
                            }
                        }
                    };
                    let (u0, u1) = BRepTool::edge_parameters(e);
                    let verts = occt_topo::topo_tools::vertices_of(&e.0);
                    let mut vend = String::new();
                    for v in &verts {
                        let p = BRepTool::vertex_point_world(v).coord;
                        vend.push_str(&format!(
                            " ({:.9},{:.9},{:.9}) vt={:.3e}",
                            p.x(),
                            p.y(),
                            p.z(),
                            BRepTool::vertex_tolerance(v)
                        ));
                    }
                    println!(
                        "    E ei={ei} eid={} use={} ori={:?} closed={} deg={} tol={:.3e} kind={kind} range=({:.12},{:.12}) verts={}",
                        e.shape_id(),
                        use_count.get(&e.shape_id()).copied().unwrap_or(0),
                        e.orientation(),
                        e.is_closed() as u8,
                        BRepTool::is_degenerated(e) as u8,
                        BRepTool::edge_tolerance(e),
                        u0,
                        u1,
                        verts.len()
                    );
                    if !vend.is_empty() {
                        println!("      v{vend}");
                    }
                    match occt_topo::boptools_2d::curve_on_surface_oriented(e, face, true) {
                        Some((c2d, f2d, l2d)) => {
                            let p1 = c2d.d0(f2d);
                            let p2 = c2d.d0(l2d);
                            let kind = if c2d.is_line() {
                                "line".to_string()
                            } else if let Some(bs) = c2d.bspline2d() {
                                format!(
                                    "bspline(deg={} np={} nk={})",
                                    bs.degree(),
                                    bs.nb_poles(),
                                    bs.distinct_knots_and_mults().1.len()
                                )
                            } else {
                                "other".to_string()
                            };
                            println!(
                                "      PC type={kind} range=({f2d:.12},{l2d:.12}) d0a=({:.9},{:.9}) d0b=({:.9},{:.9})",
                                p1.x(),
                                p1.y(),
                                p2.x(),
                                p2.y()
                            );
                            if std::env::var_os("PC_POLES").is_some() {
                                if let Some(poles) = c2d.poles2d() {
                                    for (pi, q) in poles.iter().enumerate() {
                                        println!(
                                            "        P{} ({:.17},{:.17})",
                                            pi + 1,
                                            q.x(),
                                            q.y()
                                        );
                                    }
                                }
                            }
                        }
                        None => println!("      PC null"),
                    }
                }
            }
        }
        return Ok(());
    }

    if lack_rep {
        // Per-face `ShapeAnalysis_Wire::CheckLacking` census (stdout, not the
        // record): the OCCT half is `occt_probe <input> --lackrep`. A junction
        // printed here is one `FixLacking` would try to fix, so the two files
        // show directly whether the check (not the fixer) already disagrees.
        for (idx, face) in row_faces.iter().enumerate() {
            let wires = wires_of_face(face);
            for (wi, w) in wires.iter().enumerate() {
                let nb = edges_of_wire(w).len();
                for i in 1..=nb {
                    let mut saw = occt_topo::shhealing::ShapeAnalysisWire::new();
                    saw.load(w);
                    saw.set_face(face);
                    saw.set_precision(0.0);
                    if saw.check_lacking_num(i, 0.0) {
                        println!(
                            "LACK face={idx} wi={wi} i={i} nb={nb} max2d={:.6e} max3d={:.6e}",
                            saw.max2d(),
                            saw.max3d()
                        );
                    }
                }
            }
        }
        return Ok(());
    }

    for r in &rows {
        s.push_str(r);
        s.push('\n');
    }

    if facevol {
        // Diagnostic only (stdout, not the record):
        //   BARY    -> `BRepGProp.cxx:84-119 roughBaryCenter`, the Vinert
        //              reference point (mean of every VERTEX occurrence).
        //   FACEVOL -> per-face `BRepGProp::VolumeProperties` contribution,
        //              the port half of the probe's per-face `vol=` column.
        let verts = occt_topo::topo_tools::explorer_shapes(shape, ShapeType::Vertex);
        let mut acc = [0.0f64; 3];
        let mut n = 0usize;
        for v in &verts {
            if let Some(vertex) = occt_topo::shape::Vertex::wrap(v.clone()) {
                let p = BRepTool::vertex_point_world(&vertex).coord;
                acc[0] += p.x();
                acc[1] += p.y();
                acc[2] += p.z();
                n += 1;
            }
        }
        if n > 0 {
            let k = n as f64;
            println!(
                "BARY n={n} mean=({:.17e} {:.17e} {:.17e})",
                acc[0] / k,
                acc[1] / k,
                acc[2] / k
            );
        }
        let bary = occt_core::gp::GpPnt::new(
            acc[0] / n as f64,
            acc[1] / n as f64,
            acc[2] / n as f64,
        );
        let mut vols: Vec<(f64, f64, f64, String)> = faces_of(shape)
            .iter()
            .map(|f| {
                let a = surface_properties(&f.0).map(|(p, _)| p.mass()).unwrap_or(f64::NAN);
                let v = volume_properties(&f.0).map(|p| p.mass()).unwrap_or(f64::NAN);
                let vs = volume_properties_at(&f.0, &bary)
                    .map(|p| p.mass())
                    .unwrap_or(f64::NAN);
                let (u1, u2, v1, v2) = occt_topo::brep_surface::face_uv_bounds(f);
                let surf = BRepTool::face_surface(f);
                let mut extra = format!(
                    "surf={:p} uv=({} {} {} {})",
                    surf.as_ref().map(|s| Arc::as_ptr(s) as *const ()).unwrap_or(std::ptr::null()),
                    g17(u1),
                    g17(u2),
                    g17(v1),
                    g17(v2)
                );
                if let Some(surf) = surf {
                    if let Some(pln) = surf.gp_pln() {
                        let loc = pln.location();
                        let axis = pln.axis();
                        let dir = axis.direction();
                        extra.push_str(&format!(
                            " pln=(loc {} {} {} dir {} {} {})",
                            g17(loc.x()),
                            g17(loc.y()),
                            g17(loc.z()),
                            g17(dir.x()),
                            g17(dir.y()),
                            g17(dir.z())
                        ));
                    }
                }
                (a, v, vs, extra)
            })
            .collect();
        vols.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap_or(std::cmp::Ordering::Equal));
        for (a, v, vs, extra) in &vols {
            println!(
                "FACEVOL area={} vol={} volat={} {extra}",
                g17(*a),
                g17(*v),
                g17(*vs)
            );
        }
    }

    let inc = IncrementalMesh::from_deflection(shape, defl, false, ang);
    rmark("mesh_built");
    if facemesh {
        // Diagnostic only (stdout, not the record): per-face node/triangle
        // counts + mesh-node bbox, the port half of the probe's `--mesh` list.
        let fts = inc.face_triangulations();
        for st in inc.face_stats() {
            let (mut xmin, mut ymin, mut zmin) = (f64::INFINITY, f64::INFINITY, f64::INFINITY);
            let (mut xmax, mut ymax, mut zmax) =
                (f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
            if let Some(ft) = fts.get(st.index) {
                for p in &ft.vertices {
                    xmin = xmin.min(p.x());
                    ymin = ymin.min(p.y());
                    zmin = zmin.min(p.z());
                    xmax = xmax.max(p.x());
                    ymax = ymax.max(p.y());
                    zmax = zmax.max(p.z());
                }
            }
            println!(
                "FACE idx={} type={} nodes={} triangles={} bbox=({:.9},{:.9},{:.9})-({:.9},{:.9},{:.9})",
                st.index,
                tname(st.surface),
                st.vertices,
                st.triangles,
                xmin,
                ymin,
                zmin,
                xmax,
                ymax,
                zmax
            );
        }
        println!("TOTAL faces={} nodes={} triangles={}", inc.face_stats().len(),
            inc.face_stats().iter().map(|s| s.vertices).sum::<usize>(),
            inc.face_stats().iter().map(|s| s.triangles).sum::<usize>());
        // Per-edge PolygonOnTriangulation node counts (port half of probe `--edges`).
        let mut ei = 0usize;
        for (fi, face) in faces_of(shape).into_iter().enumerate() {
            let Some(tri) = BRepTool::face_triangulation(&face) else {
                continue;
            };
            for e in occt_topo::topo_tools::explorer_shapes(
                &face.0,
                occt_topo::abs::ShapeType::Edge,
            ) {
                let edge = occt_topo::shape::Edge(e.clone());
                let n = BRepTool::polygon_on_triangulation(
                    &edge,
                    &tri,
                    face.0.location(),
                    e.orientation().is_reversed(),
                )
                .map(|p| p.nodes.len())
                .unwrap_or(0);
                println!(
                    "EDGE face={} i={} nodes={} degenerated={}",
                    fi,
                    ei,
                    n,
                    if BRepTool::is_degenerated(&edge) { 1 } else { 0 }
                );
                ei += 1;
            }
        }
    }
    let mut nv = 0usize;
    let mut nf = 0usize;
    let mut area = 0.0f64;
    for ft in inc.face_triangulations() {
        nv += ft.vertices.len();
        nf += ft.triangles.len();
        let mut face_area = 0.0f64;
        for t in &ft.triangles {
            let (Some(p1), Some(p2), Some(p3)) = (
                ft.vertices.get(t.n0),
                ft.vertices.get(t.n1),
                ft.vertices.get(t.n2),
            ) else {
                continue;
            };
            let v1 = GpVec::from_pnts(p1, p2);
            let v2 = GpVec::from_pnts(p1, p3);
            face_area += 0.5 * v1.cross_magnitude(&v2);
        }
        area += face_area;
        if std::env::var_os("MSHFACEDBG").is_some() {
            let (mut lo, mut hi) = (
                [f64::INFINITY; 3],
                [f64::NEG_INFINITY; 3],
            );
            for p in &ft.vertices {
                let c = [p.x(), p.y(), p.z()];
                for i in 0..3 {
                    lo[i] = lo[i].min(c[i]);
                    hi[i] = hi[i].max(c[i]);
                }
            }
            println!(
                "MSHFACE i={} nodes={} tris={} area={:.9} bbox=({:.6},{:.6},{:.6})-({:.6},{:.6},{:.6})",
                ft.face_index,
                ft.vertices.len(),
                ft.triangles.len(),
                face_area,
                lo[0],
                lo[1],
                lo[2],
                hi[0],
                hi[1],
                hi[2]
            );
        }
    }
    s.push_str(&format!(
        "MESH nv={nv} nf={nf} area={} defl={} angle={}\n",
        g17(area),
        g17(defl),
        g17(ang)
    ));
    rmark("mesh_totals");
    drop(inc);
    rmark("dropped_mesh");
    drop(analyzer);
    rmark("dropped_analyzer");
    s.push_str("END\n");
    rmark("write_begin");
    fs::write(out, s)?;
    rmark("write_end");
    println!("RECORD {stage} faces={} out={}", rows.len(), out.display());
    drop(rows);
    drop(row_faces);
    drop(order);
    rmark("dropped_rows");
    Ok(())
}

/// Diagnostic only (stdout, not the record): `--faceuv x0 y0 z0 x1 y1 z1`
/// picks the face whose `BRepBndLib::Add(face, box, false)` matches that box
/// (the probe's `--facepc` selector) and prints the face's
/// `BRepTools::UVBounds` plus each edge's pcurve range and 2d pcurve box, so a
/// bbox mismatch can be traced to the range that produced it.
fn face_uv_census(shape: &TopoShape, want: &[f64; 6], tol: f64, pt: Option<[f64; 6]>) {
    for (fi, face) in faces_of(shape).iter().enumerate() {
        let got = bbox_text(&face.0);
        if (0..6).any(|i| (got[i] - want[i]).abs() > tol) {
            continue;
        }
        let ty = BRepTool::face_surface(face)
            .as_ref()
            .map(|s| tname(mesh_surface_type(s.as_ref())))
            .unwrap_or("Other");
        // `--ptuv x y z preci du dv`: `ShapeAnalysis_Surface::ValueOfUV`
        // (`ShapeAnalysis_Surface.cxx:1245-1515`) for one point on this face,
        // plus the `Extrema_ExtPS` solution list it selects from.
        // The point comes in the shape's world frame (`BRep_Tool::Pnt` /
        // `BRepAdaptor_Curve` answer world coordinates), so the surface must be
        // the world one: `BRep_Tool::Surface(F, L)` answers the local surface
        // plus `L`, and using the local one projects the far-away point the
        // located solid's own offset away (Honda FACE[1482] lands ~19.5 away,
        // pinning every `Extrema_ExtPS` foot to the `ul + du` window edge).
        if let (Some([px, py, pz, preci, du, dv]), Some(s)) =
            (pt, BRepTool::face_surface_world(face))
        {
            let p = occt_core::gp::GpPnt::new(px, py, pz);
            let (uf, ul) = s.u_range();
            let (vf, vl) = s.v_range();
            println!(
                "  PTUV p=({px:.17},{py:.17},{pz:.17}) preci={preci:.17} bounds=([{uf:.17},{ul:.17}],[{vf:.17},{vl:.17}]) du=({du:.17},{dv:.17})"
            );
            {
                let ur = occt_geom::approx_same_parameter::u_resolution(s.as_ref(), preci);
                let vr = occt_geom::approx_same_parameter::v_resolution(s.as_ref(), preci);
                let flags = s.bspline_rational_flags();
                let flags = flags.map(|(u, v)| (u, v)).unwrap_or((false, false));
                println!("  PTUV ures={ur:.17e} vres={vr:.17e} rational=({},{})", flags.0, flags.1);
                println!(
                    "  PTUV closed u={} v={} periodic u={} v={}",
                    s.is_u_closed(),
                    s.is_v_closed(),
                    s.is_u_periodic(),
                    s.is_v_periodic()
                );
                if let Some(poles) = s.bspline_surface_poles() {
                    let nu = poles.len();
                    let nv = poles[0].len();
                    println!("  PTUV poles nu={nu} nv={nv}");
                    if nu >= 2 {
                        let mut dmax: f64 = 0.0;
                        let mut dmin = f64::INFINITY;
                        for j in 0..nv {
                            let d = poles[0][j].square_distance(&poles[nu - 1][j]).sqrt();
                            dmax = dmax.max(d);
                            dmin = dmin.min(d);
                        }
                        println!("  PTUV urow gap max={dmax:.17e} min={dmin:.17e}");
                    }
                    if nv >= 2 {
                        let mut dmax: f64 = 0.0;
                        let mut dmin = f64::INFINITY;
                        for i in 0..nu {
                            let d = poles[i][0].square_distance(&poles[i][nv - 1]).sqrt();
                            dmax = dmax.max(d);
                            dmin = dmin.min(d);
                        }
                        println!("  PTUV vrow gap max={dmax:.17e} min={dmin:.17e}");
                    }
                    // Per-row degeneracy: is the row `j` itself a single 3D point?
                    // A collapsed pole row must evaluate to one point for every
                    // `u`, so any spread here is what makes the row's evaluation
                    // depend on `u` at the last-bit level.
                    for &j in &[0usize, nv - 1] {
                        let mut row_max: f64 = 0.0;
                        for i in 1..nu {
                            row_max = row_max.max(poles[i][j].square_distance(&poles[0][j]).sqrt());
                        }
                        println!("  PTUV row j={j} pole_spread={row_max:.17e}");
                        if j == 0 {
                            for i in 0..nu {
                                let q = &poles[i][j];
                                println!(
                                    "  PTUV pole u{i} v0=({:.17},{:.17},{:.17})",
                                    q.x(),
                                    q.y(),
                                    q.z()
                                );
                            }
                        }
                    }
                }
            }
            // `ShapeAnalysis_Surface.cxx:1350`: `myExtPS.SetFlag(Extrema_ExtFlag_MIN)`
            // before the first `Initialize`. `Extrema_ExtPS`'s own default is
            // `Extrema_ExtFlag_MINMAX` (`Extrema_ExtPS.hxx:60`), so a bare
            // `with_window` would also run the maximum pass and, on a collapsed
            // pole row where every node sits at the same distance, report a foot
            // per node. Set the flag the way `ValueOfUV` does.
            let mut ex = occt_geom::extrema_surf::ExtPs::new();
            ex.set_flag(occt_geom::extrema_surf::ExtremaExtFlag::Min);
            ex.initialize(
                s.as_ref(),
                uf - du,
                ul + du,
                vf - dv,
                vl + dv,
                occt_core::precision::PCONFUSION,
                occt_core::precision::PCONFUSION,
            );
            ex.perform(&p);
            {
                // `ShapeAnalysis_Surface.cxx:1332-1346`: the window the real
                // `ValueOfUV` uses, `du = min(myUDelt, UResolution(preci))` with
                // `myUDelt` after `IsUClosed()` (`cxx:764`/`:786`/`:818`/`:849`).
                let sadu = occt_topo::pcurve_full::sa_u_delt(s.as_ref());
                let sadv = occt_topo::pcurve_full::sa_v_delt(s.as_ref());
                let ur = occt_geom::approx_same_parameter::u_resolution(s.as_ref(), preci);
                let vr = occt_geom::approx_same_parameter::v_resolution(s.as_ref(), preci);
                println!(
                    "  PTUV sadelt u={sadu:.17e} v={sadv:.17e} du_real={:.17e} dv_real={:.17e}",
                    sadu.min(ur),
                    sadv.min(vr)
                );
            }
            let (nbu, nbv) = ex.sample_counts();
            let (du_deg, dv_deg) = ex.iso_degenerate();
            // `IsoIsDeg(theS, myvinf, GeomAbs_IsoV, 0., 1e-9)` (`Extrema_ExtPS.cxx:248`):
            // the u-derivative maximum along the `v = myvinf` row. A collapsed
            // pole row must report ~0 here, so a non-zero value is what keeps the
            // port on the 44x44 grid while OCCT switches to 300 rows.
            {
                let (u1, u2) = (uf, ul);
                let step = (u2 - u1) / 10.0;
                let mut umax = 0.0f64;
                let mut vmax = 0.0f64;
                let mut t = u1;
                while t <= u2 {
                    let (_, d1u, _) = s.d1(t, vf - dv);
                    umax = umax.max(d1u.magnitude());
                    t += step;
                }
                let mut t = vf;
                let step = (vl - vf) / 10.0;
                while t <= vl {
                    let (_, _, d1v) = s.d1(uf - du, t);
                    vmax = vmax.max(d1v.magnitude());
                    t += step;
                }
                println!("  PTUV isodeg d1u_max_vrow={umax:.17e} d1v_max_urow={vmax:.17e}");
            }
            println!(
                "  PTUV nb_u={nbu} nb_v={nbv} iso_deg=({du_deg},{dv_deg}) nbext={}",
                ex.nb_ext()
            );
            for i in 1..=ex.nb_ext() {
                let (u, v, q) = ex.point(i);
                // `ShapeAnalysis_Surface.cxx:1359-1371` selects on the *stored*
                // `SquareDistance(n)` (`Extrema_FuncPSNorm::GetStateNumber`,
                // `Extrema_FuncPSNorm.cxx:139-165`), which is the distance at the
                // last UV the solver *visited*, not at the converged UV. Print
                // both (`q` is the stored point, `d0` the evaluation at the
                // converged UV): on a collapsed row the feet tie at the 1e-28
                // level, so these columns are what decide the winner.
                let at_uv = s.d0(u, v);
                println!(
                    "  PTUV sol[{i}] uv=({u:.17},{v:.17}) d={:.17e} sq={:.17e} q=({:.17},{:.17},{:.17}) d0=({:.17},{:.17},{:.17})",
                    q.distance(&p),
                    ex.square_distance(i),
                    q.x(),
                    q.y(),
                    q.z(),
                    at_uv.x(),
                    at_uv.y(),
                    at_uv.z()
                );
            }
            // `ShapeAnalysis_Surface::ValueOfUV`'s own final answer and `myGap`
            // (`cxx:1454-1471`). The Extrema list above is only its input: the
            // Newton polish (`cxx:1387-1404`), the `possLockal` D1 test
            // (`cxx:1405-1424`) and the `UVFromIso` override (`cxx:1426-1444`)
            // can all replace the selected foot, so a stored pcurve endpoint that
            // is not in the list cannot be attributed without this line.
            {
                let (fuv, fgap) =
                    occt_topo::pcurve_full::surface_value_of_uv_with_gap(s.as_ref(), &p, preci);
                println!(
                    "  PTUV VALUEOFUV uv=({:.17},{:.17}) gap={:.17e}",
                    fuv.x(),
                    fuv.y(),
                    fgap
                );
                // `PORT_UVAT="u1,v1;u2,v2"`: evaluate the surface at those exact
                // parameters and report the squared distance to `p`. Used to
                // separate "the two sides evaluate the surface differently" from
                // "the two sides converge to different feet" on a degenerate row,
                // where the stored `SquareDistance` (`Extrema_FuncPSNorm.cxx:139-165`)
                // differs by ~1e-25 and cannot be compared across sides otherwise.
                if let Ok(spec) = std::env::var("PORT_UVAT") {
                    for part in spec.split(';').filter(|t| !t.trim().is_empty()) {
                        let mut it = part.split(',');
                        let (Some(u), Some(v)) = (it.next(), it.next()) else {
                            continue;
                        };
                        let (Ok(u), Ok(v)) = (u.trim().parse::<f64>(), v.trim().parse::<f64>())
                        else {
                            continue;
                        };
                        // `Extrema_FuncPSNorm::Values` (`cxx:117`) evaluates through
                        // `myS->D2`, i.e. the `GeomAdaptor_Surface`, so the stored
                        // `SquareDistance` must be reproduced through the adaptor and
                        // not the raw `Geom_Surface` (they differ once a side bound is
                        // active).
                        let adapt = occt_geom::geom_adaptor_surface::GeomAdaptorSurface::new(s.as_ref());
                        let q = adapt.value(u, v);
                        println!(
                            "  PTUV UVAT uv=({u:.17},{v:.17}) sq={:.17e} q=({:.17},{:.17},{:.17})",
                            q.square_distance(&p),
                            q.x(),
                            q.y(),
                            q.z()
                        );
                        // `Extrema_FuncPSNorm::Values` uses `mySurf.D1`, and
                        // `ShapeAnalysis_Surface::SurfaceNewton` uses `D2`, so the
                        // adaptor's `D1`/`D2` point is the one to compare against the
                        // probe's `adaptor D2` column - comparing the `D0` point
                        // against OCCT's `D2` point is not the same call and differs
                        // by an ulp even when both dispatch faithfully.
                        let (q1, _d1u, _d1v) = adapt.d1(u, v);
                        let (q2, _d2u, _d2v, _d2uu, _d2vv, _d2uv) = adapt.d2(u, v);
                        let raw = s.d0(u, v);
                        println!(
                            "  PTUV UVATD1 uv=({u:.17},{v:.17}) q1=({:.17},{:.17},{:.17})",
                            q1.x(),
                            q1.y(),
                            q1.z()
                        );
                        println!(
                            "  PTUV UVATD2 uv=({u:.17},{v:.17}) q2=({:.17},{:.17},{:.17})",
                            q2.x(),
                            q2.y(),
                            q2.z()
                        );
                        println!(
                            "  PTUV UVATRAW uv=({u:.17},{v:.17}) q=({:.17},{:.17},{:.17})",
                            raw.x(),
                            raw.y(),
                            raw.z()
                        );
                    }
                }
            }
            if std::env::var("PORT_UV").is_ok() {
                let kind = occt_geom::surface_kind::classify_surface_kind(s.as_ref());
                println!(
                    "  PORTUV kind={kind:?} trimmed={} torus={} pln={} cyl={} cone={} sph={}",
                    s.rectangular_trimmed_basis().is_some(),
                    s.gp_torus().is_some(),
                    s.gp_pln().is_some(),
                    s.gp_cylinder().is_some(),
                    s.gp_cone().is_some(),
                    s.gp_sphere().is_some()
                );
                if let Some(to) = s.gp_torus() {
                    let a = &to.pos;
                    println!(
                        "  PORTUV torpos loc=({:.17},{:.17},{:.17}) axis=({:.17},{:.17},{:.17}) xd=({:.17},{:.17},{:.17}) yd=({:.17},{:.17},{:.17}) r={:.17} {:.17}",
                        a.location().x(),
                        a.location().y(),
                        a.location().z(),
                        a.direction().xyz().x(),
                        a.direction().xyz().y(),
                        a.direction().xyz().z(),
                        a.x_direction().xyz().x(),
                        a.x_direction().xyz().y(),
                        a.x_direction().xyz().z(),
                        a.y_direction().xyz().x(),
                        a.y_direction().xyz().y(),
                        a.y_direction().xyz().z(),
                        to.major_radius,
                        to.minor_radius
                    );
                    let (mut u, mut v) = occt_core::elib::slib::torus_parameters(
                        &to.pos,
                        to.major_radius,
                        to.minor_radius,
                        &p,
                    );
                    println!("  PORTUV raw=({u:.17},{v:.17})");
                    let two_pi = 2.0 * std::f64::consts::PI;
                    let (uf2, ul2) = s.u_range();
                    let (vf2, vl2) = s.v_range();
                    let au = occt_topo::shhealing::adjust_by_period(u, 0.5 * (uf2 + ul2), two_pi);
                    let av = occt_topo::shhealing::adjust_by_period(v, 0.5 * (vf2 + vl2), two_pi);
                    println!("  PORTUV adj=({au:.17},{av:.17})");
                    u += au;
                    v += av;
                    println!("  PORTUV arm=({u:.17},{v:.17})");
                }
            }
        }
        if let Ok(spec) = std::env::var("PORT_SURFD2") {
            if let Some(s) = BRepTool::face_surface(face) {
                for pair in spec.split(';') {
                    let mut it = pair.split(',').filter_map(|x| x.trim().parse::<f64>().ok());
                    if let (Some(u), Some(v)) = (it.next(), it.next()) {
                        let p0 = s.value(u, v);
                        let (p2, ru, rv, ruu, rvv, ruv) = s.d2(u, v);
                        println!("PORTSRFD2 uv=({u:.17e},{v:.17e})");
                        println!(
                            "  d0=({:.17e},{:.17e},{:.17e})",
                            p0.x(),
                            p0.y(),
                            p0.z()
                        );
                        println!(
                            "  d2p=({:.17e},{:.17e},{:.17e})",
                            p2.x(),
                            p2.y(),
                            p2.z()
                        );
                        println!(
                            "  ru=({:.17e},{:.17e},{:.17e}) rv=({:.17e},{:.17e},{:.17e})",
                            ru.x(),
                            ru.y(),
                            ru.z(),
                            rv.x(),
                            rv.y(),
                            rv.z()
                        );
                        println!(
                            "  ruu=({:.17e},{:.17e},{:.17e}) rvv=({:.17e},{:.17e},{:.17e}) ruv=({:.17e},{:.17e},{:.17e})",
                            ruu.x(),
                            ruu.y(),
                            ruu.z(),
                            rvv.x(),
                            rvv.y(),
                            rvv.z(),
                            ruv.x(),
                            ruv.y(),
                            ruv.z()
                        );
                        // The adaptor path the probe's `aAdapt.D2` takes
                        // (`GeomAdaptor_Surface.cxx:1266-1391`): `LocalD2` on a
                        // side, `BSplSLib_Cache` otherwise. Printing it next to
                        // the raw `Geom_Surface::D2` above separates a cache
                        // arithmetic difference from a wrong evaluation.
                        let ad = occt_geom::geom_adaptor_surface::GeomAdaptorSurface::new(s.as_ref());
                        let (aq, au, av, auu, avv, auv) = ad.d2(u, v);
                        println!(
                            "  ad0=({:.17e},{:.17e},{:.17e})",
                            aq.x(),
                            aq.y(),
                            aq.z()
                        );
                        println!(
                            "  ad1u=({:.17e},{:.17e},{:.17e}) ad1v=({:.17e},{:.17e},{:.17e})",
                            au.x(),
                            au.y(),
                            au.z(),
                            av.x(),
                            av.y(),
                            av.z()
                        );
                        println!(
                            "  ad2uu=({:.17e},{:.17e},{:.17e}) ad2vv=({:.17e},{:.17e},{:.17e}) ad2uv=({:.17e},{:.17e},{:.17e})",
                            auu.x(),
                            auu.y(),
                            auu.z(),
                            avv.x(),
                            avv.y(),
                            avv.z(),
                            auv.x(),
                            auv.y(),
                            auv.z()
                        );
                    }
                }
            }
        }
        let b = occt_topo::brep_uv_bounds::uv_box_of_face(face);
        let (u1, v1, u2, v2) = b.get().unwrap_or((f64::NAN, f64::NAN, f64::NAN, f64::NAN));
        println!(
            "FACEUV idx={} type={} U=[{u1:.17},{u2:.17}] V=[{v1:.17},{v2:.17}] tol={:.17e}",
            fi + 1,
            ty,
            BRepTool::face_tolerance(face)
        );
        if let Some(s) = BRepTool::face_surface(face) {
            if let (Some(ud), Some(vd)) = (Some(s.u_degree()), Some(s.v_degree())) {
                let nuk = s
                    .bspline_surface_uknots()
                    .map(|k| {
                        let mut d: Vec<f64> = Vec::new();
                        for &x in k {
                            if d.last().is_none_or(|p| *p != x) {
                                d.push(x);
                            }
                        }
                        d.len()
                    })
                    .unwrap_or(0);
                let nvk = s
                    .bspline_surface_vknots()
                    .map(|k| {
                        let mut d: Vec<f64> = Vec::new();
                        for &x in k {
                            if d.last().is_none_or(|p| *p != x) {
                                d.push(x);
                            }
                        }
                        d.len()
                    })
                    .unwrap_or(0);
                println!(
                    "  SURF udeg={ud} vdeg={vd} nuKnots={nuk} nvKnots={nvk} uord={} vord={}",
                    (2 * ((ud as usize + 1) * nuk.saturating_sub(1)).max(4)).max(8).min(61),
                    (2 * ((vd as usize + 1) * nvk.saturating_sub(1)).max(4)).max(8).min(61)
                );
                if let Some(k) = s.bspline_surface_vknots() {
                    let mut d: Vec<f64> = Vec::new();
                    for &x in k {
                        if d.last().is_none_or(|p| *p != x) {
                            d.push(x);
                        }
                    }
                    println!("  VKNOTS n={} flat={} vals={:?}", d.len(), k.len(), d);
                }
                if let Some(k) = s.bspline_surface_uknots() {
                    let mut d: Vec<f64> = Vec::new();
                    for &x in k {
                        if d.last().is_none_or(|p| *p != x) {
                            d.push(x);
                        }
                    }
                    println!("  UKNOTS n={} flat={} vals={:?}", d.len(), k.len(), d);
                }
                println!(
                    "  POLES u={:?} v={:?} addr={:p}",
                    s.bspline_surface_poles().map(|p| p.len()),
                    s.bspline_surface_poles().map(|p| p.first().map(|r| r.len())),
                    (s.as_ref() as *const dyn occt_geom::Surface) as *const ()
                );
            }
            if let Some(t) = s.gp_torus() {
                let p = t.position();
                let l = t.location();
                println!(
                    "  TORUS major={:.17} minor={:.17} loc=[{:.17},{:.17},{:.17}] axis=[{:.17},{:.17},{:.17}] xd=[{:.17},{:.17},{:.17}]",
                    t.major_radius(),
                    t.minor_radius(),
                    l.x(),
                    l.y(),
                    l.z(),
                    p.axis().direction().x(),
                    p.axis().direction().y(),
                    p.axis().direction().z(),
                    p.x_direction().x(),
                    p.x_direction().y(),
                    p.x_direction().z()
                );
            }
        }
        for w in wires_of_face(face) {
            for e in edges_of_wire(&w) {
                let Some((pc, t1, t2)) =
                    occt_topo::brep_tool_curve_on_surface::curve_on_surface_range(&e, face)
                else {
                    println!("  EDGE pcurve=null");
                    continue;
                };
                let mut pb = occt_core::bnd::BndBox2d::new();
                occt_geom::geom_bnd_lib::add2d::add_geom2d_range(
                    pc.as_ref(),
                    t1,
                    t2,
                    0.0,
                    &mut pb,
                );
                let (x, y, xx, yy) =
                    pb.get().unwrap_or((f64::NAN, f64::NAN, f64::NAN, f64::NAN));
                let (e1, e2) = BRepTool::edge_parameters(&e);
                let c3d_kind = occt_topo::brep_tool::BRepTool::edge_curve(&e)
                    .map(|c| {
                        let mut k = if c.gp_line().is_some() {
                            "Line".to_string()
                        } else if c.gp_circ().is_some() {
                            "Circle".to_string()
                        } else if c.gp_ellipse().is_some() {
                            "Ellipse".to_string()
                        } else if c.nurbs_degree().is_some() {
                            "BSpline".to_string()
                        } else {
                            "Other".to_string()
                        };
                        if let (Some(d), Some(kn)) = (c.nurbs_degree(), c.bspline_knots()) {
                            k = format!("{k} deg={d} knots={}", kn.len());
                        }
                        k
                    })
                    .unwrap_or_else(|| "null".to_string());
                let same_range = GeometryRegistry::global().same_range(&e.0) as u8;
                println!(
                    "  EDGE rng=[{t1:.17},{t2:.17}] pcb=[{x:.17},{y:.17},{xx:.17},{yy:.17}] c3drange=[{e1:.17},{e2:.17}] c3d={c3d_kind} srange={same_range} pcrng=[{:.17},{:.17}] npoles={:?}",
                    pc.first_parameter(),
                    pc.last_parameter(),
                    pc.bspline_copy2d().map(|c| c.nb_poles())
                );
                if let Some(bs) = pc.bspline_copy2d() {
                    println!(
                        "    BS deg={} poles={} knots={}",
                        bs.degree,
                        bs.nb_poles(),
                        bs.flat_knots().len()
                    );
                    for k in 0..bs.nb_poles() {
                        println!("    P{} {:.17} {:.17}", k + 1, bs.xs[k], bs.ys[k]);
                    }
                }
                // A 2D line carries its whole geometry in `location`/`direction`:
                // the 2D box is `Value(t1)`/`Value(t2)`, so a last-bit difference
                // in either vector moves the face's UV window (and with it the
                // discrete knot-span / `floor(V/(PI/4))` selection in `BndLib`).
                if let Some(li) = pc.gp_lin2d() {
                    println!(
                        "    LN p=({:.17},{:.17}) d=({:.17},{:.17})",
                        li.location().x(),
                        li.location().y(),
                        li.direction().x(),
                        li.direction().y()
                    );
                }
                // The 3d edge curve's own placement: if this diverges from the
                // probe's `CIRC` line, the pcurve gap is upstream of the
                // projection, not inside it.
                if let Some(ci) = occt_topo::brep_tool::BRepTool::edge_curve(&e)
                    .and_then(|c| c.gp_circ())
                {
                    let p = ci.position();
                    println!(
                        "    CIRC R={:.17} loc=[{:.17},{:.17},{:.17}] axis=[{:.17},{:.17},{:.17}] xd=[{:.17},{:.17},{:.17}]",
                        ci.radius(),
                        p.location().x(),
                        p.location().y(),
                        p.location().z(),
                        p.direction().x(),
                        p.direction().y(),
                        p.direction().z(),
                        p.x_direction().x(),
                        p.x_direction().y(),
                        p.x_direction().z()
                    );
                }
                if let (Some(surf), Some(c3d)) = (
                    GeometryRegistry::global().face_surface(&face.0),
                    occt_topo::brep_tool::BRepTool::edge_curve(&e),
                ) {
                    let mut worst = 0.0f64;
                    let mut worst_t = 0.0f64;
                    for k in 0..=22 {
                        let t = t1 + (t2 - t1) * k as f64 / 22.0;
                        let p = c3d.d0(t);
                        if let Some(ps) =
                            occt_geom::geom_api::project_point_on_surface(surf.as_ref(), &p, 1e-7)
                        {
                            let q = pc.d0(t);
                            let d = ((q.x() - ps.u).powi(2) + (q.y() - ps.v).powi(2)).sqrt();
                            if d > worst {
                                worst = d;
                                worst_t = t;
                            }
                        }
                    }
                    println!("    PCURVE_DEV max={worst:.17e} at t={worst_t:.17}");
                }
                // Stored endpoint UV points: `BRep_Tool::UVPoints(E, F)`
                // (`BRep_Tool.cxx`), what `occt_probe --facepc` prints as
                // `uv=(...)-(...)`. Not the pcurve box: the box (`pcb` above)
                // is `BndLib_Add2dCurve` over the real curve, so the two are
                // only comparable field to field.
                {
                    let (pf, pl) =
                        occt_topo::brep_tool::BRepTool::uv_points(&e, &face);
                    println!(
                        "    UVPTS ({:.17},{:.17})-({:.17},{:.17})",
                        pf.x(),
                        pf.y(),
                        pl.x(),
                        pl.y()
                    );
                }
                // Every stored CurveOnSurface representation of this edge on
                // this face (slot 0 is what `BRep_Tool::CurveOnSurface` hands a
                // FORWARD edge view, slot 1 the REVERSED one on a seam).
                let slots =
                    GeometryRegistry::global().edge_pcurves_on_face(&e.0, &face.0);
                for (slot, sc) in slots.iter().enumerate() {
                    let mut sb = occt_core::bnd::BndBox2d::new();
                    let (q1, q2) = (sc.first_parameter(), sc.last_parameter());
                    let (r1, r2) = if q1.is_finite() && q2.is_finite() {
                        (q1, q2)
                    } else {
                        (t1, t2)
                    };
                    occt_geom::geom_bnd_lib::add2d::add_geom2d_range(
                        sc.as_ref(), r1, r2, 0.0, &mut sb,
                    );
                    let (a, b, cc, dd) =
                        sb.get().unwrap_or((f64::NAN, f64::NAN, f64::NAN, f64::NAN));
                    println!(
                        "    COS slot={slot} npoles={:?} box=[{a:.17},{b:.17},{cc:.17},{dd:.17}]",
                        sc.bspline_copy2d().map(|k| k.nb_poles())
                    );
                }
            }
        }
    }
}

/// Diagnostic only (stdout, not the record): the `BRep_TEdge` representation
/// census `BRepCheck_Edge::Minimum` (`BRepCheck_Edge.cxx:88-148`) reads, in the
/// same shape as the probe's `--edgerep`, so the two sides can be diffed
/// edge by edge.
fn edge_rep_census(shape: &TopoShape) {
    let reg = GeometryRegistry::global();
    let mut n = 0usize;
    for s in occt_topo::topo_tools::all_subshapes(shape) {
        if s.shape_type() != ShapeType::Edge {
            continue;
        }
        n += 1;
        let e = occt_topo::shape::Edge(s);
        let geom = reg.edge_geom(&e);
        let (f, l) = reg.edge_parameters(&e.0);
        // The 3D curve in world coordinates (`BRep_Tool::Curve(E, L)` composed
        // with `E.Location()`), plus the curve's own stored location, so a shape
        // that carries the sweep translation twice (registry + instance) shows
        // as a `w0/w1` pair twice the local one while `cloc` stays identity.
        let (w0, w1) = match (
            BRepTool::edge_curve_world(&e),
            BRepTool::edge_curve_with_location(&e),
        ) {
            (Some(c), Some((_, cloc))) => {
                let a = c.d0(f);
                let b = c.d0(l);
                let t = cloc.transformation();
                (
                    format!("({:.6},{:.6},{:.6})-({:.6},{:.6},{:.6})", a.x(), a.y(), a.z(), b.x(), b.y(), b.z()),
                    format!("({:.6},{:.6},{:.6})", t.value(1, 4), t.value(2, 4), t.value(3, 4)),
                )
            }
            _ => ("none".to_string(), "none".to_string()),
        };
        println!(
            "EDGEREP n={} deg={} spar={} srange={} c3drep={} c3dnull={} cos={} range=[{f:.6},{l:.6}] w={w0} cloc={w1}",
            n,
            reg.is_degenerated_edge(&e) as u8,
            reg.same_parameter(&e) as u8,
            reg.same_range(&e) as u8,
            geom.is_some() as u8,
            reg.edge_curve(&e.0).is_none() as u8,
            geom.as_ref().map(|g| g.pcurves.len()).unwrap_or(0)
        );
    }
}

/// Diagnostic only (stdout, not the record): every vertex with its point, its
/// tolerance and the (wire, edge) slots that reference it, so a junction that
/// one side shares and the other leaves split shows up as an identity column.
fn vertex_rep_census(shape: &TopoShape) {
    let mut verts: Vec<TopoShape> = Vec::new();
    let mut wires: Vec<TopoShape> = Vec::new();
    let mut eds: Vec<TopoShape> = Vec::new();
    for s in occt_topo::topo_tools::all_subshapes(shape) {
        match s.shape_type() {
            ShapeType::Vertex => verts.push(s),
            ShapeType::Wire => wires.push(s),
            ShapeType::Edge => eds.push(s),
            _ => {}
        }
    }
    let slot = |v: Option<occt_topo::shape::Vertex>, order: &[TopoShape]| match v {
        Some(v) => order
            .iter()
            .position(|o| occt_topo::topo_tools::is_same(o, &v.0))
            .map(|i| (i + 1) as i64)
            .unwrap_or(-1),
        None => -1,
    };
    for (i, v) in verts.iter().enumerate() {
        let vert = occt_topo::shape::Vertex(v.clone());
        // `BRep_Tool::Pnt` (`BRep_Tool.cxx:60-65`) transforms the stored point by
        // the vertex's location, so the census prints world coordinates and can
        // be diffed against `--vertexrep` of the OCCT probe. The part-local point
        // and the location flag follow, so a vertex that is shared in one read and
        // copied in the other can be told apart.
        let p = BRepTool::vertex_point_world(&vert);
        let pl = BRepTool::vertex_point(&vert);
        println!(
            "VERTEX n={} p=[{:.17e},{:.17e},{:.17e}] tol={:.17e} pl=[{:.17e},{:.17e},{:.17e}] loc={}",
            i + 1,
            p.x(),
            p.y(),
            p.z(),
            BRepTool::vertex_tolerance(&vert),
            pl.x(),
            pl.y(),
            pl.z(),
            if v.location().is_identity() { 1 } else { 0 }
        );
    }
    for (i, w) in wires.iter().enumerate() {
        let wire = occt_topo::shape::Wire(w.clone());
        let ids: Vec<String> = edges_of_wire(&wire)
            .iter()
            .map(|e| {
                eds.iter()
                    .position(|o| occt_topo::topo_tools::is_same(o, &e.0))
                    .map(|k| (k + 1).to_string())
                    .unwrap_or_else(|| "?".to_string())
            })
            .collect();
        println!("WIRE n={} edges=[{}]", i + 1, ids.join(","));
    }
    for (i, e) in eds.iter().enumerate() {
        let edge = occt_topo::shape::Edge(e.clone());
        println!(
            "EDGE n={} first={} last={}",
            i + 1,
            slot(occt_topo::shhealing::first_vertex(&edge), &verts),
            slot(occt_topo::shhealing::last_vertex(&edge), &verts)
        );
    }
}

/// Diagnostic only (stdout, not the record): the composed orientation of every
/// face and of the shell/solid above it, in the probe's default-mode shape
/// (`modes_default.cpp`), so the two sides can be diffed shape by shape.
/// `--orient raw` reads the stored child views instead of the composed ones.
fn orient_census(shape: &TopoShape, raw: bool) {
    let mut shell = 0usize;
    for s in occt_topo::topo_tools::all_subshapes(shape) {
        match s.shape_type() {
            ShapeType::Solid => println!("SOLID orient={}", s.orientation() as i32),
            ShapeType::Shell => {
                println!("SHELL orient={}", s.orientation() as i32);
                shell += 1;
            }
            _ => {}
        }
    }
    let _ = shell;
    if raw {
        for (i, f) in stored_faces(shape).iter().enumerate() {
            println!("RAWFACE n={} ori={}", i + 1, f.orientation() as i32);
        }
        return;
    }
    for (i, f) in faces_of(shape).iter().enumerate() {
        let ty = BRepTool::face_surface(f)
            .as_ref()
            .map(|s| tname(mesh_surface_type(s.as_ref())))
            .unwrap_or("Other");
        println!("FACE n={} ori={} type={ty}", i + 1, f.orientation() as i32);
    }
}

/// Faces read straight out of the stored `TShape::children` lists, i.e. the
/// view `TopoDS_Builder::Add` wrote (`TopoDS_Builder.cxx:74-92`), without the
/// composition `TopoDS_Iterator.cxx:74-80` applies on read.
fn stored_faces(shape: &TopoShape) -> Vec<Face> {
    let mut out = Vec::new();
    let mut stack = vec![shape.clone()];
    while let Some(s) = stack.pop() {
        if s.shape_type() == ShapeType::Face {
            out.push(Face(s));
            continue;
        }
        let children = s
            .tshape
            .read()
            .expect("poisoned TShape lock")
            .children
            .clone();
        for c in children.into_iter().rev() {
            stack.push(c);
        }
    }
    out
}

/// Diagnostic only (stdout, not the record): `BRepClass3d_SolidClassifier::
/// PerformInfinitePoint` on a solid built from each shell as stored, and on a
/// solid built from the same shell reversed. `ShapeFix_Solid::SolidFromShell`
/// (`ShapeFix_Solid.cxx:655-702`) reverses exactly when the stored shell comes
/// back `IN`, so the `stored` column must read OUT on an outward shell.
fn inf_solid_census(shape: &TopoShape) {
    let builder = occt_topo::builder::TopoBuilder::new();
    let mut i = 0usize;
    for sh in occt_topo::topo_tools::all_subshapes(shape) {
        if sh.shape_type() != ShapeType::Shell {
            continue;
        }
        // Same columns as the probe's `--infsolid`, so the two sides can be
        // diffed on one file: `closed` is `TopoDS_Shape::Closed()`,
        // `isclosed` is `BRep_Tool::IsClosed(S)` (`BRep_Tool.cxx:1746-1770`)
        // - the gate `CollectSolids` (`ShapeFix_Solid.cxx:135`, `:167`) reads -
        // and `free` counts `ShapeAnalysis_Shell::FreeEdges`.
        let faces = occt_topo::topo_tools::explorer_shapes(&sh, ShapeType::Face).len();
        let edges = occt_topo::topo_tools::explorer_shapes(&sh, ShapeType::Edge).len();
        let free = occt_topo::shhealing::free_edges(&sh, occt_core::precision::CONFUSION).len();
        let isclosed = BRepTool::is_closed(&sh) as u8;
        for reversed in [false, true] {
            let mut s = sh.clone();
            if reversed {
                s.reverse();
            }
            let solid = builder.make_solid(&[occt_topo::shape::Shell(s.clone())]).0;
            let mut sc = occt_topo::brep_class3d::SolidClassifier::new();
            sc.load(solid);
            sc.perform_infinite_point(occt_core::precision::CONFUSION);
            println!(
                "INFSOLID shell={i} orient={} closed={} isclosed={} faces={} edges={} free={} state={} rev={}",
                s.orientation() as i32,
                s.is_closed() as u8,
                isclosed,
                faces,
                edges,
                free,
                sc.state() as i32,
                reversed as u8
            );
        }
        i += 1;
    }
}

/// Diagnostic only (stdout, not the record): one line per solid occurrence with
/// its shell/face counts, `BRepGProp::VolumeProperties` mass and bbox. The
/// probe's `--solidrep` prints the same five columns, so a shape whose shells
/// are grouped into a different number of solids shows up as a row that only
/// one side has.
fn solid_rep_census(shape: &TopoShape) {
    let mut i = 0usize;
    for s in occt_topo::topo_tools::all_subshapes(shape) {
        if s.shape_type() != ShapeType::Solid {
            continue;
        }
        let shells = occt_topo::topo_tools::explorer_shapes(&s, ShapeType::Shell).len();
        let faces = occt_topo::topo_tools::explorer_shapes(&s, ShapeType::Face).len();
        let volume = volume_properties(&s).map(|p| p.mass()).unwrap_or(f64::NAN);
        let b = bbox_text(&s);
        println!(
            "SOLIDREP i={i} orient={} shells={shells} faces={faces} volume={} bbox=[{} {} {} {} {} {}]",
            s.orientation() as i32,
            g17(volume),
            g17(b[0]),
            g17(b[1]),
            g17(b[2]),
            g17(b[3]),
            g17(b[4]),
            g17(b[5])
        );
        i += 1;
    }
    println!("SOLIDREP total={i}");
}

/// Empty RECORD for a transfer that produced no shape.
///
/// `IGESToBRep_Actor::Transfer` catches `Standard_Failure` and nulls that root
/// (`IGESToBRep_Actor.cxx:193-201`). `XSControl_Reader::OneShape` is then null.
/// The probe writes the same lines from `write_absent_record`.
fn write_absent(out: &std::path::Path, stage: &str, input: &str, defl: f64, ang: f64) -> ExitCode {
    let text = format!(
        "RECORD v1\nSTAGE {stage}\nINPUT {input}\nTYPE Null\nCOUNTS V=0 E=0 W=0 F=0 SH=0 SO=0 CS=0 C=0\nSHARING V=0 E=0 W=0 F=0 SH=0 SO=0 CS=0 C=0\nVALID 0\nVOLUME 0\nCENTROID 0 0 0\nAREA 0\nBBOX 0 0 0 0 0 0\nMESH nv=0 nf=0 area=0 defl={defl:.17e} angle={ang:.17e}\nEND\n"
    );
    match std::fs::write(out, text) {
        Ok(()) => ExitCode::from(0),
        Err(err) => {
            eprintln!("record_dump: cannot write {}: {err}", out.display());
            ExitCode::from(1)
        }
    }
}

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let t0 = std::time::Instant::now();
    let stamp = |tag: &str| {
        if std::env::var_os("RECORD_TIME").is_some() {
            eprintln!("RECORD_TIME {tag} {:.3}s", t0.elapsed().as_secs_f64());
        }
    };
    let get = |flag: &str| -> Option<String> {
        args.iter()
            .position(|a| a == flag)
            .and_then(|i| args.get(i + 1))
            .cloned()
    };
    let rt = get("--rt");
    let mid = get("--mid");
    let defl: f64 = get("--defl").and_then(|v| v.parse().ok()).unwrap_or(0.1);
    let ang: f64 = get("--angle").and_then(|v| v.parse().ok()).unwrap_or(0.5);
    let statuses = args.iter().any(|a| a == "--statuses");
    let facemesh = args.iter().any(|a| a == "--facemesh");
    let facevol = args.iter().any(|a| a == "--facevol");
    let edge_dump = args.iter().any(|a| a == "--edgerep");
    let vertex_dump = args.iter().any(|a| a == "--vertexrep");
    let orient = args.iter().any(|a| a == "--orient");
    let raw_orient = args.iter().any(|a| a == "--orientraw");
    let orient = orient || raw_orient;
    let infsolid = args.iter().any(|a| a == "--infsolid");
    let solidrep = args.iter().any(|a| a == "--solidrep");
    let cs_fix = args.iter().any(|a| a == "--csfix");
    let ptin: Option<[f64; 3]> = args
        .iter()
        .position(|a| a == "--ptin")
        .and_then(|i| {
            let v = args.get(i + 1..i + 4)?;
            Some([v[0].parse().ok()?, v[1].parse().ok()?, v[2].parse().ok()?])
        });
    let ptin_shell: Option<usize> = args
        .iter()
        .position(|a| a == "--shell")
        .and_then(|i| args.get(i + 1)?.parse().ok());
    let ptin_solid: usize = args
        .iter()
        .position(|a| a == "--solid")
        .and_then(|i| args.get(i + 1)?.parse().ok())
        .unwrap_or(0);
    let face_uv: Option<[f64; 6]> = args
        .iter()
        .position(|a| a == "--faceuv")
        .and_then(|i| {
            let mut v = [0.0f64; 6];
            for (k, slot) in v.iter_mut().enumerate() {
                *slot = args.get(i + 1 + k)?.parse().ok()?;
            }
            Some(v)
        });
    let face_edges: Option<usize> = args
        .iter()
        .position(|a| a == "--facedges")
        .and_then(|i| args.get(i + 1)?.split(',').next()?.parse().ok());
    let lack_rep = args.iter().any(|a| a == "--lackrep");
    // `--ptuv x y z preci`: one point projected on the `--faceuv` face (diagnostic).
    let pt_uv: Option<[f64; 6]> = args
        .iter()
        .position(|a| a == "--ptuv")
        .and_then(|i| {
            let mut v = [0.0f64; 6];
            v[4] = 0.01;
            v[5] = 0.01;
            for (k, slot) in v.iter_mut().enumerate() {
                *slot = args.get(i + 1 + k)?.parse().ok()?;
            }
            Some(v)
        });
    let face_edges_all: Vec<usize> = args
        .iter()
        .position(|a| a == "--facedges")
        .and_then(|i| args.get(i + 1))
        .map(|v| v.split(',').filter_map(|s| s.parse().ok()).collect())
        .unwrap_or_default();
    let mut skip = vec![
        "--defl".to_string(),
        "--angle".to_string(),
        "--rt".to_string(),
        "--mid".to_string(),
        "--statuses".to_string(),
        "--facemesh".to_string(),
        "--facevol".to_string(),
        "--edgerep".to_string(),
        "--vertexrep".to_string(),
        "--orient".to_string(),
        "--orientraw".to_string(),
        "--infsolid".to_string(),
        "--solidrep".to_string(),
        "--csfix".to_string(),
        "--ptin".to_string(),
        "--solid".to_string(),
        "--shell".to_string(),
        "--faceuv".to_string(),
        "--facedges".to_string(),
        "--lackrep".to_string(),
        "--ptuv".to_string(),
    ];
    if let Some(i) = args.iter().position(|a| a == "--ptin") {
        for k in 0..3 {
            if let Some(v) = args.get(i + 1 + k) {
                skip.push(v.clone());
            }
        }
    }
    if let (Some(i), Some(v)) = (args.iter().position(|a| a == "--faceuv"), face_uv) {
        for k in 0..6 {
            skip.push(args[i + 1 + k].clone());
        }
        let _ = v;
    }
    if let Some(i) = args.iter().position(|a| a == "--ptuv") {
        for k in 0..6 {
            if let Some(v) = args.get(i + 1 + k) {
                skip.push(v.clone());
            }
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--shell") {
        if let Some(v) = args.get(i + 1) {
            skip.push(v.clone());
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--solid") {
        if let Some(v) = args.get(i + 1) {
            skip.push(v.clone());
        }
    }
    if let Some(i) = args.iter().position(|a| a == "--facedges") {
        if let Some(v) = args.get(i + 1) {
            skip.push(v.clone());
        }
    }
    if args.iter().any(|a| a == "--iescan") {
        skip.push("--iescan".to_string());
    }
    for f in ["--defl", "--angle", "--rt", "--mid"] {
        if let Some(v) = get(f) {
            skip.push(v);
        }
    }
    let pos: Vec<&String> = args.iter().filter(|a| !skip.iter().any(|s| s == *a)).collect();
    if pos.len() != 2
        && !((edge_dump || orient || infsolid || solidrep || cs_fix || ptin.is_some() || vertex_dump || face_uv.is_some() || face_edges.is_some() || lack_rep || args.iter().any(|a| a == "--iescan"))
            && pos.len() == 1)
    {
        eprintln!(
            "usage: record_dump <input.step|.stp|.iges|.igs|.brep> <out.txt> [--rt iges|iges1|step|brep] [--mid <path>] [--defl d] [--angle a]"
        );
        return ExitCode::from(2);
    }
    let input = pos[0].clone();
    let out = pos.get(1).map(|s| PathBuf::from(s.as_str()));
    let lower = input.to_ascii_lowercase();
    let is_step = lower.ends_with(".step") || lower.ends_with(".stp");
    let is_brep = lower.ends_with(".brep");
    let is_iges = lower.ends_with(".iges") || lower.ends_with(".igs");

    let (shape, model) = if is_step {
        match read_step_file(&input) {
            Ok(m) => match document_shape(&m) {
                Some(s) => {
                    stamp("step_read");
                    (s, Some(m))
                }
                None => {
                    eprintln!("record_dump: no root shapes in {input}");
                    return ExitCode::from(1);
                }
            },
            Err(err) => {
                eprintln!("record_dump: {err}");
                return ExitCode::from(1);
            }
        }
    } else if is_brep {
        match read_brep_file(std::path::Path::new(&input)) {
            Ok(s) => {
                stamp("brep_read");
                (s, None)
            }
            Err(err) => {
                eprintln!("record_dump: {err}");
                return ExitCode::from(1);
            }
        }
    } else if is_iges {
        match read_iges_shape(&input) {
            Ok(s) => {
                stamp("iges_read");
                (s, None)
            }
            Err(err) => {
                eprintln!("record_dump: {err}");
                let Some(out) = out.as_ref() else {
                    return ExitCode::from(1);
                };
                return write_absent(out, "read", &input, defl, ang);
            }
        }
    } else {
        eprintln!("record_dump: unsupported input {input}");
        return ExitCode::from(2);
    };

    // `SHARING_CENSUS`: for each type, how many occurrences the tree holds, how
    // many distinct (TShape, location) pairs `TopExp::MapShapes` keeps, and how
    // many distinct TShapes exist. `TransferSubShape` (`STEPControl_ActorWrite
    // .cxx:1916-1930`) strips the location before `FP->Find`, so the TShape
    // column is what a writer can deduplicate against.
    if std::env::var_os("SHARING_CENSUS").is_some() {
        let occ = shape_occurrences(&shape);
        let pairs = shape_counts(&shape);
        for &t in &[
            ShapeType::Vertex,
            ShapeType::Edge,
            ShapeType::Face,
            ShapeType::Shell,
            ShapeType::Solid,
            ShapeType::Compound,
        ] {
            let mut distinct: std::collections::HashSet<usize> = std::collections::HashSet::new();
            for s in shapes_of(&shape, t) {
                distinct.insert(s.shape_addr());
            }
            println!(
                "  CENSUS {t:?} occ={} pairs={} tshapes={}",
                occ.get(&t).copied().unwrap_or(0),
                pairs.get(&t).copied().unwrap_or(0),
                distinct.len()
            );
        }
    }

    // `--iescan`: `ShapeAnalysis_Wire::CheckIntersectingEdges` over every face,
    // wire and adjacent edge pair of the read shape. The OCCT half is
    // `zz_fixwire_modes <file> scan`; both print the accepted points with their
    // 3D position, so the two files diff per intersection instead of per face
    // index.
    if args.iter().any(|a| a == "--iescan") {
        let mut text = String::new();
        for face in faces_of(&shape) {
            for wire in wires_of_face(&face) {
                let nb = edges_of_wire(&wire).len();
                for num in 1..=nb {
                    let chk = occt_topo::shhealing::check_intersecting_edges(
                        &wire, &face, num, 1.0e-7,
                    );
                    if chk.points3d.is_empty() {
                        continue;
                    }
                    let mut line = format!("IE num={num} nb={nb} nbp={}", chk.points3d.len());
                    if let Some((x1, y1, z1, x2, y2, z2)) = shape_bnd_box(&face).get() {
                        line.push_str(&format!(
                            " fbox=({x1:.9},{y1:.9},{z1:.9},{x2:.9},{y2:.9},{z2:.9})"
                        ));
                    }
                    for (k, p) in chk.points3d.iter().enumerate() {
                        let q2 = &chk.points2d[k];
                        line.push_str(&format!(
                            " [p1={:.17} p2={:.17} tr1={} tr2={} p3=({:.12},{:.12},{:.12})]",
                            q2.param_on_first(),
                            q2.param_on_second(),
                            q2.transition_of_first().position_on_curve() as i32,
                            q2.transition_of_second().position_on_curve() as i32,
                            p.x(),
                            p.y(),
                            p.z()
                        ));
                    }
                    text.push_str(&line);
                    text.push('\n');
                }
            }
        }
        match out.as_ref() {
            Some(path) => {
                if let Err(err) = fs::write(path, text) {
                    eprintln!("record_dump: write {}: {err}", path.display());
                    return ExitCode::from(1);
                }
                return ExitCode::SUCCESS;
            }
            None => {
                print!("{text}");
                return ExitCode::SUCCESS;
            }
        }
    }

    let (stage, read_back) = match rt.as_deref() {        None => ("read", shape.clone()),
        Some("iges") => {
            let mid = match mid {
                Some(m) => PathBuf::from(m),
                None => {
                    eprintln!("record_dump: --rt iges needs --mid <path>");
                    return ExitCode::from(2);
                }
            };
            if let Err(err) = fs::write(&mid, write_shape_iges(&shape)) {
                eprintln!("record_dump: write {}: {err}", mid.display());
                return ExitCode::from(1);
            }
            stamp("iges_write");
            match read_iges_shape(&mid.to_string_lossy()) {
                Ok(s) => {
                    stamp("iges_reread");
                    ("rt-iges", s)
                }
                Err(err) => {
                    eprintln!("record_dump: re-read {}: {err}", mid.display());
                    let Some(out) = out.as_ref() else {
                        return ExitCode::from(1);
                    };
                    return write_absent(out, "rt-iges", &input, defl, ang);
                }
            }
        }
        Some("iges1") => {
            let mid = match mid {
                Some(m) => PathBuf::from(m),
                None => {
                    eprintln!("record_dump: --rt iges1 needs --mid <path>");
                    return ExitCode::from(2);
                }
            };
            let mut synthetic = BRepModel::new();
            synthetic.add("Shape", shape.clone());
            if let Err(err) = fs::write(&mid, write_iges_with_mode(&synthetic, 1)) {
                eprintln!("record_dump: write {}: {err}", mid.display());
                return ExitCode::from(1);
            }
            match read_iges_shape(&mid.to_string_lossy()) {
                Ok(s) => ("rt-iges1", s),
                Err(err) => {
                    eprintln!("record_dump: re-read {}: {err}", mid.display());
                    let Some(out) = out.as_ref() else {
                        return ExitCode::from(1);
                    };
                    return write_absent(out, "rt-iges1", &input, defl, ang);
                }
            }
        }
        Some("step") => {
            let mid = match mid {
                Some(m) => PathBuf::from(m),
                None => {
                    eprintln!("record_dump: --rt step needs --mid <path>");
                    return ExitCode::from(2);
                }
            };
            let target = match &model {
                Some(m) => occt_exchange::brep_exchange::document_shape(m),
                None => Some(shape.clone()),
            };
            let Some(target) = target else {
                eprintln!("record_dump: --rt step: the document holds no shape");
                return ExitCode::from(1);
            };
            // OCCT's half of this mode is `STEPControl_Writer`
            // (`specs/occt_probe/modes_record.cpp:308-309`:
            // `Transfer(theShape, STEPControl_AsIs)`), so the port half runs the
            // same pipeline - the write actor, where `IsAssembly` decides the
            // product/NAUO structure - rather than the flat model serializer.
            let mut writer = StepControlWriter::new();
            let tr = writer.transfer(&target, StepModelType::AsIs);
            if tr != occt_exchange::if_select::enums::ReturnStatus::RetDone {
                eprintln!("record_dump: --rt step transfer failed: {tr:?}");
                return ExitCode::from(1);
            }
            stamp("step_transfer");
            let wr = writer.write(&mid);
            if wr != occt_exchange::if_select::enums::ReturnStatus::RetDone {
                eprintln!("record_dump: write {} failed: {wr:?}", mid.display());
                return ExitCode::from(1);
            }
            stamp("step_write");
            match read_step_file(&mid.to_string_lossy()) {
                Ok(m) => match document_shape(&m) {
                    Some(s) => {
                        stamp("step_reread");
                        ("rt-step", s)
                    }
                    None => {
                        eprintln!("record_dump: re-read {} produced no shapes", mid.display());
                        return ExitCode::from(1);
                    }
                },
                Err(err) => {
                    eprintln!("record_dump: re-read {}: {err}", mid.display());
                    return ExitCode::from(1);
                }
            }
        }
        Some("brep") => {
            let mid = match mid {
                Some(m) => PathBuf::from(m),
                None => {
                    eprintln!("record_dump: --rt brep needs --mid <path>");
                    return ExitCode::from(2);
                }
            };
            if let Err(err) = write_brep_file(&shape, &mid) {
                eprintln!("record_dump: write {}: {err}", mid.display());
                return ExitCode::from(1);
            }
            match read_brep_file(&mid) {
                Ok(s) => ("rt-brep", s),
                Err(err) => {
                    eprintln!("record_dump: re-read {}: {err}", mid.display());
                    return ExitCode::from(1);
                }
            }
        }
        Some(other) => {
            eprintln!("record_dump: unknown --rt {other}");
            return ExitCode::from(2);
        }
    };

    stamp("roundtrip_ready");
    if let Some(want) = face_uv {        face_uv_census(&read_back, &want, 1.0e-6, pt_uv);
    }
    if edge_dump {
        edge_rep_census(&read_back);
        if out.is_none() && !orient {
            return ExitCode::SUCCESS;
        }
    }
    if vertex_dump {
        vertex_rep_census(&read_back);
        if out.is_none() && !orient && !edge_dump {
            return ExitCode::SUCCESS;
        }
    }
    if orient {
        orient_census(&read_back, raw_orient);
        if out.is_none() && !infsolid {
            return ExitCode::SUCCESS;
        }
    }
    if infsolid {
        inf_solid_census(&read_back);
        if out.is_none() {
            return ExitCode::SUCCESS;
        }
    }
    if solidrep {
        solid_rep_census(&read_back);
        if out.is_none() {
            return ExitCode::SUCCESS;
        }
    }
    if let Some(p) = ptin {
        // Diagnostic: classify one point against one solid of the loaded shape
        // with the port's `BRepClass3d_SClassifier::Perform`, so a single
        // vertex verdict can be compared with the probe's `--collect` line that
        // reports the same point.
        let mut solids = Vec::new();
        fn walk_solids(shape: &TopoShape, out: &mut Vec<TopoShape>) {
            if shape.shape_type() == ShapeType::Solid {
                out.push(shape.clone());
                return;
            }
            for child in shape.tshape.read().expect("lock").children.clone() {
                walk_solids(&child, out);
            }
        }
        walk_solids(&read_back, &mut solids);
        match solids.get(ptin_solid) {
            Some(solid) => {
                // `CollectSolids` classifies against a solid built from shell1
                // alone (`ShapeFix_Solid.cxx:158-170`), not the whole solid, so
                // `--shell n` rebuilds that same one-shell solid.
                let target = match ptin_shell {
                    Some(n) => {
                        let shells = occt_topo::topo_tools::explorer_shapes(
                            solid,
                            ShapeType::Shell,
                        );
                        match shells.get(n) {
                            Some(shell) => {
                                let mut body = shell.clone();
                                if !body.free() {
                                    body.set_free(true);
                                }
                                occt_topo::builder::TopoBuilder::new()
                                    .make_solid(&[occt_topo::shape::Shell(body)])
                                    .0
                            }
                            None => {
                                println!("PTIN solid={ptin_solid} shell={n} missing");
                                return ExitCode::SUCCESS;
                            }
                        }
                    }
                    None => solid.clone(),
                };
                let mut sc = occt_topo::brep_class3d::SolidClassifier::new();
                sc.load(target);
                sc.perform(&occt_core::gp::GpPnt::new(p[0], p[1], p[2]), 1e-7);
                println!(
                    "PTIN solid={ptin_solid} shell={} p={:.17},{:.17},{:.17} state={}",
                    ptin_shell
                        .map(|n| n.to_string())
                        .unwrap_or_else(|| "all".to_string()),
                    p[0],
                    p[1],
                    p[2],
                    sc.state() as i32
                );
            }
            None => println!("PTIN solid={ptin_solid} missing"),
        }
        if out.is_none() {
            return ExitCode::SUCCESS;
        }
    }
    if cs_fix {
        // Diagnostic only: replay `ShapeFix_Solid::CreateSolids` on every
        // multi-shell solid of the loaded shape and print the grouping it
        // produces, so `ShapeFix_Solid.cxx:115-456` can be diffed against the
        // probe's `--collect` on the same file. The probe also walks solids
        // (`modes_classify.cpp:433-443`): `CollectSolids` is fed one solid's
        // shells, never the shells of a whole compound.
        let mut solids_src = Vec::new();
        fn walk_solids(shape: &TopoShape, out: &mut Vec<TopoShape>) {
            if shape.shape_type() == ShapeType::Solid {
                out.push(shape.clone());
                return;
            }
            for child in shape.tshape.read().expect("lock").children.clone() {
                walk_solids(&child, out);
            }
        }
        walk_solids(&read_back, &mut solids_src);
        let mut multi = 0;
        for (si, solid) in solids_src.iter().enumerate() {
            let shells = occt_topo::topo_tools::explorer_shapes(solid, ShapeType::Shell);
            if shells.len() < 2 {
                continue;
            }
            multi += 1;
            println!("CSFIX solid={si} shells={}", shells.len());
            match occt_topo::shhealing::create_solids(solid) {
                Some(parts) => {
                    for (i, part) in parts.iter().enumerate() {
                        let sh = occt_topo::topo_tools::explorer_shapes(part, ShapeType::Shell).len();
                        let fa = occt_topo::topo_tools::explorer_shapes(part, ShapeType::Face).len();
                        let b = bbox_text(part);
                        println!(
                            "CSFIX solid={si} i={i} type={} shells={sh} faces={fa} bbox=[{} {} {} {} {} {}]",
                            type_name(part.shape_type()),
                            g17(b[0]),
                            g17(b[1]),
                            g17(b[2]),
                            g17(b[3]),
                            g17(b[4]),
                            g17(b[5])
                        );
                    }
                }
                None => println!("CSFIX solid={si} parts=0"),
            }
        }
        println!("CSFIX solids={} multi={multi}", solids_src.len());
        if out.is_none() {
            return ExitCode::SUCCESS;
        }
    }
    if face_uv.is_some() && out.is_none() {
        return ExitCode::SUCCESS;
    }
    if (face_edges.is_some() || lack_rep) && out.is_none() {
        // `--facedges` prints to stdout and needs no output path.
        match render(&read_back, stage, &input, &PathBuf::new(), defl, ang, statuses, facemesh, facevol, face_edges, &face_edges_all, lack_rep) {
            Ok(()) => return ExitCode::SUCCESS,
            Err(err) => {
                eprintln!("record_dump: facedges {}: {err}", input);
                return ExitCode::from(1);
            }
        }
    }
    let out = match out {
        Some(o) => o,
        None => unreachable!("guarded by the argument count check above"),
    };
    match render(&read_back, stage, &input, &out, defl, ang, statuses, facemesh, facevol, face_edges, &face_edges_all, lack_rep) {
        Ok(()) => {
            stamp("record_written");
            ExitCode::SUCCESS
        }
        Err(err) => {
            eprintln!("record_dump: write {}: {err}", out.display());
            ExitCode::from(1)
        }
    }
}
