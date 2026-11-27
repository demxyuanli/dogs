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
use occt_topo::topo_tools::{edges_of_wire, faces_of, shape_counts, wires_of_face};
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
) -> std::io::Result<()> {
    let mut s = String::new();
    s.push_str("RECORD v1\n");
    s.push_str(&format!("STAGE {stage}\n"));
    s.push_str(&format!("INPUT {input}\n"));
    s.push_str(&format!("TYPE {}\n", type_name(shape.shape_type())));

    // `TopExp::MapShapes` counts the root when its type matches, and the port's
    // own census (`all_subshapes`) already includes it.
    let counts = shape_counts(shape);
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

    let analyzer = Analyzer::new(shape.clone());
    s.push_str(&format!("VALID {}\n", if analyzer.is_valid() { 1 } else { 0 }));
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
    }
    rows.sort();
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
    s.push_str("END\n");
    fs::write(out, s)?;
    println!("RECORD {stage} faces={} out={}", rows.len(), out.display());
    Ok(())
}

/// Diagnostic only (stdout, not the record): `--faceuv x0 y0 z0 x1 y1 z1`
/// picks the face whose `BRepBndLib::Add(face, box, false)` matches that box
/// (the probe's `--facepc` selector) and prints the face's
/// `BRepTools::UVBounds` plus each edge's pcurve range and 2d pcurve box, so a
/// bbox mismatch can be traced to the range that produced it.
fn face_uv_census(shape: &TopoShape, want: &[f64; 6], tol: f64) {
    for (fi, face) in faces_of(shape).iter().enumerate() {
        let got = bbox_text(&face.0);
        if (0..6).any(|i| (got[i] - want[i]).abs() > tol) {
            continue;
        }
        let ty = BRepTool::face_surface(face)
            .as_ref()
            .map(|s| tname(mesh_surface_type(s.as_ref())))
            .unwrap_or("Other");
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
                        bs.knots.len()
                    );
                    for k in 0..bs.nb_poles() {
                        println!("    P{} {:.17} {:.17}", k + 1, bs.xs[k], bs.ys[k]);
                    }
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
        println!(
            "EDGEREP n={} deg={} spar={} srange={} c3drep={} c3dnull={} cos={} range=[{f:.6},{l:.6}]",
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
        let p = BRepTool::vertex_point(&vert);
        println!(
            "VERTEX n={} p=[{:.17e},{:.17e},{:.17e}] tol={:.17e}",
            i + 1,
            p.x(),
            p.y(),
            p.z(),
            BRepTool::vertex_tolerance(&vert)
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
                "INFSOLID shell={i} ori={} rev={} state={}",
                s.orientation() as i32,
                reversed as u8,
                sc.state() as i32
            );
        }
        i += 1;
    }
}

/// Empty RECORD for a transfer that produced no shape.
///
/// `IGESToBRep_Actor::Transfer` catches `Standard_Failure` and nulls that root
/// (`IGESToBRep_Actor.cxx:193-201`). `XSControl_Reader::OneShape` is then null.
/// The probe writes the same lines from `write_absent_record`.
fn write_absent(out: &std::path::Path, stage: &str, input: &str, defl: f64, ang: f64) -> ExitCode {
    let text = format!(
        "RECORD v1\nSTAGE {stage}\nINPUT {input}\nTYPE Null\nCOUNTS V=0 E=0 W=0 F=0 SH=0 SO=0 CS=0 C=0\nVALID 0\nVOLUME 0\nCENTROID 0 0 0\nAREA 0\nBBOX 0 0 0 0 0 0\nMESH nv=0 nf=0 area=0 defl={defl:.17e} angle={ang:.17e}\nEND\n"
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
        "--faceuv".to_string(),
    ];
    if let (Some(i), Some(v)) = (args.iter().position(|a| a == "--faceuv"), face_uv) {
        for k in 0..6 {
            skip.push(args[i + 1 + k].clone());
        }
        let _ = v;
    }
    for f in ["--defl", "--angle", "--rt", "--mid"] {
        if let Some(v) = get(f) {
            skip.push(v);
        }
    }
    let pos: Vec<&String> = args.iter().filter(|a| !skip.iter().any(|s| s == *a)).collect();
    if pos.len() != 2
        && !((edge_dump || orient || infsolid || vertex_dump || face_uv.is_some())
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
                Some(s) => (s, Some(m)),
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
            Ok(s) => (s, None),
            Err(err) => {
                eprintln!("record_dump: {err}");
                return ExitCode::from(1);
            }
        }
    } else if is_iges {
        match read_iges_shape(&input) {
            Ok(s) => (s, None),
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
            match read_iges_shape(&mid.to_string_lossy()) {
                Ok(s) => ("rt-iges", s),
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
            let wr = writer.write(&mid);
            if wr != occt_exchange::if_select::enums::ReturnStatus::RetDone {
                eprintln!("record_dump: write {} failed: {wr:?}", mid.display());
                return ExitCode::from(1);
            }
            match read_step_file(&mid.to_string_lossy()) {
                Ok(m) => match document_shape(&m) {
                    Some(s) => ("rt-step", s),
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

    if let Some(want) = face_uv {
        face_uv_census(&read_back, &want, 1.0e-6);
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
    if face_uv.is_some() && out.is_none() {
        return ExitCode::SUCCESS;
    }
    let out = match out {
        Some(o) => o,
        None => unreachable!("guarded by the argument count check above"),
    };
    match render(&read_back, stage, &input, &out, defl, ang, statuses, facemesh, facevol) {
        Ok(()) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("record_dump: write {}: {err}", out.display());
            ExitCode::from(1)
        }
    }
}
