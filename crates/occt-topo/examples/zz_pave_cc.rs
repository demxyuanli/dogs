//! Scratch probe: inspect the pave filler state of the second (perpendicular) cut.

use occt_core::gp::{GpAx1, GpAx2, GpAx3, GpDir, GpPnt, GpTrsf};
use occt_topo::abs::ShapeType;
use occt_topo::bop_builder::{boolean, BoolOp};
use occt_topo::bop_occt_util::{face_info_of, nb_source};
use occt_topo::brep_surface::classify_surface;
use occt_topo::brep_tool::BRepTool;
use occt_topo::brepfeat;
use occt_topo::pave_filler::PaveFiller;
use occt_topo::primitives::{BRepPrimBox, BRepPrimCylinder};
use occt_topo::topo_tools::faces_of;
use occt_topo::Face;

fn face_kind(shape: &occt_topo::TopoShape) -> String {
    if shape.shape_type() != ShapeType::Face {
        return format!("{:?}", shape.shape_type());
    }
    BRepTool::face_surface(&Face(shape.clone()))
        .map(|s| format!("{:?}", classify_surface(s.as_ref())))
        .unwrap_or_else(|| "-".into())
}

fn tool_cylinder(a2: &GpAx2, radius: f64, height: f64) -> occt_topo::TopoShape {
    let prim = BRepPrimCylinder::make_cylinder(radius, height);
    let mut t = GpTrsf::identity();
    t.set_transformation_from_to(&a2.to_ax3(), &GpAx3::standard());
    occt_topo::shape_ops::transformed_copy(&prim.solid.0, &t).expect("transform")
}

fn main() {
    let r = 0.3_f64;
    let prim = BRepPrimBox::make_box(2.0, 2.0, 1.0);
    let axis_z = GpAx1::new(
        GpPnt::new(1.0, 1.0, -0.5),
        GpDir::new(0.0, 0.0, 1.0).unwrap(),
    );
    let h1 = brepfeat::through_hole(&prim.solid, &axis_z, r).expect("hole z");
    println!("after hole z: faces={}", faces_of(&h1.shape).len());
    for (i, f) in faces_of(&h1.shape).iter().enumerate() {
        println!("  z{i}: {}", face_kind(&f.0));
    }

    let a2 = GpAx2::new(
        GpPnt::new(1.0, -2.0, 0.5),
        GpDir::new(0.0, 1.0, 0.0).unwrap(),
        GpDir::new(1.0, 0.0, 0.0).unwrap(),
    )
    .expect("ax2");
    let tool = tool_cylinder(&a2, r, 4.0);

    println!("\n--- ring of the Z-hole cylinder face right after the first cut ---");
    {
        let fs = faces_of(&h1.shape);
        for (i, f) in fs.iter().enumerate() {
            let fk = face_kind(&f.0);
            if !fk.contains("Cylinder") {
                continue;
            }
            let face = Face(f.0.clone());
            match occt_topo::fclass2d::FClass2d::new(&face, 1e-7) {
                Ok(cl) => println!(
                    "  face {i}: holes={} ringlen={} points={:?}",
                    cl.hole_rings().len(),
                    cl.outer_ring().map(|r| r.len()).unwrap_or(0),
                    cl.outer_ring()
                        .map(|r| r.iter().map(|p| (p.x(), p.y())).collect::<Vec<_>>())
                        .unwrap_or_default()
                ),
                Err(e) => println!("  face {i}: err {e}"),
            }
            let reg = occt_topo::tgeometry::GeometryRegistry::global();
            let key = occt_topo::tgeometry::GeometryRegistry::shape_key(&face.0);
            for (wi, w) in occt_topo::topo_tools::wires_of_face(&face)
                .iter()
                .enumerate()
            {
                let edges = occt_topo::topo_tools::edges_of_wire(w);
                println!("   wire {wi}: {} edges", edges.len());
                for (ei, e) in edges.iter().enumerate() {
                    let (a, b) = reg.edge_parameters(e);
                    let pc = reg.edge_pcurve(e, key);
                    let ends = pc
                        .as_ref()
                        .map(|pc| (pc.d0(a * 0.0 + a), pc.d0(a + (b - a) * 0.5), pc.d0(b)));
                    println!(
                        "     e{ei}: or={:?} range=[{a:.4},{b:.4}] pc={} samp={:?}",
                        e.orientation(),
                        pc.is_some(),
                        ends.map(|(p, m, q)| ((p.x(), p.y()), (m.x(), m.y()), (q.x(), q.y())))
                    );
                }
            }
        }
    }

    println!("\n--- pave filler: arg(hole_z) vs tool(Y cylinder) ---");
    let mut pf = PaveFiller::new();
    pf.set_arguments(&[h1.shape.clone(), tool.clone()]);
    if let Err(e) = pf.init() {
        println!("init err: {e}");
        return;
    }
    if let Err(e) = pf.perform() {
        println!("perform err: {e}");
    }
    println!("warnings: {:?}", pf.warnings());
    println!("errors: {:?}", pf.errors());

    let ds = pf.ds();
    let n = nb_source(ds);
    println!("source shapes: {n}, interf_ff: {}", ds.interf_ff().len());
    for i in 0..n {
        if !ds
            .shape_info(i)
            .map(|s| s.shape_type() == ShapeType::Face)
            .unwrap_or(false)
        {
            continue;
        }
        let Some(shape) = ds.shape(i) else { continue };
        let info = face_info_of(ds, i);
        let (pin, pon, psc) = info
            .map(|fi| (fi.paves_in().len(), fi.paves_on().len(), fi.paves().len()))
            .unwrap_or((0, 0, 0));
        println!(
            "  face {i}: {} in={pin} on={pon} sc={psc} info={}",
            face_kind(shape),
            info.is_some()
        );
    }

    println!("\n--- direct classification on the cylinders ---");
    {
        let mut ctx = occt_topo::int_tools_full::IntToolsContext::new();
        for (idx, p) in [
            (30usize, GpPnt::new(1.0, 0.7, 0.8)),
            (43usize, GpPnt::new(1.0, 0.7, 0.8)),
            (30usize, GpPnt::new(1.0, 1.3, 0.8)),
            (43usize, GpPnt::new(1.0, 1.3, 0.8)),
        ] {
            let Some(fs) = ds.shape(idx) else { continue };
            let f = Face(fs.clone());
            let proj = ctx.project_point_on_face(&f, &p);
            let state = match &proj {
                Ok(uv) => format!("{:?}", ctx.state_point_face(&f, *uv, 1e-7)),
                Err(e) => format!("proj-err: {e}"),
            };
            let surf_dist = match (&proj, BRepTool::face_surface(&f)) {
                (Ok(uv), Some(s)) => s.d0(uv.0, uv.1).distance(&p),
                _ => f64::NAN,
            };
            let in_on = ctx.is_point_in_on_face(&f, &p, None, 1e-7).unwrap_or(false);
            println!("  face {idx} p=({:.3},{:.3},{:.3}) proj={proj:?} surf_dist={surf_dist:.3e} state={state} in_on={in_on}", p.x(), p.y(), p.z());
        }
    }

    println!("\n--- fclass2d rings ---");
    {
        for idx in [30usize, 43usize] {
            let Some(fs) = ds.shape(idx) else { continue };
            let f = Face(fs.clone());
            match occt_topo::fclass2d::FClass2d::new(&f, 1e-7) {
                Ok(cl) => {
                    let area = |ring: &[occt_core::gp::GpPnt2d]| -> f64 {
                        let mut a = 0.0;
                        for w in ring.windows(2) {
                            a += w[0].x() * w[1].y() - w[1].x() * w[0].y();
                        }
                        0.5 * a
                    };
                    println!(
                        "  face {idx}: holes={} outer_len={} outer_area={:.6}",
                        cl.hole_rings().len(),
                        cl.outer_ring().map(|r| r.len()).unwrap_or(0),
                        cl.outer_ring().map(area).unwrap_or(f64::NAN)
                    );
                    if let Some(r) = cl.outer_ring() {
                        println!(
                            "    outer points: {:?}",
                            r.iter().map(|p| (p.x(), p.y())).collect::<Vec<_>>()
                        );
                    }
                    for (k, h) in cl.hole_rings().iter().enumerate() {
                        println!("    hole {k}: len={} area={:.6}", h.len(), area(h));
                    }
                }
                Err(e) => println!("  face {idx}: classifier err {e}"),
            }
        }
    }

    println!("\n--- face 30 wire/edge pcurves ---");
    {
        let Some(fs) = ds.shape(30) else { return };
        let f = Face(fs.clone());
        let reg = occt_topo::tgeometry::GeometryRegistry::global();
        let key = occt_topo::tgeometry::GeometryRegistry::shape_key(&f.0);
        for (wi, w) in occt_topo::topo_tools::wires_of_face(&f).iter().enumerate() {
            println!("  wire {wi}:");
            let edges = occt_topo::topo_tools::edges_of_wire(w);
            for (ei, e) in edges.iter().enumerate() {
                let pc = reg.edge_pcurve(e, key);
                let (a, b) = BRepTool::edge_parameters(&occt_topo::Edge(e.clone().into()));
                let samp = pc
                    .as_ref()
                    .map(|pc| (pc.d0(pc.first_parameter()), pc.d0(pc.last_parameter())));
                println!(
                    "    e{ei}: or={:?} range=[{a:.4},{b:.4}] pcurve={} ends={:?}",
                    e.orientation(),
                    pc.is_some(),
                    samp.map(|(p, q)| ((p.x(), p.y()), (q.x(), q.y())))
                );
            }
        }
    }

    println!("\n--- interf_ff curves ---");
    for (k, ff) in ds.interf_ff().iter().enumerate() {
        let (n1, n2) = ff.indices();
        println!(
            "  ff {k}: faces {n1}({}) {n2}({}) curves={}",
            ds.shape(n1).map(|s| face_kind(s)).unwrap_or_default(),
            ds.shape(n2).map(|s| face_kind(s)).unwrap_or_default(),
            ff.curves().len()
        );
        for (j, c) in ff.curves().iter().enumerate() {
            let (t1, t2) = c.range();
            println!(
                "    curve {j}: range=[{t1:.4},{t2:.4}] pcurve1={} pcurve2={} pbs={}",
                c.pcurve1()
                    .map(|p| format!(
                        "deg{:?}/np{}",
                        p.bspline_degree(),
                        p.bspline_poles2d().map_or(0, |(q, _)| q.len())
                    ))
                    .unwrap_or_else(|| "none".into()),
                c.pcurve2()
                    .map(|p| format!(
                        "deg{:?}/np{}",
                        p.bspline_degree(),
                        p.bspline_poles2d().map_or(0, |(q, _)| q.len())
                    ))
                    .unwrap_or_else(|| "none".into()),
                c.pave_blocks().len()
            );
            for (m, pb) in c.pave_blocks().iter().enumerate() {
                println!(
                    "      pb {m}: edge={} range=[{:.4},{:.4}] has_edge={}",
                    pb.edge(),
                    pb.first,
                    pb.last,
                    pb.has_edge()
                );
                if let Some(es) = ds.shape(pb.edge()) {
                    let ed = occt_topo::Edge(es.clone());
                    let (v1, v2) = occt_topo::topo_tools::edge_vertices(&ed);
                    let pt = |v: Option<occt_topo::Vertex>| {
                        v.map(|v| {
                            let p = BRepTool::vertex_point(&v);
                            (p.x(), p.y(), p.z())
                        })
                    };
                    let uv_of = |fi: usize| {
                        ds.shape(fi).and_then(|fs| {
                            let f = Face(fs.clone());
                            occt_topo::boptools_2d::curve_on_surface_range(&ed, &f).map(
                                |(c2, a, b)| {
                                    ((c2.d0(a).x(), c2.d0(a).y()), (c2.d0(b).x(), c2.d0(b).y()))
                                },
                            )
                        })
                    };
                    println!(
                        "        v0={:?} v1={:?} uv1={:?} uv2={:?}",
                        pt(v1),
                        pt(v2),
                        uv_of(n1),
                        uv_of(n2)
                    );
                }
            }
            let mid = 0.5 * (t1 + t2);
            let Some(curve3d) = c.curve().cloned() else {
                continue;
            };
            let p = curve3d.d0(mid);
            let mut ctx = occt_topo::int_tools_full::IntToolsContext::new();
            for (which, face_idx, pc) in [
                ("f1", n1, c.pcurve1().cloned()),
                ("f2", n2, c.pcurve2().cloned()),
            ] {
                let Some(fs) = ds.shape(face_idx) else {
                    continue;
                };
                let f = Face(fs.clone());
                let in_on = ctx.is_point_in_on_face(&f, &p, None, 1e-7).unwrap_or(false);
                let uv = pc.as_ref().map(|pc| {
                    let q = pc.d0(mid);
                    (q.x(), q.y())
                });
                let valid2d = match uv {
                    Some(uv) => ctx
                        .is_valid_point_for_face(uv, &f)
                        .map(|b| b.to_string())
                        .unwrap_or_else(|e| format!("err:{e}")),
                    None => "no-pcurve".into(),
                };
                println!(
                    "      {which} face={face_idx} mid={mid:.4} p=({:.4},{:.4},{:.4}) uv={uv:?} in_on={in_on} valid2d={valid2d}",
                    p.x(),
                    p.y(),
                    p.z()
                );
            }
        }
    }

    println!("\n--- boolean cut with the same tool ---");
    match boolean(&h1.shape, &tool, BoolOp::Cut, 1e-6) {
        Ok(res) => {
            println!(
                "cut: faces={} vol={:.9} warnings={:?}",
                faces_of(&res.shape).len(),
                occt_topo::brep_gprop::volume(&res.shape, 0.02),
                res.warnings
            );
            for (k, sh) in occt_topo::topo_tools::shapes_of(&res.shape, ShapeType::Shell)
                .iter()
                .enumerate()
            {
                let sh = occt_topo::Shell(sh.clone());
                match occt_topo::shell_check::validate_shell_closed(&sh) {
                    Ok(()) => println!("  shell {k}: closed"),
                    Err(e) => println!("  shell {k}: OPEN {e}"),
                }
            }
            for (i, f) in faces_of(&res.shape).iter().enumerate() {
                let wires = occt_topo::topo_tools::wires_of_face(f);
                let ne: usize = wires
                    .iter()
                    .map(|w| occt_topo::topo_tools::edges_of_wire(w).len())
                    .sum();
                let analytic = occt_topo::brep_gprop_full::surface_properties(&f.0)
                    .map(|(p, a)| format!("{a:.9}"))
                    .unwrap_or_else(|e| format!("ERR {e}"));
                let adaptive = occt_topo::brep_gprop_full::surface_properties_adaptive(&f.0, 1e-5)
                    .map(|(_, a)| format!("{a:.9}"))
                    .unwrap_or_else(|e| format!("ERR {e}"));
                println!(
                    "  cf{i}: {} area={:.6} exact={analytic} adapt={adaptive} wires={} edges={ne} uv={:?} bb={:?}",
                    face_kind(&f.0),
                    occt_topo::brep_gprop::surface_area(&f.0, 0.02),
                    wires.len(),
                    occt_topo::brep_tools::uv_bounds(f),
                    {
                        let b = occt_topo::bbox_from_geometry::shape_bbox(&f.0);
                        let (a, c) = (b.corner_min(), b.corner_max());
                        ((a.x(), a.y(), a.z()), (c.x(), c.y(), c.z()))
                    }
                );
            }
        }
        Err(e) => println!("cut err: {e}"),
    }

    println!("\n--- pcurves of the cut's cylinder faces ---");
    {
        use occt_topo::bop_builder2::{builder_bop_algo, BoolOp2};
        let b = builder_bop_algo(&[h1.shape.clone()], &[tool.clone()], BoolOp2::Cut);
        {
            let r = b.result().clone();
            let reg = occt_topo::tgeometry::GeometryRegistry::global();
            for (i, f) in faces_of(&r).iter().enumerate() {
                if !face_kind(&f.0).contains("Cylinder") {
                    continue;
                }
                let key = occt_topo::tgeometry::GeometryRegistry::shape_key(&f.0);
                println!("  cf{i} uv={:?}", occt_topo::brep_tools::uv_bounds(f));
                for (wi, w) in occt_topo::topo_tools::wires_of_face(f).iter().enumerate() {
                    let edges = occt_topo::topo_tools::edges_of_wire(w);
                    println!("   wire {wi}: {} edges", edges.len());
                    for (ei, e) in edges.iter().enumerate() {
                        let (a, bb) = reg.edge_parameters(e);
                        let Some(pc) = reg.edge_pcurve(e, key) else {
                            println!("     e{ei}: no pcurve range=[{a},{bb}]");
                            continue;
                        };
                        let mut uv = Vec::new();
                        for k in 0..5 {
                            let t = a + (bb - a) * (k as f64) / 4.0;
                            let p = pc.d0(t);
                            uv.push((p.x(), p.y()));
                        }
                        let c3 = reg.edge_curve(e).map(|c| {
                            let p0 = c.d0(a);
                            let p1 = c.d0(bb);
                            ((p0.x(), p0.y(), p0.z()), (p1.x(), p1.y(), p1.z()))
                        });
                        println!(
                            "     e{ei}: or={:?} range=[{a:.6},{bb:.6}] uv={uv:?} p3={c3:?}",
                            e.orientation()
                        );
                    }
                }
            }
        }
    }

    println!("\n--- numeric green integral over the cut's cylinder pcurves ---");
    {
        use occt_topo::bop_builder2::{builder_bop_algo, BoolOp2};
        let b = builder_bop_algo(&[h1.shape.clone()], &[tool.clone()], BoolOp2::Cut);
        let r = b.result().clone();
        let reg = occt_topo::tgeometry::GeometryRegistry::global();
        for (i, f) in faces_of(&r).iter().enumerate() {
            if !face_kind(&f.0).contains("Cylinder") {
                continue;
            }
            let key = occt_topo::tgeometry::GeometryRegistry::shape_key(&f.0);
            let (mut s_plus, mut s_minus) = (0.0f64, 0.0f64);
            for w in occt_topo::topo_tools::wires_of_face(f).iter() {
                for e in occt_topo::topo_tools::edges_of_wire(w).iter() {
                    let (a, bb) = reg.edge_parameters(e);
                    let Some(pc) = reg.edge_pcurve(e, key) else {
                        continue;
                    };
                    let n = 4000;
                    let mut acc = 0.0;
                    for k in 0..=n {
                        let t = a + (bb - a) * (k as f64) / (n as f64);
                        let (p, d1) = pc.d1(t);
                        let wgt = if k == 0 || k == n { 0.5 } else { 1.0 };
                        acc += wgt * d1.y() * p.x();
                    }
                    acc *= (bb - a) / (n as f64);
                    if e.orientation().is_reversed() {
                        s_minus += acc;
                    } else {
                        s_plus += acc;
                    }
                }
            }
            println!(
                "  cf{i}: green R*(+{s_plus:.9} - {s_minus:.9}) = {:.9} | R*(-+ +-) = {:.9}",
                0.3 * (s_plus - s_minus),
                0.3 * (s_minus - s_plus)
            );
        }
    }

    println!("\n--- CyCy curve / pcurve accuracy on the cut's Z-cylinder face ---");
    {
        use occt_topo::bop_builder2::{builder_bop_algo, BoolOp2};
        let b = builder_bop_algo(&[h1.shape.clone()], &[tool.clone()], BoolOp2::Cut);
        let r = b.result().clone();
        let reg = occt_topo::tgeometry::GeometryRegistry::global();
        for (i, f) in faces_of(&r).iter().enumerate() {
            if !face_kind(&f.0).contains("Cylinder") {
                continue;
            }
            let uv = occt_topo::brep_tools::uv_bounds(f);
            if !(uv.3 > 1.4) {
                continue;
            }
            let key = occt_topo::tgeometry::GeometryRegistry::shape_key(&f.0);
            println!("  cf{i} uv={:?}", uv);
            for w in occt_topo::topo_tools::wires_of_face(f).iter() {
                for e in occt_topo::topo_tools::edges_of_wire(w).iter() {
                    let (a, bb) = reg.edge_parameters(e);
                    let (Some(pc), Some(c3)) = (reg.edge_pcurve(e, key), reg.edge_curve(e)) else {
                        continue;
                    };
                    let mut dv_pc = 0.0f64;
                    let mut d3 = 0.0f64;
                    let mut d_surf = 0.0f64;
                    let n = 40;
                    for k in 0..=n {
                        let t = a + (bb - a) * (k as f64) / (n as f64);
                        let puv = pc.d0(t);
                        let u = puv.x();
                        let v = puv.y();
                        let analytic = 1.0 + 0.3 * u.sin().abs();
                        dv_pc = dv_pc.max((v - analytic).abs());
                        let p = c3.d0(t);
                        let z2 = ((p.x() - 1.0).powi(2) + (p.y() - 1.0).powi(2)).sqrt() - 0.3;
                        let y2 = ((p.x() - 1.0).powi(2) + (p.z() - 0.5).powi(2)).sqrt() - 0.3;
                        d3 = d3.max(z2.abs().max(y2.abs()));
                        d_surf = d_surf.max(z2.abs());
                    }
                    println!(
                        "    e l=[{a:.4},{bb:.4}] or={:?} max|dv_pcurve|={dv_pc:.3e} max|d3-cyl|={d3:.3e}",
                        e.orientation()
                    );
                }
            }
        }
    }

    println!("\n--- CyCy pcurve vs projection profile ---");
    {
        use occt_topo::bop_builder2::{builder_bop_algo, BoolOp2};
        let b = builder_bop_algo(&[h1.shape.clone()], &[tool.clone()], BoolOp2::Cut);
        let r = b.result().clone();
        let reg = occt_topo::tgeometry::GeometryRegistry::global();
        for (i, f) in faces_of(&r).iter().enumerate() {
            if !face_kind(&f.0).contains("Cylinder") {
                continue;
            }
            let uv = occt_topo::brep_tools::uv_bounds(f);
            if !(uv.3 > 1.4) {
                continue;
            }
            let key = occt_topo::tgeometry::GeometryRegistry::shape_key(&f.0);
            println!("  cf{i} uv={:?}", uv);
            for w in occt_topo::topo_tools::wires_of_face(f).iter() {
                for e in occt_topo::topo_tools::edges_of_wire(w).iter() {
                    let (a, bb) = reg.edge_parameters(e);
                    let (Some(pc), Some(c3)) = (reg.edge_pcurve(e, key), reg.edge_curve(e)) else {
                        continue;
                    };
                    if bb - a < 1.0 {
                        continue;
                    }
                    let deg = pc.bspline_degree();
                    let npole = pc.bspline_poles2d().map_or(0, |(p, _)| p.len());
                    let nknot = pc.bspline_knots2d().map_or(0, |k| k.len());
                    println!(
                        "   e l=[{a:.4},{bb:.4}] deg={deg:?} npoles={npole} nknots={nknot} lin={} circ={}",
                        pc.gp_lin2d().is_some(),
                        pc.gp_circ2d().is_some()
                    );
                    let mut worst: f64 = 0.0;
                    let mut worst_t = 0.0;
                    for k in 0..=200 {
                        let t = a + (bb - a) * (k as f64) / 200.0;
                        let puv = pc.d0(t);
                        let p = c3.d0(t);
                        let mut up = (p.y() - 1.0).atan2(p.x() - 1.0);
                        if up < 0.0 {
                            up += std::f64::consts::TAU;
                        }
                        let mut dv = puv.y() - (p.z() + 0.5);
                        let mut du = puv.x() - up;
                        if du.abs() > std::f64::consts::PI {
                            du -= std::f64::consts::TAU * du.signum();
                        }
                        if du.abs() > worst {
                            worst = du.abs();
                            worst_t = t;
                        }
                        if dv.abs() > 0.5 {
                            dv = 0.0;
                        }
                        if dv.abs() > worst {
                            worst = dv.abs();
                            worst_t = t;
                        }
                    }
                    println!("     dense max|d|={worst:.3e} at t={worst_t:.5}");
                    if let Some(surf) = occt_topo::brep_tool::BRepTool::face_surface(f) {
                        let mut cache = occt_topo::pcurve_full::ProjectorCache::default();
                        if let Some(fresh) =
                            occt_topo::pcurve_full::project_curve_on_surface_perform(
                                c3.as_ref(),
                                surf.as_ref(),
                                a,
                                bb,
                                1e-7,
                                -1.0,
                                -1.0,
                                &mut cache,
                            )
                        {
                            let fdeg = fresh.bspline_degree();
                            let fnp = fresh.bspline_poles2d().map_or(0, |(p, _)| p.len());
                            let mut w: f64 = 0.0;
                            let mut wv: f64 = 0.0;
                            for k in 0..=200 {
                                let t = a + (bb - a) * (k as f64) / 200.0;
                                let d = fresh.d0(t).distance(&pc.d0(t));
                                if d > w {
                                    w = d;
                                }
                                let ex = c3.d0(t);
                                let mut vv = fresh.d0(t).y() - (ex.z() + 0.5);
                                if vv.abs() > 0.5 {
                                    vv = 0.0;
                                }
                                if vv.abs() > wv {
                                    wv = vv.abs();
                                }
                            }
                            println!(
                                "     fresh deg={fdeg:?} npoles={fnp} max|fresh-pc|={w:.3e} max|fresh_v-exact_v|={wv:.3e}"
                            );
                            let sk = pc.bspline_knots2d().map(|k| {
                                let mut d: Vec<f64> = Vec::new();
                                for x in k {
                                    if d.last().map_or(true, |p: &f64| (*p - *x).abs() > 1e-12) {
                                        d.push(*x);
                                    }
                                }
                                d
                            });
                            let fk = fresh.bspline_knots2d().map(|k| {
                                let mut d: Vec<f64> = Vec::new();
                                for x in k {
                                    if d.last().map_or(true, |p: &f64| (*p - *x).abs() > 1e-12) {
                                        d.push(*x);
                                    }
                                }
                                d
                            });
                            println!("     stored knots={sk:?}");
                            println!("     fresh  knots={fk:?}");
                        } else {
                            println!("     fresh projection None");
                        }
                    }
                    for k in 0..23 {
                        let t = a + (bb - a) * (k as f64) / 22.0;
                        let puv = pc.d0(t);
                        let p = c3.d0(t);
                        let mut up = (p.y() - 1.0).atan2(p.x() - 1.0);
                        if up < 0.0 {
                            up += std::f64::consts::TAU;
                        }
                        println!(
                            "     node{i} t={t:.5} pc=({:.9},{:.9}) exact=({:.9},{:.9}) dv={:+.3e}",
                            puv.x(),
                            puv.y(),
                            up,
                            p.z() + 0.5,
                            puv.y() - (p.z() + 0.5)
                        );
                    }
                    for k in 0..=6 {
                        let t = a + (bb - a) * (k as f64) / 6.0;
                        let puv = pc.d0(t);
                        let p = c3.d0(t);
                        let up = (p.y() - 1.0).atan2(p.x() - 1.0);
                        let mut up = if up < 0.0 {
                            up + std::f64::consts::TAU
                        } else {
                            up
                        };
                        if (up - std::f64::consts::TAU).abs() < 1e-6 {
                            up = 0.0;
                        }
                        let vp = p.z() + 0.5;
                        println!(
                            "     t={t:.5} uv=({:.9},{:.9}) proj=({:.9},{:.9}) dv={:+.3e}",
                            puv.x(),
                            puv.y(),
                            up,
                            vp,
                            puv.y() - vp
                        );
                    }
                }
            }
        }
    }

    println!("\n--- builder internals (Cut) ---");
    {
        use occt_topo::bop_builder2::{builder_bop_algo, BoolOp2};
        let b = builder_bop_algo(&[h1.shape.clone()], &[tool.clone()], BoolOp2::Cut);
        println!("errors={:?} warnings={:?}", b.errors(), b.warnings());
        let ds = b.ds();
        for i in 0..nb_source(ds) {
            let Some(si) = ds.shape_info(i) else { continue };
            if si.shape_type() != ShapeType::Solid {
                continue;
            }
            let s = si.shape().clone();
            println!("src solid {i}:");
            match b.history().image(&s) {
                Some(imgs) => {
                    println!("  images={}", imgs.len());
                    for (j, im) in imgs.iter().enumerate() {
                        println!(
                            "   img{j}: {:?} faces={} area={:.6}",
                            im.shape_type(),
                            faces_of(im).len(),
                            occt_topo::brep_gprop::surface_area(im, 0.02)
                        );
                        for f in faces_of(im) {
                            println!(
                                "      {} area={:.6} uv={:?}",
                                face_kind(&f.0),
                                occt_topo::brep_gprop::surface_area(&f.0, 0.02),
                                occt_topo::brep_tools::uv_bounds(&f)
                            );
                        }
                    }
                }
                None => println!("  no image"),
            }
            match b.in_parts().get(&occt_topo::bop_occt_util::shape_key(&s)) {
                Some(parts) => {
                    println!("  in_parts={}", parts.len());
                    for p in parts {
                        println!(
                            "   part {} area={:.6} uv={:?}",
                            face_kind(p),
                            occt_topo::brep_gprop::surface_area(p, 0.02),
                            occt_topo::brep_tools::uv_bounds(&Face(p.clone()))
                        );
                    }
                }
                None => println!("  no in_parts"),
            }
        }
        println!("result children:");
        for ch in occt_topo::bop_occt_util::iter_children(b.result()) {
            println!(
                "  {:?} faces={} area={:.6} closed={:?}",
                ch.shape_type(),
                faces_of(&ch).len(),
                occt_topo::brep_gprop::surface_area(&ch, 0.02),
                if ch.shape_type() == ShapeType::Shell {
                    Some(
                        occt_topo::shell_check::validate_shell_closed(&occt_topo::Shell(
                            ch.clone(),
                        ))
                        .is_ok(),
                    )
                } else {
                    None
                }
            );
        }
    }

    println!("\n--- BuilderSolid reproduction (Cut) ---");
    {
        use occt_topo::bop_builder2::{builder_bop_algo, BoolOp2};
        use occt_topo::bop_occt_util::{both_orientations, shape_key};
        let b = builder_bop_algo(&[h1.shape.clone()], &[tool.clone()], BoolOp2::Cut);
        let mut sols: Vec<occt_topo::TopoShape> = Vec::new();
        for i in 0..nb_source(b.ds()) {
            let Some(si) = b.ds().shape_info(i) else {
                continue;
            };
            if si.shape_type() == ShapeType::Solid {
                sols.push(si.shape().clone());
            }
        }
        for solid in sols {
            let label = "src";
            let mut sfs: Vec<occt_topo::TopoShape> = Vec::new();
            for f in faces_of(&solid) {
                match b.history().image(&f.0) {
                    Some(imgs) => sfs.extend(imgs.iter().cloned()),
                    None => sfs.push(f.0.clone()),
                }
            }
            let inparts = b
                .in_parts()
                .get(&shape_key(&solid))
                .cloned()
                .unwrap_or_default();
            println!(
                "{label}: draft faces={} in_parts={}",
                sfs.len(),
                inparts.len()
            );
            for f in sfs.iter() {
                println!(
                    "   draft {} area={:.6} uv={:?}",
                    face_kind(f),
                    occt_topo::brep_gprop::surface_area(f, 0.02),
                    occt_topo::brep_tools::uv_bounds(&Face(f.clone()))
                );
            }
            for f in &inparts {
                for g in both_orientations(f) {
                    sfs.push(g);
                }
            }
            let mut bs = occt_topo::builder_solid::BuilderSolid::new();
            {
                let mut mef: std::collections::HashMap<usize, Vec<usize>> =
                    std::collections::HashMap::new();
                let mut order: Vec<usize> = Vec::new();
                for (i, f) in sfs.iter().enumerate() {
                    for w in occt_topo::topo_tools::wires_of_face(&Face(f.clone())) {
                        for e in occt_topo::topo_tools::edges_of_wire(&w) {
                            let k = e.0.shape_addr();
                            if !mef.contains_key(&k) {
                                order.push(k);
                            }
                            mef.entry(k).or_default().push(i);
                        }
                    }
                }
                println!("  mef edges={}", order.len());
                {
                    let mut gkeys: std::collections::HashMap<
                        ((i64, i64, i64), (i64, i64, i64)),
                        Vec<usize>,
                    > = std::collections::HashMap::new();
                    let mut edges_by_addr: std::collections::HashMap<usize, occt_topo::Edge> =
                        std::collections::HashMap::new();
                    for f in sfs.iter() {
                        for w in occt_topo::topo_tools::wires_of_face(&Face(f.clone())) {
                            for e in occt_topo::topo_tools::edges_of_wire(&w) {
                                edges_by_addr.entry(e.0.shape_addr()).or_insert(e);
                            }
                        }
                    }
                    let q = |p: occt_core::gp::GpPnt| {
                        (
                            (p.x() / 1e-6).round() as i64,
                            (p.y() / 1e-6).round() as i64,
                            (p.z() / 1e-6).round() as i64,
                        )
                    };
                    for (addr, e) in &edges_by_addr {
                        let (a, b) = occt_topo::topo_tools::edge_vertices(e);
                        let k = match (a, b) {
                            (Some(a), Some(b)) => {
                                let (ka, kb) = (
                                    q(occt_topo::topo_tools::vertex_position(&a)),
                                    q(occt_topo::topo_tools::vertex_position(&b)),
                                );
                                if ka <= kb {
                                    (ka, kb)
                                } else {
                                    (kb, ka)
                                }
                            }
                            _ => ((0, 0, 0), (0, 0, 0)),
                        };
                        gkeys.entry(k).or_default().push(*addr);
                    }
                    println!("  distinct geometric edge keys={}", gkeys.len());
                    for (k, addrs) in &gkeys {
                        if addrs.len() > 1 {
                            println!("   shared gkey {k:?} edges={addrs:?}");
                        }
                    }
                    let deg: Vec<_> = gkeys
                        .iter()
                        .filter(|(k, _)| k.0 == k.1)
                        .map(|(k, v)| (k, v))
                        .collect();
                    println!("  degenerate (closed) gkeys={}", deg.len());
                }
                for k in &order {
                    let lf = &mef[k];
                    if lf.len() <= 2 {
                        println!(
                            "   edge {k} nbF={} faces={:?}",
                            lf.len(),
                            lf.iter()
                                .map(|i| format!(
                                    "{} uv={:?}",
                                    face_kind(&sfs[*i]),
                                    occt_topo::brep_tools::uv_bounds(&Face(sfs[*i].clone()))
                                ))
                                .collect::<Vec<_>>()
                        );
                    }
                }
                let mut ss = occt_topo::shell_splitter::ShellSplitter::new();
                for f in sfs.iter() {
                    if f.is_face() {
                        ss.add_start_element(f.clone());
                    }
                }
                match ss.perform() {
                    Ok(()) => {
                        println!("  splitter shells={}", ss.shells().len());
                        for (i, b) in ss.blocks().iter().enumerate() {
                            println!(
                                "   block{i}: faces={} regular={} loops={}",
                                b.shapes().len(),
                                b.is_regular(),
                                b.loops().len()
                            );
                            for s in b.loops() {
                                println!(
                                    "      shell faces={} open={:?}",
                                    faces_of(s).len(),
                                    occt_topo::algo_tools::AlgoTools::is_open_shell(s)
                                );
                                for f in faces_of(s) {
                                    println!(
                                        "        {} area={:.6} uv={:?}",
                                        face_kind(&f.0),
                                        occt_topo::brep_gprop::surface_area(&f.0, 0.02),
                                        occt_topo::brep_tools::uv_bounds(&f)
                                    );
                                }
                            }
                        }
                    }
                    Err(e) => println!("  splitter err {e}"),
                }
            }
            bs.set_shapes(sfs);
            bs.set_fuzzy(b.fuzzy_value());
            match bs.perform() {
                Ok(()) => {
                    println!(
                        "  loops={} avoided={} internal={}",
                        bs.loops().len(),
                        bs.shapes_to_avoid().len(),
                        bs.loops_internal().len()
                    );
                    for (i, sh) in bs.loops().iter().enumerate() {
                        let kids = occt_topo::bop_occt_util::iter_children(sh);
                        println!(
                            "   loop{i}: children={} unique={} open={:?} inv={:?}",
                            kids.len(),
                            faces_of(sh).len(),
                            occt_topo::algo_tools::AlgoTools::is_open_shell(sh),
                            occt_topo::algo_tools::AlgoTools::is_inverted_solid(&occt_topo::Solid(
                                sh.clone()
                            ))
                        );
                        for c in &kids {
                            println!(
                                "      child or={:?} {} area={:.6} uv={:?}",
                                c.orientation(),
                                face_kind(c),
                                occt_topo::brep_gprop::surface_area(c, 0.02),
                                occt_topo::brep_tools::uv_bounds(&Face(c.clone()))
                            );
                        }
                    }
                    for (i, f) in bs.shapes_to_avoid().iter().enumerate() {
                        println!(
                            "   avoided{i}: {} area={:.6} uv={:?}",
                            face_kind(f),
                            occt_topo::brep_gprop::surface_area(f, 0.02),
                            occt_topo::brep_tools::uv_bounds(&Face(f.clone()))
                        );
                    }
                    println!("  areas={}", bs.areas().len());
                    for (i, ar) in bs.areas().iter().enumerate() {
                        println!(
                            "   area{i}: faces={} vol={:.6}",
                            faces_of(ar).len(),
                            occt_topo::brep_gprop::volume(ar, 0.01)
                        );
                        for f in faces_of(ar) {
                            println!(
                                "      {} area={:.6} uv={:?}",
                                face_kind(&f.0),
                                occt_topo::brep_gprop::surface_area(&f.0, 0.02),
                                occt_topo::brep_tools::uv_bounds(&f)
                            );
                        }
                    }
                }
                Err(e) => println!("  err {e}"),
            }
        }
    }

    let axis_y = GpAx1::new(
        GpPnt::new(1.0, -0.5, 0.5),
        GpDir::new(0.0, 1.0, 0.0).unwrap(),
    );
    let h2 =
        brepfeat::through_hole(&occt_topo::Solid(h1.shape.clone()), &axis_y, r).expect("hole y");
    println!(
        "through_hole: faces={} vol={:.9} vol_fine={:.9}",
        faces_of(&h2.shape).len(),
        h2.volume,
        occt_topo::brep_gprop::volume(&h2.shape, 0.001)
    );
    for (i, f) in faces_of(&h2.shape).iter().enumerate() {
        let tri = occt_topo::brep_gprop::surface_area(&f.0, 0.0005);
        let wires = occt_topo::topo_tools::wires_of_face(f).len();
        let b = occt_topo::bbox_from_geometry::shape_bbox(&f.0).get();
        println!(
            "  FH{i} {} or={:?} tri={:.9} wires={} bb={:?}",
            face_kind(&f.0),
            f.0.orientation(),
            tri,
            wires,
            b
        );
    }

    println!("\n--- internal box cut ---");
    {
        use occt_topo::bop_builder2::{builder_bop_algo, BoolOp2};
        let outer = BRepPrimBox::make_box(1.0, 1.0, 1.0);
        let inner =
            BRepPrimBox::make_box_corner(&GpPnt::new(0.2, 0.2, 0.2), &GpPnt::new(0.8, 0.8, 0.8));
        match boolean(&outer.solid.0, &inner.solid.0, BoolOp::Cut, 1e-6) {
            Ok(res) => println!(
                "cut: faces={} vol={:.9} warnings={:?}",
                faces_of(&res.shape).len(),
                occt_topo::brep_gprop::volume(&res.shape, 0.02),
                res.warnings
            ),
            Err(e) => println!("cut err: {e}"),
        }
        let b = builder_bop_algo(
            &[outer.solid.0.clone()],
            &[inner.solid.0.clone()],
            BoolOp2::Cut,
        );
        for i in 0..nb_source(b.ds()) {
            let Some(si) = b.ds().shape_info(i) else {
                continue;
            };
            if si.shape_type() != ShapeType::Solid {
                continue;
            }
            let s = si.shape().clone();
            let inparts = b
                .in_parts()
                .get(&occt_topo::bop_occt_util::shape_key(&s))
                .cloned()
                .unwrap_or_default();
            println!("src solid {i}: in_parts={}", inparts.len());
            let mut sfs: Vec<occt_topo::TopoShape> = Vec::new();
            for f in faces_of(&s) {
                match b.history().image(&f.0) {
                    Some(imgs) => sfs.extend(imgs.iter().cloned()),
                    None => sfs.push(f.0.clone()),
                }
            }
            println!("  draft faces={}", sfs.len());
            for f in &sfs {
                println!("   draft or={:?} {}", f.orientation(), face_kind(f));
            }
            for f in &inparts {
                println!("   inpart or={:?} {}", f.orientation(), face_kind(f));
                for g in occt_topo::bop_occt_util::both_orientations(f) {
                    sfs.push(g);
                }
            }
            let mut ss = occt_topo::shell_splitter::ShellSplitter::new();
            for f in sfs.iter() {
                if f.is_face() {
                    ss.add_start_element(f.clone());
                }
            }
            let _ = ss.perform();
            println!("  splitter shells={}", ss.shells().len());
            for (j, b) in ss.blocks().iter().enumerate() {
                println!(
                    "   block{j}: faces={} regular={} loops={}",
                    b.shapes().len(),
                    b.is_regular(),
                    b.loops().len()
                );
                for f in b.shapes() {
                    let mut es: Vec<String> = Vec::new();
                    for w in occt_topo::topo_tools::wires_of_face(&Face(f.clone())) {
                        for e in occt_topo::topo_tools::edges_of_wire(&w) {
                            let (a, c) = occt_topo::topo_tools::edge_vertices(&e);
                            let pt = |v: Option<occt_topo::Vertex>| {
                                v.map(|v| {
                                    let p = BRepTool::vertex_point(&v);
                                    format!("({:.2},{:.2},{:.2})", p.x(), p.y(), p.z())
                                })
                                .unwrap_or_else(|| "?".into())
                            };
                            es.push(format!(
                                "{}{}-{}{}",
                                e.0.orientation() as u8,
                                pt(a),
                                e.0.orientation() as u8,
                                pt(c)
                            ));
                        }
                    }
                    println!(
                        "     face {:<14} or={:?} edges={:?}",
                        face_kind(f),
                        f.orientation(),
                        es
                    );
                }
            }
            for (j, sh) in ss.shells().iter().enumerate() {
                println!(
                    "   shell{j}: faces={} open={:?}",
                    faces_of(sh).len(),
                    occt_topo::algo_tools::AlgoTools::is_open_shell(sh)
                );
                for f in faces_of(sh) {
                    println!("      or={:?} {}", f.0.orientation(), face_kind(&f.0));
                }
            }
            let mut bs = occt_topo::builder_solid::BuilderSolid::new();
            bs.set_shapes(sfs);
            bs.set_fuzzy(b.fuzzy_value());
            match bs.perform() {
                Ok(()) => {
                    println!(
                        "  loops={} avoided={} internal={} areas={}",
                        bs.loops().len(),
                        bs.shapes_to_avoid().len(),
                        bs.loops_internal().len(),
                        bs.areas().len()
                    );
                    for (j, ar) in bs.areas().iter().enumerate() {
                        println!(
                            "   area{j}: faces={} vol={:.6}",
                            faces_of(ar).len(),
                            occt_topo::brep_gprop::volume(ar, 0.01)
                        );
                        for f in faces_of(ar) {
                            println!("      or={:?} {}", f.0.orientation(), face_kind(&f.0));
                        }
                    }
                }
                Err(e) => println!("  err {e}"),
            }
        }
    }

    // `BRepFeat_MakeCylindricalHole`: the five entry points of
    // `specs/occt_probe/zz_ch_probe.cpp` on the same 2x2x1 box.
    println!("\n--- cylindrical hole entry points ---");
    {
        use occt_topo::brep_feat::MakeCylindricalHole;
        let box_solid = BRepPrimBox::make_box(2.0, 2.0, 1.0);
        let axis_up = GpAx1::new(
            GpPnt::new(1.0, 1.0, -0.5),
            GpDir::new(0.0, 0.0, 1.0).unwrap(),
        );
        let axis_down = GpAx1::new(
            GpPnt::new(1.0, 1.0, 1.2),
            GpDir::new(0.0, 0.0, -1.0).unwrap(),
        );
        let dump = |tag: &str, hole: &MakeCylindricalHole| {
            println!(
                "=== {tag}: status={:?} faces={} vol={:.9}",
                hole.status(),
                faces_of(hole.shape()).len(),
                occt_topo::brep_gprop_full::volume_properties(hole.shape())
                    .map(|p| p.mass().abs())
                    .unwrap_or(0.0)
            );
            for (i, f) in faces_of(hole.shape()).iter().enumerate() {
                println!(
                    "  F{i} {} or={:?} area={:.6} wires={}",
                    face_kind(&f.0),
                    f.0.orientation(),
                    occt_topo::brep_gprop::surface_area(&f.0, 0.002),
                    occt_topo::topo_tools::wires_of_face(f).len()
                );
            }
        };
        let mut h = MakeCylindricalHole::new();
        h.init(&box_solid.solid.0, &axis_up);
        h.perform(r).expect("perform");
        h.build();
        dump("Perform(Radius)", &h);

        let mut h = MakeCylindricalHole::new();
        h.init(&box_solid.solid.0, &axis_up);
        h.perform_range(r, 0.5, 1.0, true).expect("range");
        h.build();
        dump("Perform(Radius,0.5,1.0)", &h);

        let mut h = MakeCylindricalHole::new();
        h.init(&box_solid.solid.0, &axis_up);
        h.perform_range(r, 1.0, 0.5, true).expect("range rev");
        h.build();
        dump("Perform(Radius,1.0,0.5)", &h);

        let mut h = MakeCylindricalHole::new();
        h.init(&box_solid.solid.0, &axis_up);
        h.perform_thru_next(r, true).expect("thru next");
        h.build();
        dump("PerformThruNext", &h);

        let mut h = MakeCylindricalHole::new();
        h.init(&box_solid.solid.0, &axis_up);
        h.perform_until_end(r, true).expect("until end");
        h.build();
        dump("PerformUntilEnd", &h);

        let mut h = MakeCylindricalHole::new();
        h.init(&box_solid.solid.0, &axis_down);
        h.perform_blind(r, 0.8, true).expect("blind");
        h.build();
        dump("PerformBlind(0.8)", &h);

        let mut h = MakeCylindricalHole::new();
        h.init(&box_solid.solid.0, &axis_down);
        h.perform_blind(r, 2.0, true).expect("blind long");
        h.build();
        dump("PerformBlind(2.0)", &h);
    }
}
