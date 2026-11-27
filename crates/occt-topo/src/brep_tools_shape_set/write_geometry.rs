//! WriteGeometry for BRepTools_ShapeSet (OCCT 8.0.1).

use occt_core::toploc::LocationSet;
use occt_geom::geom_tools::{write_real_at, Curve2dSet, CurveSet, SurfaceSet};
use occt_topology::abs::ShapeType;
use occt_topology::brep_tool::BRepTool;
use occt_topology::shape::{Edge, Face, TopoShape, Vertex};
use occt_topology::tgeometry::GeometryRegistry;

use super::mesh_tables::{AsciiPolygon3DSet, AsciiPotSet, AsciiTriangulationSet};

/// `TopTools_ShapeSet::Write` sets `precision(15)` (`TopTools_ShapeSet.cxx:513`)
/// before writing the geometry tables and the TShapes section, so every real of
/// a per-shape geometry record carries 15 significant digits (`WriteGeometry(S,
/// OS)`, `BRepTools_ShapeSet.cxx:580-790`). The geometry tables raise the
/// precision again on their own inside `GeomTools_*Set::Write` (17), which is
/// why [`write_real`] stays in use for those.
fn write_real(v: f64, out: &mut String) {
    write_real_at(v, 15, out);
}

#[allow(clippy::too_many_arguments)]
pub(super) fn write_geometry_tables(
    curves2d: &Curve2dSet,
    curves: &CurveSet,
    surfaces: &SurfaceSet,
    polygons3d: &AsciiPolygon3DSet,
    pots: &AsciiPotSet,
    triangulations: &AsciiTriangulationSet,
    format_nb: i32,
    out: &mut String,
) {
    // `BRepTools_ShapeSet::WriteGeometry` (`cxx:248-275`).
    curves2d.write(out);
    curves.write(out);
    polygons3d.write(out);
    pots.write(out);
    surfaces.write(out);
    triangulations.write(out, format_nb);
}

#[allow(clippy::too_many_arguments)]
pub(super) fn write_geometry_of_shape(
    s: &TopoShape,
    locations: &LocationSet,
    curves: &CurveSet,
    curves2d: &Curve2dSet,
    surfaces: &SurfaceSet,
    polygons3d: &AsciiPolygon3DSet,
    pots: &AsciiPotSet,
    triangulations: &AsciiTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
    out: &mut String,
) {
    match s.shape_type() {
        ShapeType::Vertex => write_vertex_geom(s, locations, curves, curves2d, surfaces, out),
        ShapeType::Edge => write_edge_geom(
            s,
            locations,
            curves,
            curves2d,
            surfaces,
            polygons3d,
            pots,
            triangulations,
            with_triangles,
            format_nb,
            out,
        ),
        ShapeType::Face => {
            write_face_geom(s, locations, surfaces, triangulations, with_triangles, out)
        }
        _ => {}
    }
}

pub(super) fn write_vertex_geom(
    s: &TopoShape,
    locations: &LocationSet,
    curves: &CurveSet,
    curves2d: &Curve2dSet,
    surfaces: &SurfaceSet,
    out: &mut String,
) {
    // `cxx:529-568`.
    let v = match Vertex::wrap(s.clone()) {
        Some(v) => v,
        None => return,
    };
    write_real(BRepTool::vertex_tolerance(&v), out);
    out.push('\n');
    let p = BRepTool::vertex_point(&v);
    write_real(p.x(), out);
    out.push(' ');
    write_real(p.y(), out);
    out.push(' ');
    write_real(p.z(), out);
    out.push('\n');

    let points = {
        let ts = s.tshape.read().expect("poisoned");
        ts.vertex_core()
            .map(|c| c.points.clone())
            .unwrap_or_default()
    };
    for pr in &points {
        write_real(pr.parameter(), out);
        if pr.is_point_on_curve() {
            let c = pr.curve().expect("OnCurve");
            out.push_str(" 1 ");
            out.push_str(&curves.index(c).unwrap_or(0).to_string());
        } else if pr.is_point_on_curve_on_surface() {
            let pc = pr.pcurve().expect("OnCurveOnSurface");
            let surf = pr.surface().expect("OnCurveOnSurface");
            out.push_str(" 2 ");
            out.push_str(&curves2d.index(pc).unwrap_or(0).to_string());
            out.push(' ');
            out.push_str(&surfaces.index(surf).unwrap_or(0).to_string());
        } else if pr.is_point_on_surface() {
            let surf = pr.surface().expect("OnSurface");
            out.push_str(" 3 ");
            write_real(pr.parameter2().unwrap_or(0.0), out);
            out.push(' ');
            out.push_str(&surfaces.index(surf).unwrap_or(0).to_string());
        }
        out.push(' ');
        out.push_str(&locations.index(pr.location()).unwrap_or(0).to_string());
        out.push('\n');
    }
    out.push_str("0 0\n");
}

#[allow(clippy::too_many_arguments)]
fn write_edge_geom(
    s: &TopoShape,
    locations: &LocationSet,
    curves: &CurveSet,
    curves2d: &Curve2dSet,
    surfaces: &SurfaceSet,
    polygons3d: &AsciiPolygon3DSet,
    pots: &AsciiPotSet,
    triangulations: &AsciiTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
    out: &mut String,
) {
    // `cxx:571-683`.
    let e = match Edge::wrap(s.clone()) {
        Some(e) => e,
        None => return,
    };
    let reg = GeometryRegistry::global();
    out.push(' ');
    write_real(BRepTool::edge_tolerance(&e), out);
    out.push(' ');
    out.push(if BRepTool::same_parameter(&e) { '1' } else { '0' });
    out.push(' ');
    out.push(if reg.same_range(&e.0) { '1' } else { '0' });
    out.push(' ');
    out.push(if BRepTool::is_degenerated(&e) {
        '1'
    } else {
        '0'
    });
    out.push('\n');

    // `BRepTools_ShapeSet::WriteGeometry` (`cxx`): dump `BRep_Tool::Range` as-is
    // for every representation — no clamp into the curve/surface domain.
    if let Some(c) = reg.edge_curve(&e.0) {
        let loc = reg.edge_curve3d_location(&e.0);
        let (first, last) = BRepTool::edge_parameters(&e);
        out.push_str("1 ");
        out.push(' ');
        out.push_str(&curves.index(&c).unwrap_or(0).to_string());
        out.push(' ');
        out.push_str(&locations.index(&loc).unwrap_or(0).to_string());
        out.push(' ');
        write_real(first, out);
        out.push(' ');
        write_real(last, out);
        out.push('\n');
    }

    let (slot, regularities, poly3d, pots_repr) = {
        let ts = s.tshape.read().expect("poisoned");
        let pcs = ts.edge_pcurves().cloned();
        let regs = ts
            .edge_core()
            .map(|c| c.regularities.clone())
            .unwrap_or_default();
        let p3 = ts
            .edge_core()
            .and_then(|c| c.polygon3d.clone().map(|p| (p, c.polygon3d_location.clone())));
        let pot = ts
            .edge_core()
            .map(|c| c.polygons_on_triangulation.clone())
            .unwrap_or_default();
        (pcs, regs, p3, pot)
    };
    if let Some(g) = slot {
        for (&key, pcs) in g.curves.iter() {
            let Some(surf) = g.surfaces.get(&key).cloned() else {
                continue;
            };
            let (first, last) = g.ranges.get(&key).copied().unwrap_or_else(|| {
                let ts = s.tshape.read().expect("poisoned");
                ts.edge_core()
                    .map(|c| (c.first, c.last))
                    .unwrap_or((0.0, 0.0))
            });
            let loc = g.location(key);
            let closed = pcs.len() >= 2;
            if closed {
                out.push_str("3 ");
            } else {
                out.push_str("2 ");
            }
            out.push(' ');
            out.push_str(&curves2d.index(&pcs[0]).unwrap_or(0).to_string());
            if closed {
                // cxx:672-673 — no space between PCurve2 index and PrintRegularity.
                out.push(' ');
                out.push_str(&curves2d.index(&pcs[1]).unwrap_or(0).to_string());
                let cont = g.closed_continuity(key).unwrap_or(0);
                print_regularity(cont, out);
            }
            out.push(' ');
            out.push_str(&surfaces.index(&surf).unwrap_or(0).to_string());
            out.push(' ');
            out.push_str(&locations.index(&loc).unwrap_or(0).to_string());
            out.push(' ');
            write_real(first, out);
            out.push(' ');
            write_real(last, out);
            out.push('\n');
            // UV Points only for FormatVersion 2 (`cxx:681-696`).
            // Closed → `UVPoints2` (pcurve2 D0); else → `UVPoints` (pcurve D0),
            // matching `BRep_CurveOnSurface::Update` / `CurveOnClosedSurface::Update`.
            if format_nb == 2 {
                use occt_core::precision::Precision;
                let pc_uv = if closed && pcs.len() >= 2 {
                    &pcs[1]
                } else {
                    &pcs[0]
                };
                let pf = if Precision::is_negative_infinite(first) {
                    occt_core::gp::GpPnt2d::new(0.0, 0.0)
                } else {
                    pc_uv.d0(first)
                };
                let pl = if Precision::is_positive_infinite(last) {
                    occt_core::gp::GpPnt2d::new(0.0, 0.0)
                } else {
                    pc_uv.d0(last)
                };
                write_real(pf.x(), out);
                out.push(' ');
                write_real(pf.y(), out);
                out.push(' ');
                write_real(pl.x(), out);
                out.push(' ');
                write_real(pl.y(), out);
                out.push('\n');
            }
        }
    }

    for r in &regularities {
        out.push_str("4 ");
        print_regularity(r.continuity, out);
        out.push(' ');
        out.push_str(
            &r.surface1
                .as_ref()
                .and_then(|s| surfaces.index(s))
                .unwrap_or(0)
                .to_string(),
        );
        out.push(' ');
        out.push_str(&locations.index(&r.location1).unwrap_or(0).to_string());
        out.push(' ');
        out.push_str(
            &r.surface2
                .as_ref()
                .and_then(|s| surfaces.index(s))
                .unwrap_or(0)
                .to_string(),
        );
        out.push(' ');
        out.push_str(&locations.index(&r.location2).unwrap_or(0).to_string());
        out.push('\n');
    }

    if with_triangles {
        if let Some((p, loc)) = poly3d {
            out.push_str("5  ");
            out.push_str(&polygons3d.index(&p).unwrap_or(0).to_string());
            out.push(' ');
            out.push_str(&locations.index(&loc).unwrap_or(0).to_string());
            out.push('\n');
        }
        for repr in &pots_repr {
            let closed = repr.polygon2.is_some();
            out.push_str(if closed { "7  " } else { "6  " });
            out.push_str(&pots.index(&repr.polygon).unwrap_or(0).to_string());
            if let Some(p2) = &repr.polygon2 {
                out.push(' ');
                out.push_str(&pots.index(p2).unwrap_or(0).to_string());
            }
            out.push(' ');
            out.push_str(
                &triangulations
                    .index(&repr.triangulation)
                    .unwrap_or(0)
                    .to_string(),
            );
            out.push(' ');
            out.push_str(&locations.index(&repr.location).unwrap_or(0).to_string());
            out.push('\n');
        }
    }

    out.push_str("0\n");
}

fn write_face_geom(
    s: &TopoShape,
    locations: &LocationSet,
    surfaces: &SurfaceSet,
    triangulations: &AsciiTriangulationSet,
    with_triangles: bool,
    out: &mut String,
) {
    // `cxx:750-784`.
    let f = match Face::wrap(s.clone()) {
        Some(f) => f,
        None => return,
    };
    let reg = GeometryRegistry::global();
    let tol = BRepTool::face_tolerance(&f);
    let has_surf = reg.face_surface(&f.0);
    if let Some(surf) = has_surf.clone() {
        out.push(if BRepTool::natural_restriction(&f) {
            '1'
        } else {
            '0'
        });
        out.push(' ');
        out.push(' ');
        write_real(tol, out);
        out.push(' ');
        out.push_str(&surfaces.index(&surf).unwrap_or(0).to_string());
        out.push(' ');
        // `cxx:763`: `Locations().Index(TF->Location())`.
        out.push_str(
            &locations
                .index(&reg.face_surface_location(&f.0))
                .unwrap_or(0)
                .to_string(),
        );
        out.push('\n');
    } else {
        out.push('0');
        out.push(' ');
        out.push(' ');
        write_real(tol, out);
        out.push_str(" 0 0\n");
    }
    if with_triangles || has_surf.is_none() {
        if let Some(tri) = BRepTool::face_triangulation(&f) {
            out.push_str("2  ");
            out.push_str(&triangulations.index(&tri).unwrap_or(0).to_string());
        }
    }
}

pub(super) fn print_regularity(cont: u8, out: &mut String) {
    // `PrintRegularity` (`cxx:310-343`); ordinal GeomAbs_C0=0 .. CN=6.
    let s = match cont {
        0 => "C0",
        1 => "G1",
        2 => "C1",
        3 => "G2",
        4 => "C2",
        5 => "C3",
        _ => "CN",
    };
    out.push_str(s);
}
