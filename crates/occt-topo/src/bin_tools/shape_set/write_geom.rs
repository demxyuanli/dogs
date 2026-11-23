//! AddGeometry / WriteShape for `BinTools_ShapeSet` (OCCT 8.0.1).

use occt_topology::abs::ShapeType;
use occt_topology::brep_tool::BRepTool;
use occt_topology::shape::{Edge, Face, TopoShape, Vertex};
use occt_topology::tgeometry::GeometryRegistry;

use crate::bin_tools::curve2d_set::BinCurve2dSet;
use crate::bin_tools::curve_set::BinCurveSet;
use crate::bin_tools::location_set::BinLocationSet;
use crate::bin_tools::mesh_sets::{
    BinPolygon2DSet, BinPolygon3DSet, BinPotSet, BinTriangulationSet,
};
use crate::bin_tools::ostream::BinOStream;
use crate::bin_tools::surface_set::BinSurfaceSet;

#[allow(clippy::too_many_arguments)]
pub(super) fn add_geometry(
    s: &TopoShape,
    locations: &mut BinLocationSet,
    curves: &mut BinCurveSet,
    curves2d: &mut BinCurve2dSet,
    surfaces: &mut BinSurfaceSet,
    polygons3d: &mut BinPolygon3DSet,
    pots: &mut BinPotSet,
    triangulations: &mut BinTriangulationSet,
    polygons2d: &mut BinPolygon2DSet,
    with_triangles: bool,
    with_normals: bool,
) {
    match s.shape_type() {
        ShapeType::Vertex => {
            let ts = s.tshape.read().expect("poisoned");
            let Some(vc) = ts.vertex_core() else {
                return;
            };
            for pr in &vc.points {
                if let Some(c) = pr.curve() {
                    curves.add(Some(c.clone()));
                }
                if pr.is_point_on_curve_on_surface() {
                    if let Some(pc) = pr.pcurve() {
                        curves2d.add(pc.clone());
                    }
                    if let Some(surf) = pr.surface() {
                        surfaces.add(surf.clone());
                    }
                } else if pr.is_point_on_surface() {
                    if let Some(surf) = pr.surface() {
                        surfaces.add(surf.clone());
                    }
                }
                locations.add(pr.location());
            }
        }
        ShapeType::Edge => {
            let reg = GeometryRegistry::global();
            if let Some(c) = reg.edge_curve(s) {
                curves.add(Some(c));
                locations.add(&reg.edge_curve3d_location(s));
            }
            let (slot, regularities, poly3d, pots_repr, pos_repr) = {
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
                let pos = ts
                    .edge_core()
                    .map(|c| c.polygons_on_surface.clone())
                    .unwrap_or_default();
                (pcs, regs, p3, pot, pos)
            };
            if let Some(g) = slot {
                for (&key, pcs) in g.curves.iter() {
                    let Some(surf) = g.surfaces.get(&key).cloned() else {
                        continue;
                    };
                    surfaces.add(surf);
                    for pc in pcs {
                        curves2d.add(pc.clone());
                    }
                    locations.add(&g.location(key));
                }
            }
            for r in &regularities {
                if let Some(s1) = &r.surface1 {
                    surfaces.add(s1.clone());
                }
                locations.add(&r.location1);
                if let Some(s2) = &r.surface2 {
                    surfaces.add(s2.clone());
                }
                locations.add(&r.location2);
            }
            if with_triangles {
                if let Some((p, loc)) = poly3d {
                    polygons3d.add(p);
                    locations.add(&loc);
                }
                for repr in &pots_repr {
                    // Edge triangulation does not need normals (`cxx:216`).
                    triangulations.add(repr.triangulation.clone(), false);
                    pots.add(repr.polygon.clone());
                    locations.add(&repr.location);
                    if let Some(p2) = &repr.polygon2 {
                        pots.add(p2.clone());
                    }
                }
                // cxx:225-233 — Add surface + myPolygons2D + location; no stream IO.
                for repr in &pos_repr {
                    surfaces.add(repr.surface.clone());
                    polygons2d.add(repr.polygon.clone());
                    locations.add(&repr.location);
                    if let Some(p2) = &repr.polygon2 {
                        polygons2d.add(p2.clone());
                    }
                }
            }
        }
        ShapeType::Face => {
            let reg = GeometryRegistry::global();
            let has_surf = reg.face_surface(s);
            if let Some(surf) = has_surf.clone() {
                surfaces.add(surf);
            }
            // `BinTools_ShapeSet.cxx` face AddGeometry: `Locations().Add(TF->Location())`.
            locations.add(&reg.face_surface_location(s));
            let need_normals = with_normals || has_surf.is_none();
            if with_triangles || has_surf.is_none() {
                if let Some(face) = Face::wrap(s.clone()) {
                    if let Some(tri) = BRepTool::face_triangulation(&face) {
                        triangulations.add(tri, need_normals);
                    }
                }
            }
        }
        _ => {}
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn write_shape_geom(
    s: &TopoShape,
    locations: &BinLocationSet,
    curves: &BinCurveSet,
    curves2d: &BinCurve2dSet,
    surfaces: &BinSurfaceSet,
    polygons3d: &BinPolygon3DSet,
    pots: &BinPotSet,
    triangulations: &BinTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
    out: &mut BinOStream,
) {
    match s.shape_type() {
        ShapeType::Vertex => write_vertex(s, locations, curves, curves2d, surfaces, out),
        ShapeType::Edge => write_edge(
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
            write_face(s, locations, surfaces, triangulations, with_triangles, out)
        }
        _ => {}
    }
}

fn write_vertex(
    s: &TopoShape,
    locations: &BinLocationSet,
    curves: &BinCurveSet,
    curves2d: &BinCurve2dSet,
    surfaces: &BinSurfaceSet,
    out: &mut BinOStream,
) {
    let v = match Vertex::wrap(s.clone()) {
        Some(v) => v,
        None => return,
    };
    out.write_real(BRepTool::vertex_tolerance(&v));
    let p = BRepTool::vertex_point(&v);
    out.write_pnt(&p);

    let points = {
        let ts = s.tshape.read().expect("poisoned");
        ts.vertex_core()
            .map(|c| c.points.clone())
            .unwrap_or_default()
    };
    for pr in &points {
        if pr.is_point_on_curve() {
            let c = pr.curve().expect("OnCurve");
            out.write_byte(1);
            out.write_real(pr.parameter());
            out.write_integer(curves.index(&c).unwrap_or(0) as i32);
        } else if pr.is_point_on_curve_on_surface() {
            let pc = pr.pcurve().expect("OnCurveOnSurface");
            let surf = pr.surface().expect("OnCurveOnSurface");
            out.write_byte(2);
            out.write_real(pr.parameter());
            out.write_integer(curves2d.index(&pc).unwrap_or(0) as i32);
            out.write_integer(surfaces.index(&surf).unwrap_or(0) as i32);
        } else if pr.is_point_on_surface() {
            let surf = pr.surface().expect("OnSurface");
            out.write_byte(3);
            out.write_real(pr.parameter2().unwrap_or(0.0));
            out.write_real(pr.parameter());
            out.write_integer(surfaces.index(&surf).unwrap_or(0) as i32);
        } else {
            continue;
        }
        out.write_integer(locations.index(pr.location()).unwrap_or(0) as i32);
    }
    out.write_byte(0);
}

#[allow(clippy::too_many_arguments)]
fn write_edge(
    s: &TopoShape,
    locations: &BinLocationSet,
    curves: &BinCurveSet,
    curves2d: &BinCurve2dSet,
    surfaces: &BinSurfaceSet,
    polygons3d: &BinPolygon3DSet,
    pots: &BinPotSet,
    triangulations: &BinTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
    out: &mut BinOStream,
) {
    let e = match Edge::wrap(s.clone()) {
        Some(e) => e,
        None => return,
    };
    let reg = GeometryRegistry::global();
    out.write_real(BRepTool::edge_tolerance(&e));
    out.write_bool(BRepTool::same_parameter(&e));
    out.write_bool(reg.same_range(&e.0));
    out.write_bool(BRepTool::is_degenerated(&e));

    if let Some(c) = reg.edge_curve(&e.0) {
        let loc = reg.edge_curve3d_location(&e.0);
        let (first, last) = BRepTool::edge_parameters(&e);
        out.write_byte(1);
        out.write_integer(curves.index(&c).unwrap_or(0) as i32);
        out.write_integer(locations.index(&loc).unwrap_or(0) as i32);
        out.write_real(first);
        out.write_real(last);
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
            out.write_byte(if closed { 3 } else { 2 });
            out.write_integer(curves2d.index(&pcs[0]).unwrap_or(0) as i32);
            if closed {
                out.write_integer(curves2d.index(&pcs[1]).unwrap_or(0) as i32);
                out.write_byte(g.closed_continuity(key).unwrap_or(0));
            }
            out.write_integer(surfaces.index(&surf).unwrap_or(0) as i32);
            out.write_integer(locations.index(&loc).unwrap_or(0) as i32);
            out.write_real(first);
            out.write_real(last);
            // UV Points for V2/V3 (`BinTools_ShapeSet.cxx:708-728`):
            // closed → UVPoints2 (pcurve2); else → UVPoints (pcurve).
            if format_nb == 2 || format_nb == 3 {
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
                out.write_real(pf.x());
                out.write_real(pf.y());
                out.write_real(pl.x());
                out.write_real(pl.y());
            }
        }
    }

    for r in &regularities {
        out.write_byte(4);
        out.write_byte(r.continuity);
        out.write_integer(
            r.surface1
                .as_ref()
                .and_then(|s| surfaces.index(s))
                .unwrap_or(0) as i32,
        );
        out.write_integer(locations.index(&r.location1).unwrap_or(0) as i32);
        out.write_integer(
            r.surface2
                .as_ref()
                .and_then(|s| surfaces.index(s))
                .unwrap_or(0) as i32,
        );
        out.write_integer(locations.index(&r.location2).unwrap_or(0) as i32);
    }

    if with_triangles {
        if let Some((p, loc)) = poly3d {
            out.write_byte(5);
            out.write_integer(polygons3d.index(&p).unwrap_or(0) as i32);
            out.write_integer(locations.index(&loc).unwrap_or(0) as i32);
        }
        for repr in &pots_repr {
            let closed = repr.polygon2.is_some();
            out.write_byte(if closed { 7 } else { 6 });
            out.write_integer(pots.index(&repr.polygon).unwrap_or(0) as i32);
            if let Some(p2) = &repr.polygon2 {
                out.write_integer(pots.index(p2).unwrap_or(0) as i32);
            }
            out.write_integer(triangulations.index(&repr.triangulation).unwrap_or(0) as i32);
            out.write_integer(locations.index(&repr.location).unwrap_or(0) as i32);
        }
    }
    out.write_byte(0);
}

fn write_face(
    s: &TopoShape,
    locations: &BinLocationSet,
    surfaces: &BinSurfaceSet,
    triangulations: &BinTriangulationSet,
    with_triangles: bool,
    out: &mut BinOStream,
) {
    let f = match Face::wrap(s.clone()) {
        Some(f) => f,
        None => return,
    };
    let reg = GeometryRegistry::global();
    let tol = BRepTool::face_tolerance(&f);
    let has_surf = reg.face_surface(&f.0);
    let has_surface = has_surf.is_some();
    out.write_bool(BRepTool::natural_restriction(&f));
    out.write_real(tol);
    if let Some(surf) = has_surf {
        out.write_integer(surfaces.index(&surf).unwrap_or(0) as i32);
    } else {
        out.write_integer(0);
    }
    out.write_integer(
        locations
            .index(&reg.face_surface_location(&f.0))
            .unwrap_or(0) as i32,
    );
    if with_triangles || !has_surface {
        if let Some(tri) = BRepTool::face_triangulation(&f) {
            out.write_byte(2);
            out.write_integer(triangulations.index(&tri).unwrap_or(0) as i32);
        } else {
            out.write_byte(1);
        }
    } else {
        out.write_byte(0);
    }
}
