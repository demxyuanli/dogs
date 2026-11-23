//! AddGeometry for BRepTools_ShapeSet (OCCT 8.0.1).

use occt_core::toploc::LocationSet;
use occt_geom::geom_tools::{Curve2dSet, CurveSet, SurfaceSet};
use occt_topology::abs::ShapeType;
use occt_topology::brep_tool::BRepTool;
use occt_topology::shape::{Face, TopoShape};
use occt_topology::tgeometry::GeometryRegistry;

use super::mesh_tables::{
    AsciiPolygon2DSet, AsciiPolygon3DSet, AsciiPotSet, AsciiTriangulationSet,
};

/// `BRepTools_ShapeSet::AddGeometry` (`cxx:105-232`).
#[allow(clippy::too_many_arguments)]
pub(super) fn add_geometry_of(
    s: &TopoShape,
    locations: &mut LocationSet,
    curves: &mut CurveSet,
    curves2d: &mut Curve2dSet,
    surfaces: &mut SurfaceSet,
    polygons3d: &mut AsciiPolygon3DSet,
    pots: &mut AsciiPotSet,
    triangulations: &mut AsciiTriangulationSet,
    polygons2d: &mut AsciiPolygon2DSet,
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
                    curves.add(c.clone());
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
                curves.add(c);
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
                    triangulations.add(repr.triangulation.clone(), false);
                    pots.add(repr.polygon.clone());
                    locations.add(&repr.location);
                    if let Some(p2) = &repr.polygon2 {
                        pots.add(p2.clone());
                    }
                }
                // cxx:201-209 — Add surface + myPolygons2D + location; no stream IO.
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
            // `cxx:239`: `ChangeLocations().Add(TF->Location())`.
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
