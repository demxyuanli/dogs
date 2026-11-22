//! ReadShape for `BinTools_ShapeSet` (OCCT 8.0.1).

use occt_core::toploc::TopLocLocation;
use occt_topology::abs::ShapeType;
use occt_topology::brep_point_representation::PointRepresentation;
use occt_topology::builder::TopoBuilder;
use occt_topology::shape::{Edge, TopoShape};
use occt_topology::tgeometry::{FaceGeom, GeometryRegistry};
use occt_topology::tshape_continuity::write_continuity_on_surfaces;

use crate::bin_tools::curve2d_set::BinCurve2dSet;
use crate::bin_tools::curve_set::BinCurveSet;
use crate::bin_tools::istream::BinIStream;
use crate::bin_tools::location_set::BinLocationSet;
use crate::bin_tools::mesh_sets::{BinPolygon3DSet, BinPotSet, BinTriangulationSet};
use crate::bin_tools::surface_set::BinSurfaceSet;

use super::BinShapeError;

#[allow(clippy::too_many_arguments)]
pub(super) fn read_shape_geom(
    t: ShapeType,
    is: &mut BinIStream<'_>,
    s: &mut TopoShape,
    locations: &BinLocationSet,
    curves: &BinCurveSet,
    curves2d: &BinCurve2dSet,
    surfaces: &BinSurfaceSet,
    polygons3d: &BinPolygon3DSet,
    pots: &BinPotSet,
    triangulations: &BinTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
) -> Result<(), BinShapeError> {
    match t {
        ShapeType::Vertex => read_vertex(is, s, locations, curves, curves2d, surfaces),
        ShapeType::Edge => read_edge(
            is,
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
        ),
        ShapeType::Face => read_face(is, s, locations, surfaces, triangulations, with_triangles),
        _ => Ok(()),
    }
}

fn read_vertex(
    is: &mut BinIStream<'_>,
    s: &mut TopoShape,
    locations: &BinLocationSet,
    curves: &BinCurveSet,
    curves2d: &BinCurve2dSet,
    surfaces: &BinSurfaceSet,
) -> Result<(), BinShapeError> {
    let tol = is.read_real().map_err(|_| BinShapeError::Eof)?;
    let p = is.read_pnt().map_err(|_| BinShapeError::Eof)?;
    {
        let mut ts = s.tshape.write().expect("poisoned");
        let vc = ts.vertex_core_mut();
        vc.point = p;
        vc.tolerance = tol;
    }
    loop {
        let val = is.read_byte().map_err(|_| BinShapeError::Eof)?;
        if val == 0 {
            break;
        }
        let mut pr: Option<PointRepresentation> = None;
        match val {
            1 => {
                let p1 = is.read_real().map_err(|_| BinShapeError::Eof)?;
                let c = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                if let Some(curve) = curves.curve(c) {
                    pr = Some(PointRepresentation::OnCurve {
                        curve,
                        parameter: p1,
                        location: TopLocLocation::identity(),
                    });
                }
            }
            2 => {
                let p1 = is.read_real().map_err(|_| BinShapeError::Eof)?;
                let pc = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let si = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                if let (Some(pcurve), Some(surface)) =
                    (curves2d.curve2d(pc), surfaces.surface(si))
                {
                    pr = Some(PointRepresentation::OnCurveOnSurface {
                        pcurve,
                        surface,
                        parameter: p1,
                        location: TopLocLocation::identity(),
                    });
                }
            }
            3 => {
                let p2 = is.read_real().map_err(|_| BinShapeError::Eof)?;
                let p1 = is.read_real().map_err(|_| BinShapeError::Eof)?;
                let si = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                if let Some(surface) = surfaces.surface(si) {
                    pr = Some(PointRepresentation::OnSurface {
                        surface,
                        parameter: p1,
                        parameter2: p2,
                        location: TopLocLocation::identity(),
                    });
                }
            }
            _ => {}
        }
        let l = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
        if let Some(mut rep) = pr {
            match &mut rep {
                PointRepresentation::OnCurve { location, .. }
                | PointRepresentation::OnCurveOnSurface { location, .. }
                | PointRepresentation::OnSurface { location, .. } => {
                    *location = locations.location(l);
                }
            }
            s.tshape
                .write()
                .expect("poisoned")
                .vertex_core_mut()
                .points
                .push(rep);
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn read_edge(
    is: &mut BinIStream<'_>,
    s: &mut TopoShape,
    locations: &BinLocationSet,
    curves: &BinCurveSet,
    curves2d: &BinCurve2dSet,
    surfaces: &BinSurfaceSet,
    polygons3d: &BinPolygon3DSet,
    pots: &BinPotSet,
    triangulations: &BinTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
) -> Result<(), BinShapeError> {
    let reg = GeometryRegistry::global();
    {
        let mut ts = s.tshape.write().expect("poisoned");
        let _ = ts.edge_core_mut();
    }
    let tol = is.read_real().map_err(|_| BinShapeError::Eof)?;
    let same_param = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let same_range = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let degenerated = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    reg.set_edge_tolerance(s, tol);
    reg.set_same_parameter(s, same_param);
    reg.set_same_range(s, same_range);
    reg.set_degenerated(s, degenerated);

    loop {
        let val = is.read_byte().map_err(|_| BinShapeError::Eof)?;
        if val == 0 {
            break;
        }
        match val {
            1 => {
                let c = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let l = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let first = is.read_real().map_err(|_| BinShapeError::Eof)?;
                let last = is.read_real().map_err(|_| BinShapeError::Eof)?;
                if let Some(curve) = curves.curve(c) {
                    reg.set_edge_curve3d_at(s, curve, locations.location(l), tol);
                    reg.set_edge_range(s, first, last);
                }
            }
            2 | 3 => {
                let closed = val == 3;
                let pc = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let mut pc2 = 0usize;
                let mut reg_c = 0u8;
                if closed {
                    pc2 = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                    reg_c = is.read_byte().map_err(|_| BinShapeError::Eof)?;
                }
                let si = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let l = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let first = is.read_real().map_err(|_| BinShapeError::Eof)?;
                let last = is.read_real().map_err(|_| BinShapeError::Eof)?;
                if format_nb == 2 || format_nb == 3 {
                    let _ = is.read_real().map_err(|_| BinShapeError::Eof)?;
                    let _ = is.read_real().map_err(|_| BinShapeError::Eof)?;
                    let _ = is.read_real().map_err(|_| BinShapeError::Eof)?;
                    let _ = is.read_real().map_err(|_| BinShapeError::Eof)?;
                }
                let Some(surface) = surfaces.surface(si) else {
                    continue;
                };
                let Some(c1) = curves2d.curve2d(pc) else {
                    continue;
                };
                let loc = locations.location(l);
                if closed {
                    let Some(c2) = curves2d.curve2d(pc2) else {
                        continue;
                    };
                    reg.set_edge_pcurves_on_surface_at(
                        s,
                        &surface,
                        vec![c1, c2],
                        loc.clone(),
                        tol,
                    );
                    if let Some(edge) = Edge::wrap(s.clone()) {
                        write_continuity_on_surfaces(
                            &edge,
                            Some(surface.clone()),
                            Some(surface.clone()),
                            loc.clone(),
                            loc.clone(),
                            reg_c,
                        );
                    }
                } else {
                    reg.update_edge_pcurve_on_surface_at(s, &surface, Some(c1), loc, tol);
                }
                reg.set_pcurve_range_on_surface(s, &surface, first, last);
            }
            4 => {
                let reg_c = is.read_byte().map_err(|_| BinShapeError::Eof)?;
                let s1 = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let l1 = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let s2 = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let l2 = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let surf1 = surfaces.surface(s1);
                let surf2 = surfaces.surface(s2);
                if surf1.is_none() || surf2.is_none() {
                    continue;
                }
                if let Some(edge) = Edge::wrap(s.clone()) {
                    write_continuity_on_surfaces(
                        &edge,
                        surf1,
                        surf2,
                        locations.location(l1),
                        locations.location(l2),
                        reg_c,
                    );
                }
            }
            5 => {
                // BinTools Read applies mesh reps when present (no Write-flag gate).
                let _ = with_triangles;
                let pi = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let l = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                if let (Some(poly), Some(edge)) = (polygons3d.get(pi), Edge::wrap(s.clone())) {
                    TopoBuilder::new().update_edge_polygon3d_at(
                        &edge,
                        Some(poly),
                        locations.location(l),
                    );
                }
            }
            6 | 7 => {
                let _ = with_triangles;
                let closed = val == 7;
                let p1 = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let mut p2 = 0usize;
                if closed {
                    p2 = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                }
                let ti = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                let l = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
                if let (Some(poly), Some(tri), Some(edge)) =
                    (pots.get(p1), triangulations.get(ti), Edge::wrap(s.clone()))
                {
                    let poly2 = if closed { pots.get(p2) } else { None };
                    TopoBuilder::new().update_edge_polygons_on_triangulation_at(
                        &edge,
                        poly,
                        poly2,
                        tri,
                        locations.location(l),
                    );
                }
            }
            _ => {}
        }
    }
    Ok(())
}

fn read_face(
    is: &mut BinIStream<'_>,
    s: &mut TopoShape,
    locations: &BinLocationSet,
    surfaces: &BinSurfaceSet,
    triangulations: &BinTriangulationSet,
    with_triangles: bool,
) -> Result<(), BinShapeError> {
    let nat = is.read_bool().map_err(|_| BinShapeError::Eof)?;
    let tol = is.read_real().map_err(|_| BinShapeError::Eof)?;
    let si = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
    let l = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
    let _loc = locations.location(l);
    if let Some(surf) = surfaces.surface(si) {
        GeometryRegistry::global().set_face(
            s,
            FaceGeom {
                surface: surf,
                tolerance: tol,
                natural_restriction: nat,
            },
        );
    } else {
        let mut ts = s.tshape.write().expect("poisoned");
        let fc = ts.face_core_mut();
        fc.tolerance = tol;
        fc.natural_restriction = nat;
    }
    let tri_tag = is.read_byte().map_err(|_| BinShapeError::Eof)?;
    if tri_tag == 2 {
        let ti = is.read_integer().map_err(|_| BinShapeError::Eof)? as usize;
        if let Some(tri) = triangulations.get(ti) {
            let mut ts = s.tshape.write().expect("poisoned");
            ts.set_face_triangulation(Some(tri), true);
        }
    }
    let _ = with_triangles;
    Ok(())
}
