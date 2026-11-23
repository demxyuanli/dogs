//! ReadGeometry for BRepTools_ShapeSet (OCCT 8.0.1).

use std::iter::Peekable;

use occt_core::gp::GpPnt;
use occt_core::toploc::{LocationSet, TopLocLocation};
use occt_geom::geom_tools::{get_real, read_curve, read_curve2d, read_surface, Curve2dSet, CurveSet, SurfaceSet};
use occt_topology::abs::ShapeType;
use occt_topology::brep_point_representation::PointRepresentation;
use occt_topology::builder::TopoBuilder;
use occt_topology::shape::{Edge, Face, TopoShape};
use occt_topology::tgeometry::GeometryRegistry;
use occt_topology::tshape_continuity::write_continuity_on_surfaces;

use super::mesh_tables::{AsciiPolygon3DSet, AsciiPotSet, AsciiTriangulationSet};

#[allow(clippy::too_many_arguments)]
pub(super) fn read_geometry_tables<I: Iterator<Item = String>>(
    tokens: &mut Peekable<I>,
    curves2d: &mut Curve2dSet,
    curves: &mut CurveSet,
    surfaces: &mut SurfaceSet,
    polygons3d: &mut AsciiPolygon3DSet,
    pots: &mut AsciiPotSet,
    triangulations: &mut AsciiTriangulationSet,
    format_nb: i32,
) {
    let Some(hdr) = tokens.next() else {
        return;
    };
    if hdr != "Curve2ds" {
        return;
    }
    let nb = get_real(tokens) as i32;
    curves2d.clear();
    for _ in 0..nb {
        // `GeomTools_Curve2dSet::Read`: unconditional `myMap.Add` (null ok).
        match read_curve2d(tokens) {
            Some(c) => {
                curves2d.add(c);
            }
            None => {
                curves2d.add_null();
            }
        }
    }

    let Some(hdr) = tokens.next() else {
        return;
    };
    if hdr != "Curves" {
        return;
    }
    let nb = get_real(tokens) as i32;
    curves.clear();
    for _ in 0..nb {
        match read_curve(tokens) {
            Some(c) => {
                curves.add(c);
            }
            None => {
                curves.add_null();
            }
        }
    }

    polygons3d.read(tokens);
    pots.read(tokens);

    let Some(hdr) = tokens.next() else {
        return;
    };
    if hdr != "Surfaces" {
        return;
    }
    let nb = get_real(tokens) as i32;
    surfaces.clear();
    for _ in 0..nb {
        match read_surface(tokens) {
            Some(s) => {
                surfaces.add(s);
            }
            None => {
                surfaces.add_null();
            }
        }
    }

    triangulations.read(tokens, format_nb);
}
pub(super) fn read_regularity(tokens: &mut dyn Iterator<Item = String>) -> u8 {
    // `ReadRegularity` (`cxx:790-831` in 8.0.1 / legacy `726-767`).
    parse_regularity(&tokens.next().unwrap_or_else(|| "C0".into()))
}

fn parse_regularity(buf: &str) -> u8 {
    let b: Vec<char> = buf.chars().collect();
    match (b.first(), b.get(1)) {
        (Some('C'), Some('0')) => 0,
        (Some('G'), Some('1')) => 1,
        (Some('C'), Some('1')) => 2,
        (Some('G'), Some('2')) => 3,
        (Some('C'), Some('2')) => 4,
        (Some('C'), Some('3')) => 5,
        (Some('C'), Some('N')) => 6,
        _ => 0,
    }
}

/// Compact Write glues `PCurve2` index to regularity with no space (`cxx:672-673`:
/// `OS << Index; PrintRegularity` → token `2CN`). C++ `operator>>` splits that;
/// whitespace tokenization must do the same.
fn take_index_maybe_glued_regularity(
    tokens: &mut dyn Iterator<Item = String>,
) -> (usize, Option<u8>) {
    let tok = tokens.next().unwrap_or_default();
    let split = tok
        .char_indices()
        .find(|(_, c)| !(c.is_ascii_digit() || *c == '-' || *c == '+'))
        .map(|(i, _)| i);
    match split {
        Some(0) => (0, Some(parse_regularity(&tok))),
        Some(i) => {
            let idx = tok[..i].parse::<usize>().unwrap_or(0);
            (idx, Some(parse_regularity(&tok[i..])))
        }
        None => (tok.parse::<usize>().unwrap_or(0), None),
    }
}

#[allow(clippy::too_many_arguments)]
pub(super) fn read_geometry_of_shape<I: Iterator<Item = String>>(
    t: ShapeType,
    tokens: &mut Peekable<I>,
    s: &mut TopoShape,
    locations: &LocationSet,
    curves: &CurveSet,
    curves2d: &Curve2dSet,
    surfaces: &SurfaceSet,
    polygons3d: &AsciiPolygon3DSet,
    pots: &AsciiPotSet,
    triangulations: &AsciiTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
) {
    match t {
        ShapeType::Vertex => read_vertex(tokens, s, locations, curves, curves2d, surfaces),
        ShapeType::Edge => read_edge(
            tokens,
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
        ShapeType::Face => {
            read_face(tokens, s, locations, surfaces, triangulations)
        }
        ShapeType::Wire | ShapeType::Shell | ShapeType::Solid | ShapeType::CompSolid
        | ShapeType::Compound => {}
        _ => {}
    }
}

fn read_vertex(
    tokens: &mut dyn Iterator<Item = String>,
    s: &mut TopoShape,
    locations: &LocationSet,
    curves: &CurveSet,
    curves2d: &Curve2dSet,
    surfaces: &SurfaceSet,
) {
    // `cxx:790-866`.
    let tol = get_real(tokens);
    let x = get_real(tokens);
    let y = get_real(tokens);
    let z = get_real(tokens);
    {
        let mut ts = s.tshape.write().expect("poisoned");
        let vc = ts.vertex_core_mut();
        vc.point = GpPnt::new(x, y, z);
        vc.tolerance = tol;
    }
    loop {
        let p1 = get_real(tokens);
        let val = get_real(tokens) as i32;
        if val <= 0 {
            break;
        }
        let mut pr: Option<PointRepresentation> = None;
        match val {
            1 => {
                let c = get_real(tokens) as usize;
                if let Some(curve) = curves.curve(c) {
                    pr = Some(PointRepresentation::OnCurve {
                        curve,
                        parameter: p1,
                        location: TopLocLocation::identity(),
                    });
                }
            }
            2 => {
                let pc = get_real(tokens) as usize;
                let si = get_real(tokens) as usize;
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
                let p2 = get_real(tokens);
                let si = get_real(tokens) as usize;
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
        let l = get_real(tokens) as usize;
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
}

#[allow(clippy::too_many_arguments)]
fn read_edge(
    tokens: &mut dyn Iterator<Item = String>,
    s: &mut TopoShape,
    locations: &LocationSet,
    curves: &CurveSet,
    curves2d: &Curve2dSet,
    surfaces: &SurfaceSet,
    polygons3d: &AsciiPolygon3DSet,
    pots: &AsciiPotSet,
    triangulations: &AsciiTriangulationSet,
    with_triangles: bool,
    format_nb: i32,
) {
    // `cxx:873-1048`.
    let reg = GeometryRegistry::global();
    {
        let mut ts = s.tshape.write().expect("poisoned");
        let _ = ts.edge_core_mut();
    }
    let tol = get_real(tokens);
    let same_param = get_real(tokens) as i32 == 1;
    let same_range = get_real(tokens) as i32 == 1;
    let degenerated = get_real(tokens) as i32 == 1;
    reg.set_edge_tolerance(s, tol);
    reg.set_same_parameter(s, same_param);
    reg.set_same_range(s, same_range);
    reg.set_degenerated(s, degenerated);

    loop {
        let val = get_real(tokens) as i32;
        if val <= 0 {
            break;
        }
        match val {
            1 => {
                let c = get_real(tokens) as usize;
                let l = get_real(tokens) as usize;
                let first = get_real(tokens);
                let last = get_real(tokens);
                if let Some(curve) = curves.curve(c) {
                    reg.set_edge_curve3d_at(s, curve, locations.location(l), tol);
                    reg.set_edge_range(s, first, last);
                }
            }
            2 | 3 => {
                let closed = val == 3;
                let pc = get_real(tokens) as usize;
                let mut pc2 = 0usize;
                let mut reg_c = 0u8;
                if closed {
                    let (idx, glued) = take_index_maybe_glued_regularity(tokens);
                    pc2 = idx;
                    reg_c = glued.unwrap_or_else(|| read_regularity(tokens));
                }
                let si = get_real(tokens) as usize;
                let l = get_real(tokens) as usize;
                let first = get_real(tokens);
                let last = get_real(tokens);
                if format_nb == 2 {
                    let _pfx = get_real(tokens);
                    let _pfy = get_real(tokens);
                    let _plx = get_real(tokens);
                    let _ply = get_real(tokens);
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
                let reg_c = read_regularity(tokens);
                let s1 = get_real(tokens) as usize;
                let l1 = get_real(tokens) as usize;
                let s2 = get_real(tokens) as usize;
                let l2 = get_real(tokens) as usize;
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
                // cxx:1088-1097 — Read always applies when index in range (no
                // myWithTriangles gate on Read).
                let _ = with_triangles;
                let pi = get_real(tokens) as usize;
                let l = get_real(tokens) as usize;
                if let (Some(poly), Some(edge)) = (polygons3d.get(pi), Edge::wrap(s.clone())) {
                    TopoBuilder::new().update_edge_polygon3d_at(
                        &edge,
                        Some(poly),
                        locations.location(l),
                    );
                }
            }
            6 | 7 => {
                // cxx:1100-1133 — Read always applies when indices valid.
                let _ = with_triangles;
                let closed = val == 7;
                let p1 = get_real(tokens) as usize;
                let mut p2 = 0usize;
                if closed {
                    p2 = get_real(tokens) as usize;
                }
                let ti = get_real(tokens) as usize;
                let l = get_real(tokens) as usize;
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
}

fn read_face<I: Iterator<Item = String>>(
    tokens: &mut Peekable<I>,
    s: &mut TopoShape,
    locations: &LocationSet,
    surfaces: &SurfaceSet,
    triangulations: &AsciiTriangulationSet,
) {
    // `cxx:1151-1204` (OCCT 8.0.1).
    let val = get_real(tokens) as i32;
    if val == 0 || val == 1 {
        let tol = get_real(tokens);
        let si = get_real(tokens) as usize;
        let l = get_real(tokens) as usize;
        let loc = locations.location(l);
        if let Some(surf) = surfaces.surface(si) {
            // `cxx:1166-1170`: `UpdateFace(S, Surface, Locations().Location(l), tol)`
            // then `NaturalRestriction`. Shape location is still identity here.
            let reg = GeometryRegistry::global();
            reg.update_face_surface_at(s, surf, &loc, tol);
            reg.set_natural_restriction(s, val == 1);
        } else {
            let mut ts = s.tshape.write().expect("poisoned");
            let fc = ts.face_core_mut();
            fc.tolerance = tol;
            fc.natural_restriction = val == 1;
            fc.location = loc;
        }
    } else if val == 2 {
        let ti = get_real(tokens) as usize;
        if let (Some(tri), Some(face)) = (triangulations.get(ti), Face::wrap(s.clone())) {
            TopoBuilder::new().update_face_triangulation(&face, Some(tri), true);
        }
        return;
    }
    // Optional next-line triangulation marker (`cxx:1190-1202`); token form: `2` then index.
    if tokens.peek().map(|t| t.as_str()) == Some("2") {
        tokens.next();
        let ti = get_real(tokens) as usize;
        if let (Some(tri), Some(face)) = (triangulations.get(ti), Face::wrap(s.clone())) {
            TopoBuilder::new().update_face_triangulation(&face, Some(tri), true);
        }
    }
}
