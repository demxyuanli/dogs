//! Port of `BRepBndLib::Add(const TopoDS_Shape& S, Bnd_Box& B, bool useTriangulation)`
//! (`BRepBndLib.cxx:81-215`).
//!
//! The `useTriangulation == false` control flow is the one the mesh pipeline
//! needs (`Prs3d::GetDeflection`, `Prs3d.hxx:66-72`): every face whose surface
//! is not a plane contributes `BndLib_AddSurface::Add` (restricted to the
//! face's `BRepTools::UVBounds`), a plane face contributes the
//! `BndLib_Add3dCurve::Add` bounds of its boundary edges plus the face
//! tolerance, and every edge not owned by a face contributes
//! `BndLib_Add3dCurve::Add`. The box is built from the control net / analytic
//! extrema OCCT uses, not from a sampled envelope.
//!
//! Also ports `BRepBndLib::AddClose(S, B)` (`BRepBndLib.cxx:221-249`), the
//! wireframe-only bound: edges' 3d curves plus the vertices outside them.
//!
//! PARK (no `Poly_Triangulation` / `Poly_Polygon3D` in this port's BRep
//! registry; reported, not fudged):
//! - the triangulation arm of the face loop (`BRepBndLib.cxx:95-101`) and of
//!   the free-edge loop (`:157-179`), both reachable only when the shape
//!   already carries a triangulation. A face with a surface never reaches
//!   them here, so the geometry arms below are the whole `false` path.
//! - edges that carry only a pcurve (`BRepAdaptor_Curve::Initialize` fallback,
//!   `BRepAdaptor_Curve.cxx:93-106`): the registry stores 3d curves only, so
//!   such an edge is skipped.
//! - `TopoDS_Compound` / `CompSolid` need no special case in `Add`: the shape
//!   is traversed by `TopExp_Explorer`, and this port walks the same children
//!   tree. Vertices are never added by `Add`.

use std::collections::HashSet;
use std::sync::Arc;

use occt_core::bnd::BndBox;

use crate::brep_tool::BRepTool;
use crate::brep_uv_bounds::uv_box_of_face;
use crate::abs::ShapeType;
use occt_geom::geom_bnd_lib::curve3d::box_curve;
use occt_geom::geom_bnd_lib::surface3d::{add_surface, surface_kind, GeomAbsSurfaceType};
use crate::shape::{Edge, Face, TopoShape, Vertex};
use crate::topo_tools::{edges_of, explorer_shapes_avoiding, faces_of, vertices_of};

/// `BRepTools::UVBounds(F, UMin, UMax, VMin, VMax)` (`BRepTools.cxx:110-125`):
/// scalar form of `BRepTools::AddUVBounds`, with the void/whole fallbacks.
fn uv_bounds(f: &Face) -> (f64, f64, f64, f64) {
    let b = uv_box_of_face(f);
    if b.is_void() {
        (1.0, -1.0, 1.0, -1.0)
    } else if b.is_whole() {
        (-1.0, 1.0, -1.0, 1.0)
    } else {
        match b.get() {
            Some((x, y, xx, yy)) => (x, xx, y, yy),
            None => (1.0, -1.0, 1.0, -1.0),
        }
    }
}

/// `BRepAdaptor_Curve::Initialize(E)` + `BndLib_Add3dCurve::Add(BC, Tol, B)`
/// (`BRepBndLib.cxx:126-129`, `:148-150`).
fn add_edge_curve(e: &Edge, b: &mut BndBox) {
    // `BRep_Tool::IsGeometric(edge)` (`BRep_Tool.cxx:238-262`): a 3d curve or a
    // curve on surface. PARK: a pcurve-only edge is skipped (see module doc).
    let Some(curve) = BRepTool::edge_curve_world(e) else {
        return;
    };
    let (u1, u2) = BRepTool::edge_parameters(e);
    let tol = BRepTool::edge_tolerance(e);
    let eb = box_curve(curve.as_ref(), u1, u2, tol);
    if crate::debug_flags::value("EDGEBOX").is_some() {
        // Probe: per-edge 3D box, the `BRepBndLib::Add` plane arm's only input
        // (`BRepBndLib.cxx:126-129`). Counterpart: `zz_edge_box.cpp`.
        let kind = if curve.is_line() {
            "line"
        } else if curve.gp_circ().is_some() {
            "circle"
        } else if curve.bspline_poles().is_some() {
            "bspline"
        } else if curve.bezier_poles().is_some() {
            "bezier"
        } else {
            "other"
        };
        let (np, py0, py1, pz0, pz1) = match curve.bspline_poles() {
            Some(p) => (
                p.len(),
                p.iter().fold(f64::INFINITY, |a, q| a.min(q.y())),
                p.iter().fold(f64::NEG_INFINITY, |a, q| a.max(q.y())),
                p.iter().fold(f64::INFINITY, |a, q| a.min(q.z())),
                p.iter().fold(f64::NEG_INFINITY, |a, q| a.max(q.z())),
            ),
            None => (0, 0.0, 0.0, 0.0, 0.0),
        };
        eprintln!(
            "EDGEBOX kind={kind} poles={np} py=({py0:.17},{py1:.17}) pz=({pz0:.17},{pz1:.17}) range=({u1:.17},{u2:.17}) tol={tol:.3e} box={:?}",
            eb.get()
        );
    }
    b.add_box(&eb);
}

/// `TopExp_Explorer(S, TopAbs_EDGE, TopAbs_FACE)` (`BRepBndLib.cxx:142`):
/// the edges of `S` that are not sub-shapes of any face of `S`.
fn edges_not_in_faces(s: &TopoShape) -> Vec<Edge> {
    let mut in_faces: HashSet<usize> = HashSet::new();
    for f in faces_of(s) {
        for e in edges_of(&f.0) {
            in_faces.insert(Arc::as_ptr(&e.0.tshape) as usize);
        }
    }
    edges_of(s)
        .into_iter()
        .filter(|e| !in_faces.contains(&(Arc::as_ptr(&e.0.tshape) as usize)))
        .collect()
}

/// `TopExp_Explorer(S, TopAbs_VERTEX, TopAbs_EDGE)` (`BRepBndLib.cxx:208`):
/// the vertices of `S` that are not sub-shapes of any edge of `S`.
fn vertices_not_in_edges(s: &TopoShape) -> Vec<Vertex> {
    let mut in_edges: HashSet<usize> = HashSet::new();
    for e in edges_of(s) {
        for v in vertices_of(&e.0) {
            in_edges.insert(Arc::as_ptr(&v.0.tshape) as usize);
        }
    }
    vertices_of(s)
        .into_iter()
        .filter(|v| !in_edges.contains(&(Arc::as_ptr(&v.0.tshape) as usize)))
        .collect()
}

/// `BRepBndLib::Add(S, B, useTriangulation)` (`BRepBndLib.cxx:81-215`).
pub fn add(shape: &TopoShape, b: &mut BndBox, use_triangulation: bool) {
    // PARK: `BRep_Tool::Triangulation` / `BRep_Tool::Polygon3D` are always null
    // in this port, so both triangulation arms are unreachable. The flag is
    // accepted for call parity with `BRepBndLib::Add(S, B, false)`.
    let _ = use_triangulation;

    // Add the faces.
    for f in faces_of(shape) {
        let Some(gs) = BRepTool::face_surface_world(&f) else {
            // `GS.IsNull()` and no triangulation: the face contributes nothing.
            continue;
        };
        if surface_kind(gs.as_ref()) != GeomAbsSurfaceType::Plane {
            let (u1, u2, v1, v2) = uv_bounds(&f);
            let tol = BRepTool::face_tolerance(&f);
            if crate::debug_flags::value("FACEBOX").is_some() {
                let mut probe = BndBox::new();
                add_surface(&gs, u1, u2, v1, v2, tol, &mut probe);
                eprintln!(
                    "FACEBOX type={:?} uv=({u1:.17},{u2:.17},{v1:.17},{v2:.17}) tol={tol:.3e} box={:?}",
                    surface_kind(gs.as_ref()),
                    probe.get()
                );
            }
            add_surface(&gs, u1, u2, v1, v2, tol, b);
        } else {
            // Plane: work directly on the 3d curves of the boundary edges.
            let face_edges = edges_of(&f.0);
            if face_edges.is_empty() {
                let (u1, u2, v1, v2) = uv_bounds(&f);
                let tol = BRepTool::face_tolerance(&f);
                add_surface(&gs, u1, u2, v1, v2, tol, b);
            } else {
                for e in &face_edges {
                    add_edge_curve(e, b);
                }
                let ft = BRepTool::face_tolerance(&f);
                b.enlarge(ft);
            }
        }
    }

    // Add the edges not in faces.
    for e in edges_not_in_faces(shape) {
        add_edge_curve(&e, b);
    }

    // Add the vertices not in edges (`BRepBndLib.cxx:206-213`).
    for v in vertices_not_in_edges(shape) {
        b.add_point(&BRepTool::vertex_point_world(&v));
        b.enlarge(BRepTool::vertex_tolerance(&v));
    }
}

/// `BRepBndLib::Add(S, B, false)` + `Bnd_Box::Gap` view, mirroring the
/// `shape_bbox` entry point used by the mesh pipeline.
pub fn shape_bnd_box(shape: &TopoShape) -> BndBox {
    let mut b = BndBox::new();
    add(shape, &mut b, false);
    b
}

/// `BRepBndLib::AddClose(S, B)` (`BRepBndLib.cxx:221-249`): the boundary of the
/// shape only - every edge's 3d curve and every vertex that is not a sub-shape
/// of an edge. No face surface, so the box is tight around the wireframe.
pub fn add_close(shape: &TopoShape, b: &mut BndBox) {
    // `cxx:231-240`: `TopExp_Explorer(S, TopAbs_EDGE)`; `BRepAdaptor_Curve` +
    // `BndLib_Add3dCurve::Add(BC, 0., B)` for the geometric edges.
    for edge in explorer_shapes_avoiding(shape, ShapeType::Edge, ShapeType::Shape) {
        let Some(e) = Edge::wrap(edge) else {
            continue;
        };
        // `BRep_Tool::IsGeometric`.
        let Some(curve) = BRepTool::edge_curve_world(&e) else {
            continue;
        };
        let (u1, u2) = BRepTool::edge_parameters(&e);
        // `BRepBndLib.cxx:241`: `BndLib_Add3dCurve::Add(C3d->Curve(), u1, u2, 0.0, B)`.
        b.add_box(&box_curve(curve.as_ref(), u1, u2, 0.0));
    }

    // `cxx:244-248`: `TopExp_Explorer(S, TopAbs_VERTEX, TopAbs_EDGE)` -
    // `Bnd_Box::Add(BRep_Tool::Pnt(...))`, with no tolerance.
    for vertex in explorer_shapes_avoiding(shape, ShapeType::Vertex, ShapeType::Edge) {
        let Some(v) = Vertex::wrap(vertex) else {
            continue;
        };
        b.add_point(&BRepTool::vertex_point_world(&v));
    }
}
