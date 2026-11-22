//! `ShapeAnalysis_TransferParametersProj::CopyNMVertex(V, toFace, fromFace)`.

use super::prelude::*;

/// `ShapeAnalysis_TransferParametersProj::CopyNMVertex(V, toFace, fromFace)`
/// (`Proj.cxx:715-802`).
///
/// The copy is a `BRep_TVertex::EmptyCopy` (`BRep_TVertex.cxx:33-39`): the point
/// and the tolerance come along, the representation list does not, so the loop
/// at `cxx:742-781` rebuilds it entry by entry -
/// `BRep_PointOnCurveOnSurface` / `BRep_PointOnCurve` are copied verbatim
/// (`cxx:750-761`), a `BRep_PointOnSurface` whose surface is `fromSurf` is
/// folded into `(apar1, apar2)` instead of being copied (`cxx:766-771`), and
/// every other `BRep_PointOnSurface` is copied (`cxx:772-779`).
///
/// When nothing matched or the carrier changed (`cxx:783`), the point is
/// projected onto `toFace`'s surface with `ShapeAnalysis_Surface::ValueOfUV`
/// and the vertex tolerance is widened to `Gap()` (`cxx:785-797`). The closing
/// `BRep_Builder::UpdateVertex(anewV, apar1, apar2, toFace, aTol)` (`cxx:800`)
/// is [`crate::brep_builder_update_vertex::update_vertex_on_face`].
///
/// Returns `None` for a vertex that is neither INTERNAL nor EXTERNAL
/// (`cxx:720-723` returns a null `TopoDS_Vertex` there), and for a `toFace`
/// without a surface, where `cxx:785-786` would build a null
/// `ShapeAnalysis_Surface`.
pub fn copy_nm_vertex_face(v: &Vertex, to_face: &Face, from_face: &Face) -> Option<Vertex> {
    if !matches!(v.0.orientation(), Orientation::Internal | Orientation::External) {
        return None; // cxx:720-723
    }
    // `BRep_Tool::Surface(fromFace, fromLoc)` / `(toFace, toLoc)` (`cxx:727-729`):
    // location out-arg is the face location.
    let from_surf = BRepTool::face_surface(from_face);
    let to_surf = BRepTool::face_surface(to_face);
    let from_loc = from_face.0.location();
    let to_loc = to_face.0.location();

    // `cxx:731-732`: `anewV = TopoDS::Vertex(theV.EmptyCopied())`, then
    // `gp_Pnt apv = BRep_Tool::Pnt(anewV)` - the empty copy kept the point.
    let anew = Vertex::wrap(v.0.empty_copied())?;
    let apv = BRepTool::vertex_point(v);
    let registry = GeometryRegistry::global();
    registry.set_vertex(
        &anew.0,
        crate::tgeometry::VertexGeom {
            point: apv,
            tolerance: BRepTool::vertex_tolerance(v),
        },
    );

    // `cxx:742-781`: walk the source representations, filling `anewV`'s list.
    let src_points = match v.0.tshape.read() {
        Ok(ts) => ts.vertex_core().map(|c| c.points.clone()).unwrap_or_default(),
        Err(_) => Vec::new(),
    };
    let mut copied: Vec<PointRepresentation> = Vec::with_capacity(src_points.len());
    let mut has_repr = false;
    let mut apar1 = 0.0;
    let mut apar2 = 0.0;
    for pr in &src_points {
        match pr {
            // `cxx:750-755`.
            PointRepresentation::OnCurveOnSurface { .. } => copied.push(pr.clone()),
            // `cxx:756-761`.
            PointRepresentation::OnCurve { .. } => copied.push(pr.clone()),
            // `cxx:762-779`: only the representation living on `fromSurf` is
            // consumed; the others are copied as they are.
            PointRepresentation::OnSurface {
                surface,
                parameter,
                parameter2,
                ..
            } => {
                if from_surf.as_ref().is_some_and(|s| Arc::ptr_eq(s, surface)) {
                    apar1 = *parameter;
                    apar2 = *parameter2;
                    has_repr = true;
                } else {
                    copied.push(pr.clone());
                }
            }
        }
    }
    {
        let mut ts = anew.0.tshape.write().expect("poisoned TShape lock");
        ts.vertex_core_mut().points = copied;
    }

    // `cxx:782`: `aTol = BRep_Tool::Tolerance(anewV)`.
    let mut a_tol = BRepTool::vertex_tolerance(&anew);
    // `cxx:783`: `!hasRepr || (fromSurf != toSurf || fromLoc != toLoc)`.
    let same_surf = match (from_surf.as_ref(), to_surf.as_ref()) {
        (Some(a), Some(b)) => Arc::ptr_eq(a, b),
        (None, None) => true,
        _ => false,
    };
    let same_loc = from_loc.is_equal(to_loc);
    if !has_repr || !same_surf || !same_loc {
        let s = to_surf?; // `cxx:783`
        let (p2d, gap) = surface_value_of_uv_with_gap(s.as_ref(), &apv, CONFUSION);
        apar1 = p2d.x();
        apar2 = p2d.y();
        if a_tol < gap {
            a_tol = gap + 0.1 * CONFUSION; // `cxx:791-794`
        }
    }

    // `cxx:800`: `aB.UpdateVertex(anewV, apar1, apar2, toFace, aTol)`.
    let _ = crate::brep_builder_update_vertex::update_vertex_on_face(
        &anew.0, apar1, apar2, &to_face.0, a_tol,
    );
    Some(anew)
}

/// `ShapeAnalysis_TransferParametersProj::CopyNMVertex(V, toedge, fromedge)`
/// (`Proj.cxx:562-710`).
///
/// Copies an INTERNAL/EXTERNAL vertex onto `toedge`, transferring point
/// representations that do not live on `fromedge`'s 3D/pcurve carriers and
/// projecting the parameter onto `toedge` when needed (`cxx:661-675`). The
/// closing `UpdateVertex(anewV, apar, toedge, aTol)` (`cxx:675`) is
/// [`crate::brep_builder_update_vertex::update_vertex_on_edge`]; the pcurve
/// tolerance raise loop is `cxx:677-709`.
///
/// Returns `None` when `theV` is neither INTERNAL nor EXTERNAL (`cxx:566-570`).
pub fn copy_nm_vertex_edge(v: &Vertex, to_edge: &Edge, from_edge: &Edge) -> Option<Vertex> {
    if !matches!(v.0.orientation(), Orientation::Internal | Orientation::External) {
        return None; // cxx:566-570
    }

    let registry = GeometryRegistry::global();
    // `cxx:572-578`: Curve(fromedge, fromLoc, f1, l1) / Curve(toedge, f2, l2).
    let c1 = BRepTool::edge_curve(from_edge);
    let (f1, l1) = BRepTool::edge_parameters(from_edge);
    let c2 = BRepTool::edge_curve(to_edge);
    let (f2, l2) = BRepTool::edge_parameters(to_edge);
    // Healing path keeps locations identity (`transfer_params` module note).
    let from_loc = occt_core::toploc::TopLocLocation::identity();

    let anew = Vertex::wrap(v.0.empty_copied())?;
    let apv = BRepTool::vertex_point(v);
    registry.set_vertex(
        &anew.0,
        crate::tgeometry::VertexGeom {
            point: apv,
            tolerance: BRepTool::vertex_tolerance(v),
        },
    );

    let src_points = match v.0.tshape.read() {
        Ok(ts) => ts.vertex_core().map(|c| c.points.clone()).unwrap_or_default(),
        Err(_) => Vec::new(),
    };
    let from_pcs = registry.edge_pcurve_reps_with_location(&from_edge.0);
    let mut copied: Vec<PointRepresentation> = Vec::with_capacity(src_points.len());
    let mut a_old_par = f64::MAX;
    let mut has_repr = false;

    for pr in &src_points {
        // `cxx:594-597`: null handle skip — not modelled.
        // `cxx:598-603`: IsPointOnCurve(C1, fromLoc) — consume, do not copy.
        if let (Some(c1r), PointRepresentation::OnCurve { .. }) = (c1.as_ref(), pr) {
            if pr.is_point_on_curve_of(c1r, &from_loc) {
                a_old_par = pr.parameter();
                has_repr = true;
                continue;
            }
        }
        // `cxx:604-613`: PointOnSurface — always copy.
        if pr.is_point_on_surface() {
            copied.push(pr.clone());
            continue;
        }
        // `cxx:614-644`: PointOnCurveOnSurface matching a fromedge COS — consume.
        if pr.is_point_on_curve_on_surface() {
            let mut found = false;
            if let PointRepresentation::OnCurveOnSurface {
                pcurve,
                surface,
                ..
            } = pr
            {
                for (surf, pc, _, _, _gc_loc) in &from_pcs {
                    // `cxx:628`: aL = fromGC->Location().Predivided(theV.Location())
                    // — identity in this path.
                    if pr.is_point_on_curve_on_surface_of(pc, surf, &from_loc)
                        || (Arc::ptr_eq(pcurve, pc) && Arc::ptr_eq(surface, surf))
                    {
                        found = true;
                        if !has_repr {
                            a_old_par = pr.parameter();
                        }
                        break;
                    }
                }
            }
            if found {
                continue;
            }
        }
        // `cxx:645-659`: remaining OnCurve / OnCurveOnSurface — copy.
        if pr.is_point_on_curve() || pr.is_point_on_curve_on_surface() {
            copied.push(pr.clone());
        }
    }
    {
        let mut ts = anew.0.tshape.write().expect("poisoned TShape lock");
        ts.vertex_core_mut().points = copied;
    }

    let mut apar = a_old_par;
    let mut a_tol = BRepTool::vertex_tolerance(v);
    // `cxx:663-673`: project when no repr or ranges differ.
    let ranges_differ = (f1 - f2).abs() > PCONFUSION || (l1 - l2).abs() > PCONFUSION;
    if (!has_repr || ranges_differ) && c2.is_some() {
        let c2r = c2.as_ref().unwrap();
        let proj = project_adaptor(c2r.as_ref(), &apv, CONFUSION, true);
        apar = proj.param;
        if a_tol < proj.distance {
            a_tol = proj.distance;
        }
    } else if !has_repr {
        apar = 0.5 * (f2 + l2);
    }

    // `cxx:675`: UpdateVertex(anewV, apar, toedge, aTol).
    let _ = crate::brep_builder_update_vertex::update_vertex_on_edge(
        &anew.0, apar, &to_edge.0, a_tol,
    );

    // `cxx:677-709`: raise tolerance from toedge pcurves at `apar`.
    let mut need_update = false;
    let a_pv = BRepTool::vertex_point(&anew);
    for (surf, pc, _, _, _loc) in registry.edge_pcurve_reps_with_location(&to_edge.0) {
        let p2d = pc.d0(apar);
        let p3d = surf.d0(p2d.x(), p2d.y());
        let adist = a_pv.distance(&p3d);
        if adist > a_tol {
            a_tol = adist;
            need_update = true;
        }
    }
    if need_update {
        registry.raise_vertex_tolerance(&anew.0, a_tol);
    }
    Some(anew)
}

