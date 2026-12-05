use super::prelude::*;
use super::*;


/// Align the pcurve endpoints with the surface projection of the edge's 3D
/// endpoints (`BRepLib::SameParameter`-style endpoint correction).
///
/// When the pcurve spans the full edge range `[a, b]`, each endpoint is
/// compared against the projection of the edge's 3D curve point at `a` / `b`
/// onto the face surface. If the 2D deviation exceeds `tol`, the pcurve is
/// re-fitted as a degree-1 B-spline over `[a, b]` whose endpoints are the
/// projected values. A pcurve trimmed to a proper sub-range already ends on
/// the face boundary and is returned unchanged; periodic (circle) pcurves are
/// also left alone.
pub(super) fn align_pcurve_endpoints(
    pc: &Arc<dyn Curve2d>,
    edge: &Edge,
    face: &Face,
    tol: f64,
) -> Result<Arc<dyn Curve2d>, String> {
    if pc.is_periodic() {
        return Ok(pc.clone());
    }
    let (a, b) = GeometryRegistry::global().edge_parameters(&edge.0);
    if !a.is_finite() || !b.is_finite() || b - a < 1e-15 {
        return Ok(pc.clone());
    }
    let (p0, p1) = (pc.first_parameter(), pc.last_parameter());
    // A bounded pcurve that no longer spans the edge range was clipped by the
    // trim step — its endpoints are the intended face-boundary points.
    if p0.is_finite() && p1.is_finite() && ((a - p0).abs() > 1e-9 || (b - p1).abs() > 1e-9) {
        return Ok(pc.clone());
    }
    let Some(c3d) = GeometryRegistry::global().edge_curve(&edge.0) else { return Ok(pc.clone()) };
    let q0 = pc.d0(a);
    let q1 = pc.d0(b);
    let Some((u0, v0, _)) = project_point_on_face(face, &c3d.d0(a)) else { return Ok(pc.clone()) };
    let Some((u1, v1, _)) = project_point_on_face(face, &c3d.d0(b)) else { return Ok(pc.clone()) };
    let t0t = GpPnt2d::new(u0, v0);
    let t1t = GpPnt2d::new(u1, v1);
    if q0.distance(&t0t) <= tol && q1.distance(&t1t) <= tol {
        return Ok(pc.clone());
    }
    // Re-fit a degree-1 B-spline over [a, b] with the corrected endpoints.
    let n = 33;
    let mut pts: Vec<GpPnt2d> = (0..n)
        .map(|i| pc.d0(a + (b - a) * i as f64 / (n - 1) as f64))
        .collect();
    pts[0] = t0t;
    pts[n - 1] = t1t;
    let bs = bspline_from_pts_2d(&pts, a, b, 1)?;
    Ok(Arc::new(bs))
}
/// Fit a degree-`degree` clamped B-spline through `pts` over `[a, b]` — a
/// polyline for degree 1, mirroring the fitter used by
/// [`crate::pcurve_full`].
pub(super) fn bspline_from_pts_2d(
    pts: &[GpPnt2d],
    a: f64,
    b: f64,
    degree: usize,
) -> Result<Geom2dBSplineCurve, String> {
    if pts.len() < 2 {
        return Err("bspline_from_pts_2d: need at least 2 points".into());
    }
    if degree >= pts.len() {
        return Err("bspline_from_pts_2d: degree below pole count".into());
    }
    let mut knots = occt_core::bspl::knots::build_uniform_knots(pts.len(), degree);
    for k in knots.iter_mut() {
        *k = a + (b - a) * *k;
    }
    let xs: Vec<f64> = pts.iter().map(|p| p.x()).collect();
    let ys: Vec<f64> = pts.iter().map(|p| p.y()).collect();
    Geom2dBSplineCurve::new(xs, ys, knots, degree).map_err(|e| e.to_string())
}

/// Update the endpoint-vertex tolerances of `edge` after a pcurve was built on
/// `face` (OCCT `UpdateVertices`): grow each vertex to cover the deviation
/// between the 3D curve point and the surface point mapped by the pcurve at
/// the boundary parameter, and floor it at the face 2D tolerance.
pub(super) fn update_vertices_full(edge: &Edge, face: &Face, pc: &Arc<dyn Curve2d>, face_tol: f64) {
    let Some(c3d) = GeometryRegistry::global().edge_curve(&edge.0) else { return };
    let Some(surf) = GeometryRegistry::global().face_surface(&face.0) else { return };
    let (a, b) = GeometryRegistry::global().edge_parameters(&edge.0);
    if !a.is_finite() || !b.is_finite() {
        return;
    }
    let verts = edge_vertex_shapes(edge);
    for (j, t) in [(0usize, a), (1, b)] {
        if let Some(v) = verts.get(j) {
            let vtx = Vertex(v.clone());
            let tol = BRepTool::vertex_tolerance(&vtx);
            let p3d = c3d.d0(t);
            let q = pc.d0(t);
            let p3dx = surf.d0(q.x(), q.y());
            let d = p3d.distance(&p3dx);
            let mut want = tol;
            if d > tol {
                want = d + crate::algo_tools::D_TOLERANCE;
            }
            if face_tol > want {
                want = face_tol;
            }
            if want > tol {
                vtx.set_tolerance(want);
            }
        }
    }
}

// ---------------------------------------------------------------------------
// SplitEdge (single-edge split helper)
// ---------------------------------------------------------------------------

/// Create a new sub-edge of `edge` bounded by the vertices `v1`/`v2` at the
/// parameters `t1`/`t2` and append it to the data structure.
///
/// Port of `BOPAlgo_PaveFiller::SplitEdge`. Returns the DS index of the new
/// edge.
pub fn make_split_edge<F: PaveFillerLike>(
    f: &mut F,
    edge: usize,
    v1: usize,
    t1: f64,
    v2: usize,
    t2: f64,
) -> Result<usize, String> {
    let e_shape = f
        .ds()
        .shape(edge)
        .ok_or_else(|| format!("make_split_edge: edge {edge} not found"))?
        .clone();
    let v1_shape = f
        .ds()
        .shape(v1)
        .ok_or_else(|| format!("make_split_edge: vertex {v1} not found"))?
        .clone();
    let v2_shape = f
        .ds()
        .shape(v2)
        .ok_or_else(|| format!("make_split_edge: vertex {v2} not found"))?
        .clone();
    let sp = AlgoTools::make_split_edge(&Edge(e_shape), Some(&v1_shape), t1, Some(&v2_shape), t2)?;
    let mut si = BopdsShapeInfo::new(sp.0);
    si.change_sub_shapes().extend_from_slice(&[v1, v2]);
    Ok(f.ds_mut().append_info(si))
}

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

/// The vertex child shapes of an edge (its two boundary vertices).
pub(super) fn edge_vertex_shapes(edge: &Edge) -> Vec<TopoShape> {
    edge.0
        .tshape
        .read()
        .unwrap()
        .children
        .iter()
        .filter(|h| h.shape_type() == ShapeType::Vertex)
        .cloned()
        .collect()
}
