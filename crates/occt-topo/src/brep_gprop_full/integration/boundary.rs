use super::*;

/// Build the boundary arc for an edge of `face`, honouring the edge's
/// orientation.
///
/// `BRepGProp_Face::Load` (`BRepGProp_Face.cxx:164-185`) calls
/// `BRep_Tool::CurveOnSurface(E, S, L, a, b)` (`BRep_Tool.cxx:361-407`): the
/// stored COS wins; when none is attached, `CurveOnPlane` (`cxx:413-487`)
/// projects a planar edge's 3D curve. The former 3D + UV-inverse shortcut
/// skipped that plane projection and under-integrated screw's planar faces.
pub(in crate::brep_gprop_full) fn build_arc(e: &Edge, face: &Face, map: &UVMap) -> Option<BoundaryArc> {
    // Domain Init explores a FORWARD face (`BRepGProp_Domain.lxx:41`), so COS
    // lookup must not compose a REVERSED face into the edge (`CurveOnSurface(E,F)`
    // would reverse a copy of E when F is REVERSED, `cxx:343-347`).
    let fwd_face = Face(face.0.oriented(crate::abs::Orientation::Forward));
    if let Some((pc, a0, b0)) = crate::boptools_2d::curve_on_surface_range(e, &fwd_face) {
        if a0.is_finite() && b0.is_finite() && b0 > a0 {
            // `BRepGProp_Face::Load` (`cxx:176-182`): reverse the pcurve and map
            // the range when the edge is REVERSED.
            let (pc, a, b) = if e.orientation().is_reversed() {
                let (na, nb) = (pc.reversed_parameter(b0), pc.reversed_parameter(a0));
                (Arc::from(pc.reversed()), na, nb)
            } else {
                (pc, a0, b0)
            };
            let kind = classify_arc_kind2d(pc.as_ref(), a, b);
            return Some(BoundaryArc {
                geom: ArcGeom::Pcurve(pc),
                a,
                b,
                kind,
                reversed: false,
            });
        }
    }
    // Non-planar face with no stored pcurve: OCCT's Load returns false and
    // aborts the face integral. Keep the 3D + UV-inverse path so a missing
    // COS does not zero the whole face (port recovery, not an OCCT branch).
    let curve = BRepTool::edge_curve_world(e)?;
    let (a0, b0) = BRepTool::edge_parameters(e);
    if !(a0.is_finite() && b0.is_finite() && b0 > a0) {
        return None;
    }
    let (curve, a, b) = if e.orientation().is_reversed() {
        let (na, nb) = (curve.reversed_parameter(b0), curve.reversed_parameter(a0));
        (Arc::from(curve.reversed()), na, nb)
    } else {
        (curve, a0, b0)
    };
    let kind = classify_arc_kind(curve.as_ref(), a, b);
    Some(BoundaryArc {
        geom: ArcGeom::Curve3d(curve, map.clone()),
        a,
        b,
        kind,
        reversed: false,
    })
}

/// [`classify_arc_kind`] for a 2D pcurve (`ArcKind::Other` is the safe answer
/// for anything that is not a straight UV line).
pub(in crate::brep_gprop_full) fn classify_arc_kind2d(c: &dyn Curve2d, a: f64, b: f64) -> ArcKind {
    let mut is_line = true;
    for i in 0..=4 {
        let t = a + (b - a) * i as f64 / 4.0;
        let (_, _, d2) = c.d2(t);
        if d2.square_magnitude() > 1e-18 {
            is_line = false;
            break;
        }
    }
    if is_line {
        return ArcKind::Line;
    }
    ArcKind::Other
}

/// Classify the edge curve for integration-order purposes.
pub(in crate::brep_gprop_full) fn classify_arc_kind(c: &dyn Curve, a: f64, b: f64) -> ArcKind {
    // A line has vanishing second derivative.
    let mut is_line = true;
    for i in 0..=4 {
        let t = a + (b - a) * i as f64 / 4.0;
        let (_, _, d2) = c.d2(t);
        if d2.square_magnitude() > 1e-18 {
            is_line = false;
            break;
        }
    }
    if is_line {
        return ArcKind::Line;
    }
    // A circular arc has constant tangent speed and curvature.
    let mut speeds = Vec::with_capacity(6);
    let mut accs = Vec::with_capacity(6);
    for i in 0..=5 {
        let t = a + (b - a) * i as f64 / 5.0;
        let (_, d1, d2) = c.d2(t);
        speeds.push(d1.magnitude());
        accs.push(d2.magnitude());
    }
    let s0 = speeds[0];
    let a0 = accs[0];
    if s0 > 1e-12
        && a0 > 1e-12
        && speeds.iter().all(|&s| (s - s0).abs() < 1e-6 * s0.max(1.0))
        && accs.iter().all(|&a| (a - a0).abs() < 1e-6 * a0.max(1.0))
    {
        return ArcKind::Circle;
    }
    ArcKind::Other
}

/// UV bounds of a trimmed face from its boundary pcurves (`BRepTools::UVBounds`).
pub(in crate::brep_gprop_full) fn uv_bounds(s: &dyn Surface, arcs: &[BoundaryArc]) -> (f64, f64, f64, f64) {
    let mut u1 = f64::INFINITY;
    let mut u2 = f64::NEG_INFINITY;
    let mut v1 = f64::INFINITY;
    let mut v2 = f64::NEG_INFINITY;
    for arc in arcs {
        for k in 0..=16 {
            let t = arc.a + (arc.b - arc.a) * k as f64 / 16.0;
            let p = arc.value(s, t);
            u1 = u1.min(p.x());
            u2 = u2.max(p.x());
            v1 = v1.min(p.y());
            v2 = v2.max(p.y());
        }
    }
    if u1.is_finite() && u2.is_finite() {
        (u1, u2, v1, v2)
    } else {
        let (a, b) = s.u_range();
        let (c, d) = s.v_range();
        (a, b, c, d)
    }
}
