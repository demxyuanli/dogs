//! `BRep_Tool::CurveOnSurface` and its parameter-range overload
//! (`BRep_Tool.cxx:335-407`), plus `BRep_Tool::CurveOnPlane`
//! (`BRep_Tool.cxx:413-487`).
//!
//! TKBRep-level: every arm reads the edge's `TShape` p-curve table (the
//! `BRep_GCurve` list, here `GeometryRegistry::edge_pcurves`) and, when nothing
//! is stored, the plane projection `CurveOnPlane` OCCT falls back to
//! (`BRep_Tool.cxx:401-406`). The geometry half of `CurveOnPlane`
//! (`GeomProjLib::ProjectOnPlane` + `ProjLib_ProjectedCurve`) lives in
//! `occt-geom::projlib_project_on_plane`.
//!
//! `BOPTools_AlgoTools2D` (`occt_topo::boptools_2d`) re-exports these so its
//! own call sites keep the `BOPTools_AlgoTools2D` surface.

use std::sync::Arc;

use occt_core::precision::PCONFUSION;
use occt_geom::Curve;
use occt_geom2d::curve::Curve2d;

use crate::abs::Orientation;
use crate::shape::{Edge, Face};
use crate::tgeometry::GeometryRegistry;

/// The stored p-curve of `edge` on `face`, if one has been attached to the
/// edge for that face (`BRep_Tool::CurveOnSurface`).
///
/// Unlike OCCT's `CurveOnSurface` this never builds — it is a pure read of the
/// [`GeometryRegistry`] side-table.
pub fn curve_on_surface(edge: &Edge, face: &Face) -> Option<Arc<dyn Curve2d>> {
    let reg = GeometryRegistry::global();
    let pcs = reg.edge_pcurves_on_face(&edge.0, &face.0);
    // `BRep_Tool::CurveOnSurface(E, F)` (`BRep_Tool.cxx:343-347`) reverses a
    // copy of the edge when the face is REVERSED, then the closed-surface arm
    // (`cxx:388-395`) returns `PCurve2` for that copy and `PCurve` otherwise.
    if seam_reads_pcurve2(edge, face) {
        if let Some(second) = pcs.get(1) {
            return Some(second.clone());
        }
    }
    pcs.into_iter().next()
}

/// `BRep_Tool::CurveOnSurface(E, F)` (`BRep_Tool.cxx:343-347`, `:388-395`):
/// PCurve2 is selected when exactly one of the edge and the face is REVERSED.
pub fn seam_reads_pcurve2(edge: &Edge, face: &Face) -> bool {
    let edge_rev = edge.0.orientation() == Orientation::Reversed;
    let face_rev = face.0.orientation() == Orientation::Reversed;
    edge_rev != face_rev
}

/// `BRep_Tool::CurveOnSurface(edge, face, first, last)`: stored p-curve plus
/// the CurveOnSurface representation range (`BRep_GCurve::First/Last`).
/// Falls back to the 3D edge range, then the 2d curve domain.
///
/// When no COS is stored, `BRep_Tool.cxx:401-406` projects onto a plane via
/// `CurveOnPlane` and sets `First/Last` to the 3D edge `f,l` (`cxx:452-453`).
pub fn curve_on_surface_range(edge: &Edge, face: &Face) -> Option<(Arc<dyn Curve2d>, f64, f64)> {
    if let Some(pc) = curve_on_surface(edge, face) {
        let reg = GeometryRegistry::global();
        if let Some((t1, t2)) = reg.pcurve_range_on_face(&edge.0, &face.0) {
            if t1.is_finite() && t2.is_finite() {
                return Some((pc, t1, t2));
            }
        }
        let (t1, t2) = reg.edge_parameters(&edge.0);
        if t1.is_finite() && t2.is_finite() {
            return Some((pc, t1, t2));
        }
        let (a, b) = (pc.first_parameter(), pc.last_parameter());
        if a.is_finite() && b.is_finite() {
            return Some((pc, a, b));
        }
        return None;
    }
    curve_on_plane(edge, face)
}

/// `isValidTrimRange` (`BRep_Tool.cxx:77-99`): trim bounds must be ordered and
/// lie inside the effective basis domain (or the basis is periodic).
fn is_valid_trim_range(curve: &dyn Curve, first: f64, last: f64) -> bool {
    let trim_first = first.min(last);
    let trim_last = first.max(last);
    if !(trim_first < trim_last) {
        return false;
    }
    // Unwrap nested `Geom_TrimmedCurve` (`cxx:88-95`).
    let mut basis: Arc<dyn Curve> = Arc::from(curve.clone_dyn());
    while let Some((inner, _, _)) = basis.geom_trimmed_immediate() {
        basis = inner;
    }
    basis.is_periodic()
        || (basis.first_parameter() - trim_first <= PCONFUSION
            && trim_last - basis.last_parameter() <= PCONFUSION)
}

/// `BRep_Tool::CurveOnPlane` (`BRep_Tool.cxx:413-487`): when the face surface
/// is a plane (or a rectangular trim of a plane) and the edge carries a 3D
/// curve, project that curve onto the plane and answer the 2d result with the
/// edge's 3D parameter range.
///
/// Control flow mirrors the cxx:
/// 1. reject non-plane surfaces (`cxx:421-438`);
/// 2. reject edges without a 3D curve (`cxx:440-449`);
/// 3. relative location `curveLoc.Predivided(faceLoc)` (`cxx:451`);
/// 4. `First/Last` keep the pre-transform edge range (`cxx:452-453`);
/// 5. transform the curve and remap local trim params when needed (`cxx:456-462`);
/// 6. reject an invalid trim (`cxx:464-467`);
/// 7. `GeomProjLib::ProjectOnPlane` + `ProjLib_ProjectedCurve` (`cxx:469-479`).
pub fn curve_on_plane(edge: &Edge, face: &Face) -> Option<(Arc<dyn Curve2d>, f64, f64)> {
    let reg = GeometryRegistry::global();
    let surf = reg.face_surface(&face.0)?;
    // `cxx:421-438`: `Geom_Plane` or `Geom_RectangularTrimmedSurface` whose
    // basis is a plane. Adaptor-type plane detection matches that pair.
    if !occt_geom::surface_kind::is_plane_type(surf.as_ref()) {
        return None;
    }
    // `cxx:440-449`: `BRep_Tool::Curve(E, aCurveLocation, f, l)`.
    let (c3d, curve_loc) = reg.edge_curve_with_location(&edge.0)?;
    let (mut f, mut l) = reg.edge_parameters(&edge.0);
    // `cxx:451-453`: relative location against the face surface location, then
    // publish the *pre-transform* range as First/Last.
    let relative = curve_loc.predivided(face.0.location());
    let first = f;
    let last = l;
    let c3d: Arc<dyn Curve> = if relative.is_identity() {
        c3d
    } else {
        // `cxx:456-462`.
        let trsf = relative.transformation();
        let transformed: Arc<dyn Curve> = Arc::from(c3d.transformed(&trsf));
        f = transformed.transformed_parameter(f, &trsf);
        l = transformed.transformed_parameter(l, &trsf);
        transformed
    };
    if !is_valid_trim_range(c3d.as_ref(), f, l) {
        return None;
    }
    // `cxx:469-485`: ProjectOnPlane(KeepParam=true) then ProjectedCurve; the
    // geometry helper unwraps a resulting 2d TrimmedCurve to its basis.
    //
    // A near-perpendicular conic has no analytic projection: OCCT's
    // `ProjLib_ProjectOnPlane` switches to `PerformApprox` over the trimmed
    // curve (`cxx:663-669`, `:773-781`), whose knots are the edge's own range.
    // The analytic helper answers `None` there, so the trim-aware arm runs.
    let pc = occt_geom::projlib_project_on_plane::curve_on_plane(c3d.as_ref(), surf.as_ref())
        .or_else(|| {
            occt_geom::projlib_project_on_plane::curve_on_plane_trimmed(
                c3d.as_ref(),
                surf.as_ref(),
                f,
                l,
            )
        })?;
    Some((pc, first, last))
}
