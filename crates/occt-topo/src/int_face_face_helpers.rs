//! Surface/curve helpers used by FaceFace analytic pairs and result assembly.

use std::sync::Arc;

use occt_core::gp::{
    GpAx2, GpCirc, GpCone, GpCylinder, GpDir, GpPln, GpPnt, GpSphere, GpTorus, GpVec,
};
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use crate::brep_surface::SurfaceKind;
use crate::inttools_data::IntRange;
use crate::shape::Face;

/// Default half-extent used when an intersection curve reports an unbounded
/// parameter range, so it can still be represented in a `FaceFaceCurve`.
pub(crate) const DEFAULT_WINDOW: f64 = 4.0;

/// `IndexType` (`IntTools_FaceFace.cxx:2844-2894`).
///
/// `BRepAdaptor_Surface::GetType` unwraps a rectangular trim, then ranks
/// plane, cylinder, cone, sphere, torus, Bezier, B-spline, revolution,
/// extrusion, offset and other. `SortTypes` swaps when the first index is
/// smaller (`cxx:2835`).
pub(crate) fn surface_sort_index(s: &dyn Surface) -> i32 {
    if let Some(basis) = s.rectangular_trimmed_basis() {
        return surface_sort_index(basis.as_ref());
    }
    if s.gp_pln().is_some() {
        0
    } else if s.gp_cylinder().is_some() {
        1
    } else if s.gp_cone().is_some() {
        2
    } else if s.gp_sphere().is_some() {
        3
    } else if s.gp_torus().is_some() {
        4
    } else if s.is_bezier_surface() {
        5
    } else if s.is_bspline_surface() {
        6
    } else if s.is_surface_of_revolution() {
        7
    } else if s.is_surface_of_linear_extrusion() {
        8
    } else if s.is_offset_surface() {
        9
    } else {
        10
    }
}

/// Midpoint of two points, used by the FaceFace unit tests.
#[cfg(test)]
pub(crate) fn mid(a: &GpPnt, b: &GpPnt) -> GpPnt {
    GpPnt::new(0.5 * (a.x() + b.x()), 0.5 * (a.y() + b.y()), 0.5 * (a.z() + b.z()))
}

/// A unit direction perpendicular to `z` (axis for a cone/torus frame).
fn perp_x_dir(z: &GpDir) -> GpDir {
    let base = if z.x().abs() < 0.9 {
        GpDir::new(1.0, 0.0, 0.0).expect("x")
    } else {
        GpDir::new(0.0, 1.0, 0.0).expect("y")
    };
    base.cross(z).unwrap_or(base)
}

/// The cone quadric of a surface: `IntSurf_Quadric::SetValue(const gp_Cone&)`
/// (`IntSurf_Quadric.cxx:141-149`) keeps the surface's own placement, apex and
/// semi-angle, so read it from the type accessor (`Adaptor3d_Surface::Cone()`).
pub(crate) fn gp_cone_from_surface(s: &dyn Surface) -> Option<GpCone> {
    s.gp_cone()
}

/// Recover a `GpCylinder` from a cylinder surface. Port of
/// `IntSurf_Quadric::SetValue(const gp_Cylinder&)` (`IntSurf_Quadric.cxx:123-131`):
/// the quadric keeps the surface's own `Position()`, including its X direction.
/// `IntAna_QuadQuadGeo` re-bases the section circle onto that same frame
/// (`IntPatch_ImpImpIntersection.cxx:3300` -> `AdjustToSeam`, `:3895-3903`), so
/// dropping the U origin here mis-parameterizes the section curve and shifts the
/// pave vertices that split the face.
pub(crate) fn gp_cylinder_from_surface(s: &dyn Surface) -> Option<GpCylinder> {
    s.gp_cylinder()
}

/// Recover a `GpSphere` from a sphere surface: `IntSurf_Quadric::SetValue(const
/// gp_Sphere&)` (`IntSurf_Quadric.cxx:155-163`) reads the surface's own center
/// and radius.
pub(crate) fn gp_sphere_from_surface(s: &dyn Surface) -> Option<GpSphere> {
    s.gp_sphere()
}

/// The torus quadric of a surface: `IntSurf_Quadric::SetValue(const gp_Torus&)`
/// (`IntSurf_Quadric.cxx:165-173`) keeps the surface's own placement and radii.
pub(crate) fn gp_torus_from_surface(s: &dyn Surface) -> Option<GpTorus> {
    s.gp_torus()
}

/// Plane coefficients `A·x + B·y + C·z + D = 0` with unit normal (OCCT form).
fn plane_coeffs(p: &GpPln) -> (f64, f64, f64, f64) {
    let n = GpVec::from_xyz(p.axis().direction().xyz()).normalized();
    let loc = p.location();
    let d = -(n.x() * loc.x() + n.y() * loc.y() + n.z() * loc.z());
    (n.x(), n.y(), n.z(), d)
}

/// A `GpCirc` in the plane through `center` with normal `normal` and `radius`.
fn circle_gp(center: GpPnt, normal: GpDir, radius: f64) -> Option<GpCirc> {
    let x_dir = perp_x_dir(&normal);
    let ax2 = GpAx2::new(center, normal, x_dir).ok()?;
    Some(GpCirc::new(ax2, radius))
}

/// Plane ∩ torus circles. Port of `IntAna_QuadQuadGeo::Perform(gp_Pln,
/// gp_Torus)` (IntAna_QuadQuadGeo.cxx): up to two circles when the torus axis
/// is parallel to the plane normal (perpendicular cut → radii `major ± dt`,
/// `dt = √(minor² − dist²)` from the center) or perpendicular to it (axis in
/// the plane through the center → two `minor` circles at `±major`). Returns
/// `None` for any other orientation — the general (non-planar) torus section,
/// which OCCT routes to the numeric walker.
pub(crate) fn plane_torus_circles(
    pln: &GpPln,
    center: GpPnt,
    ax: &GpVec,
    major: f64,
    minor: f64,
    tol: f64,
) -> Option<Vec<GpCirc>> {
    if minor >= major {
        return None; // degenerate torus → IntAna_NoGeometricSolution
    }
    let n = GpVec::from_xyz(pln.axis().direction().xyz()).normalized();
    let az = ax.normalized();
    let n_par = n.dot(&az);
    let (a, b, c, d) = plane_coeffs(pln);
    let dist = a * center.x() + b * center.y() + c * center.z() + d;

    if (n_par.abs() - 1.0).abs() <= 1e-12 {
        // Axis ∥ plane normal → perpendicular cut.
        let dr = dist.abs() - minor;
        if dr > 1e-13 {
            return None; // plane misses the tube → IntAna_Empty
        }
        let dist = if dr.abs() < 1e-13 {
            if dist < 0.0 { -minor } else { minor }
        } else {
            dist
        };
        let dt = (minor * minor - dist * dist).max(0.0).sqrt();
        let center_on_plane = center.translated_vec(&n.multiplied_scalar(-dist));
        let normal = GpDir::from_vec(&n).ok()?;
        let mut out = vec![circle_gp(center_on_plane, normal, major + dt)?];
        if dr < -1e-13 && dt > tol {
            out.push(circle_gp(center_on_plane, normal, (major - dt).max(0.0))?);
        }
        return Some(out);
    }

    if n_par.abs() > 1e-12 {
        return None; // oblique → IntAna_NoGeometricSolution (numeric)
    }
    // Axis ⊥ normal → plane must contain the torus axis through the center.
    if dist.abs() > 1e-14 {
        return None;
    }
    let dir = GpDir::from_vec(&az).ok()?;
    let normal = GpDir::from_vec(&n).ok()?;
    let e = dir.cross(&normal).ok()?;
    let c1 = center.translated_vec(&GpVec::from_xyz(e.xyz()).multiplied_scalar(major));
    let c2 = center.translated_vec(&GpVec::from_xyz(e.xyz()).multiplied_scalar(-major));
    Some(vec![
        circle_gp(c1, normal, minor)?,
        circle_gp(c2, normal, minor)?,
    ])
}

/// The finite range of a curve, or a default window for unbounded curves.
pub(crate) fn curve_range(curve: &dyn Curve) -> IntRange {
    let (a, b) = (curve.first_parameter(), curve.last_parameter());
    if a.is_finite() && b.is_finite() && b > a {
        IntRange::new_unchecked(a, b)
    } else {
        IntRange::new_unchecked(-DEFAULT_WINDOW, DEFAULT_WINDOW)
    }
}

/// FaceFace analytic `BuildPCurves` (`IntTools_FaceFace.cxx:1035-1060` /
/// `GeomInt_IntSS_1.cxx:1172-1303`): project with the face UV box
/// (`myHS->FirstU/LastV` = `IntTools_Context::UVBounds`).
///
/// `cxx:1187-1202`: the 2D curve is `GeomProjLib::Curve2d(theCurve, theFirst,
/// theLast, theSurface, theUmin, theUmax, theVmin, theVmax, Tol)` over exactly
/// that range and UV window. `ShapeConstruct_ProjectCurveOnSurface`
/// (`make_pcurve_full`) is a different OCCT class: it interpolates a
/// *fixed-count* uniform sample set, so its chord error grows with the range
/// (`h^4 |f''''|`) and it is not what this call site must use.
///
/// The branches after it live in
/// [`crate::geom_int::build_pcurves_box`]: the `Tol += Confusion`
/// retry with `S->Bounds` (`cxx:1200-1204`), the `Geom2d_BSplineCurve` knot
/// re-parametrization (`cxx:1206-1222`), the degree-1 segment for ranges too
/// short for `ProjLib_Function` (`cxx:1223-1282`) and the U-periodic window
/// shift (`cxx:1284-1303`).
pub(crate) fn pcurve_of_curve(
    curve: &Arc<dyn Curve>,
    range: IntRange,
    face: &Face,
) -> Option<Arc<dyn Curve2d>> {
    if !range.is_valid() {
        return None;
    }
    let surf = crate::brep_tool::BRepTool::face_surface_world(face)?;
    // `SurfaceAdaptor` UV = `UVBounds` (`IntTools_Context.cxx:1028-1039`).
    let (umin, umax, vmin, vmax) = crate::brep_tool::BRepTool::uv_bounds(face);
    let mut tol = occt_core::precision::CONFUSION;
    crate::geom_int::build_pcurves_box(
        range.first,
        range.last,
        umin,
        umax,
        vmin,
        vmax,
        &mut tol,
        surf.as_ref(),
        curve.as_ref(),
    )
}

/// `isTreatAnalityc` (`IntTools_FaceFace.cxx:249-324`).
///
/// Only a plane and a finite cylinder can return false, and only when the
/// section is an ellipse whose major radius is at least `100000` times the
/// minor. Every other pair stays on the analytic arm (`isGeomInt == true`).
/// `isTreatAnalityc` (`IntTools_FaceFace.cxx:249-324`).
///
/// Cylinder V window is `theBAS.FirstVParameter/LastVParameter`
/// (`cxx:277-278`, `:293-294`) = `myContext->SurfaceAdaptor` UV, exposed here
/// as `cyl_v_bounds` from `IntTools_Context::UVBounds`.
pub(crate) fn is_treat_analytic(
    sa: &dyn Surface,
    sb: &dyn Surface,
    _fa: &Face,
    _fb: &Face,
    tol: f64,
    cyl_v_bounds: (f64, f64),
) -> bool {
    use occt_core::precision::Precision;
    use occt_geom::intana::{quadric_quadric_plane_cylinder, QuadricIntersection};

    use crate::brep_surface::classify_surface;
    use crate::intpatch::plane_from_surface;

    let ka = classify_surface(sa);
    let kb = classify_surface(sb);
    let (plane, cyl) = if ka == SurfaceKind::Plane && kb == SurfaceKind::Cylinder {
        (sa, sb)
    } else if kb == SurfaceKind::Plane && ka == SurfaceKind::Cylinder {
        (sb, sa)
    } else {
        return true;
    };
    let (Some(pl), Some(cy)) = (plane_from_surface(plane), gp_cylinder_from_surface(cyl)) else {
        return true;
    };
    let (v_min, v_max) = cyl_v_bounds;
    if Precision::is_negative_infinite(v_min) || Precision::is_positive_infinite(v_max) {
        return true;
    }
    let high = v_max - v_min;
    match quadric_quadric_plane_cylinder(&pl, &cy, 1.0e-8, tol, high) {
        QuadricIntersection::Ellipse(el) => el.major_radius() < 100_000.0 * el.minor_radius(),
        QuadricIntersection::NotDone => false,
        _ => true,
    }
}
