//! Analytic FaceFace pair intersections (IntAna / intpatch closed forms).
//!
//! These arms answer `IntAna_QuadQuadGeo` directly, i.e. over the **full
//! parameter period**, and carry no vertex. They are reachable only for faces
//! with no boundary edge at all (`intersect_surfaces`): a face that *has* a
//! wire goes to `general()` and hence to `IntPatch_Intersection::Perform`,
//! whose Geom-Geom arm is `IntPatch_ImpImpIntersection`
//! (`IntPatch_Intersection.cxx:1778-1801`). That class **is** ported
//! (`intpatch_impimp*.rs`, `intpatch_impimp_cycy*.rs`, `intpatch_impimp_put.rs`)
//! and is the only arm that can put the restriction vertices
//! `GeomInt_LineConstructor` needs on a bounded line
//! (`IntPatch_ImpImpIntersection.cxx:2785-2856`).
//!
//! Plane/plane is not here at all: `IntTools_FaceFace::Perform`
//! (`IntTools_FaceFace.cxx:396-438`) resolves that pair analytically in
//! `PerformPlanes` before any intersector runs, which the port does in
//! `int_face_face_make_curve::perform_planes`.
use std::sync::Arc;

use occt_geom::intana::{
    quadric_quadric_cone_cone, quadric_quadric_cylinder_cone, quadric_quadric_cylinder_cylinder,
    quadric_quadric_sphere_cone, quadric_quadric_plane_cone, quadric_quadric_cylinder_sphere,
    QuadricIntersection,
};
use occt_geom::{
    Curve, GeomCircle, GeomEllipse, GeomHyperbola, GeomLine, GeomParabola, Surface,
};

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::intpatch;
use crate::inttools_data::CurveKind;
use crate::shape::Face;

use super::{
    gp_cone_from_surface, curve_range, gp_cylinder_from_surface, plane_torus_circles,
    gp_sphere_from_surface, gp_torus_from_surface, FaceFace, FaceFaceCurve,
};

impl FaceFace {
    /// Plane ∩ sphere — an exact circle (or no curve when the plane misses the
    /// sphere), falling back to the tracer when the closed form is empty.
    pub(crate) fn plane_sphere(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        let is_plane_a = classify_surface(sa) == SurfaceKind::Plane;
        let (pln, sphere) = if is_plane_a {
            (
                intpatch::plane_from_surface(sa).ok_or("FaceFace: plane extraction")?,
                gp_sphere_from_surface(sb).ok_or("FaceFace: sphere extraction")?,
            )
        } else {
            (
                intpatch::plane_from_surface(sb).ok_or("FaceFace: plane extraction")?,
                gp_sphere_from_surface(sa).ok_or("FaceFace: sphere extraction")?,
            )
        };
        let mut out = Vec::new();
        // T-28 step 4: the closed form comes from `intana`
        // (`IntAna_QuadQuadGeo::Perform(gp_Pln, gp_Sphere)`); `intpatch` no
        // longer carries its own copy.
        let qi = occt_geom::intana::quadric_quadric_plane_sphere(&pln, &sphere);
        out.extend(self.conics_to_curves(
            qi,
            fa,
            fb,
        ));
        if out.is_empty() {
            out = self.general(sa, sb, fa, fb, tol)?;
        }
        Ok(out)
    }

    /// Sphere ∩ sphere — an exact circle (or no curve when disjoint/nested),
    /// falling back to the tracer when the closed form is empty.
    pub(crate) fn sphere_sphere(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        let s1 = gp_sphere_from_surface(sa).ok_or("FaceFace: sphere extraction (a)")?;
        let s2 = gp_sphere_from_surface(sb).ok_or("FaceFace: sphere extraction (b)")?;
        let mut out = Vec::new();
        // T-28 step 4: `IntAna_QuadQuadGeo::Perform(gp_Sphere, gp_Sphere)`; the
        // 1e-7 linear tolerance is the same one `brep_face_intersect.rs:189`
        // passes to intana for this pair.
        out.extend(self.conics_to_curves(
            occt_geom::intana::quadric_quadric_sphere_sphere(&s1, &s2, 1e-7),
            fa,
            fb,
        ));
        if out.is_empty() {
            out = self.general(sa, sb, fa, fb, tol)?;
        }
        Ok(out)
    }

    /// Plane ∩ cylinder — an exact circle / generatrix line / ellipse, falling
    /// back to the tracer when the closed form is empty.
    pub(crate) fn plane_cylinder(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        let is_plane_a = classify_surface(sa) == SurfaceKind::Plane;
        let (pln, cyl) = if is_plane_a {
            (
                intpatch::plane_from_surface(sa).ok_or("FaceFace: plane extraction")?,
                sb,
            )
        } else {
            (
                intpatch::plane_from_surface(sb).ok_or("FaceFace: plane extraction")?,
                sa,
            )
        };
        let cylinder = gp_cylinder_from_surface(cyl).ok_or("FaceFace: cylinder extraction")?;
        let mut out = Vec::new();
        // T-28 step 4: `IntAna_QuadQuadGeo::Perform(gp_Pln, gp_Cylinder)`; the
        // angular/linear tolerances follow the migrated `plane_cone` arm below.
        out.extend(self.conics_to_curves(
            // `H` is the cxx default 0 here (`IntAna_QuadQuadGeo.hxx:94`): this
            // fast path has no `IntPCy` caller holding the face height.
            occt_geom::intana::quadric_quadric_plane_cylinder(&pln, &cylinder, 1e-12, 1e-7, 0.0),
            fa,
            fb,
        ));
        if out.is_empty() {
            out = self.general(sa, sb, fa, fb, tol)?;
        }
        Ok(out)
    }

    /// Plane ∩ cone — the exact conic section (circle / ellipse / parabola /
    /// hyperbola / two generatrix lines) via `IntAna_QuadQuadGeo::Perform
    /// (gp_Pln, gp_Cone)` (intana::quadric_quadric_plane_cone), falling back to
    /// the tracer when the closed form yields nothing (tangent apex point,
    /// degenerate or disjoint).
    pub(crate) fn plane_cone(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        let is_plane_a = classify_surface(sa) == SurfaceKind::Plane;
        let (pln, cone) = if is_plane_a {
            (
                intpatch::plane_from_surface(sa).ok_or("FaceFace: plane extraction")?,
                gp_cone_from_surface(sb).ok_or("FaceFace: cone extraction")?,
            )
        } else {
            (
                intpatch::plane_from_surface(sb).ok_or("FaceFace: plane extraction")?,
                gp_cone_from_surface(sa).ok_or("FaceFace: cone extraction")?,
            )
        };
        let qi = quadric_quadric_plane_cone(&pln, &cone, 1e-12, 1e-7);
        let out = self.conics_to_curves(qi, fa, fb);
        if out.is_empty() {
            self.general(sa, sb, fa, fb, tol)
        } else {
            Ok(out)
        }
    }

    /// Plane ∩ torus — the exact circles of `IntAna_QuadQuadGeo::Perform
    /// (gp_Pln, gp_Torus)` (up to two: a perpendicular cut at `major ± dt`, or
    /// the two `minor` circles when the axis lies in the plane), falling back
    /// to the tracer for an oblique section.
    pub(crate) fn plane_torus(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        let is_plane_a = classify_surface(sa) == SurfaceKind::Plane;
        let (pln, tor) = if is_plane_a {
            (
                intpatch::plane_from_surface(sa).ok_or("FaceFace: plane extraction")?,
                gp_torus_from_surface(sb).ok_or("FaceFace: torus extraction")?,
            )
        } else {
            (
                intpatch::plane_from_surface(sb).ok_or("FaceFace: plane extraction")?,
                gp_torus_from_surface(sa).ok_or("FaceFace: torus extraction")?,
            )
        };
        // `IntAna_QuadQuadGeo::Perform(gp_Pln, gp_Torus)` reads the torus's own
        // placement: center, unit axis, major and minor radius.
        let center = tor.location();
        let ax = occt_core::gp::GpVec::from_xyz(tor.pos.direction().xyz());
        let (major, minor) = (tor.major_radius, tor.minor_radius);
        let mut out = Vec::new();
        if let Some(circs) = plane_torus_circles(&pln, center, &ax, major, minor, tol) {
            for c in circs {
                out.push(self.conic_curve(Arc::new(GeomCircle::new(c)), CurveKind::Circle, fa, fb));
            }
        }
        if out.is_empty() {
            self.general(sa, sb, fa, fb, tol)
        } else {
            Ok(out)
        }
    }

    /// Cylinder ∩ cylinder — generatrix lines / `Same` / two ellipses /
    /// tangent via `IntAna_QuadQuadGeo::Perform(gp_Cylinder, gp_Cylinder)`,
    /// falling back to the tracer when there is no analytic closed form.
    pub(crate) fn cylinder_cylinder(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        let c1 = gp_cylinder_from_surface(sa).ok_or("FaceFace: cylinder extraction (a)")?;
        let c2 = gp_cylinder_from_surface(sb).ok_or("FaceFace: cylinder extraction (b)")?;
        let qi = quadric_quadric_cylinder_cylinder(&c1, &c2, tol);
        let out = self.conics_to_curves(qi, fa, fb);
        if out.is_empty() {
            self.general(sa, sb, fa, fb, tol)
        } else {
            Ok(out)
        }
    }

    /// Cylinder ∩ sphere — one or two circles when the sphere center lies on
    /// the cylinder axis (via `Perform(gp_Cylinder, gp_Sphere)`), else tracer.
    pub(crate) fn cylinder_sphere(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        // Sorted order: face1 (sa) is the sphere, face2 (sb) the cylinder.
        let sph = gp_sphere_from_surface(sa).ok_or("FaceFace: sphere extraction")?;
        let cyl = gp_cylinder_from_surface(sb).ok_or("FaceFace: cylinder extraction")?;
        let qi = quadric_quadric_cylinder_sphere(&cyl, &sph, tol);
        let out = self.conics_to_curves(qi, fa, fb);
        if out.is_empty() {
            self.general(sa, sb, fa, fb, tol)
        } else {
            Ok(out)
        }
    }

    /// Sphere ∩ cone — one or two circles when the sphere center lies on the
    /// cone axis (via `Perform(gp_Sphere, gp_Cone)`), else tracer.
    pub(crate) fn sphere_cone(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        // Sorted order: face1 (sa) is the sphere, face2 (sb) the cone.
        let sph = gp_sphere_from_surface(sa).ok_or("FaceFace: sphere extraction")?;
        let cone = gp_cone_from_surface(sb).ok_or("FaceFace: cone extraction")?;
        let qi = quadric_quadric_sphere_cone(&sph, &cone, tol);
        let out = self.conics_to_curves(qi, fa, fb);
        if out.is_empty() {
            self.general(sa, sb, fa, fb, tol)
        } else {
            Ok(out)
        }
    }

    /// Cone ∩ cylinder — two circles for coincident axes (via `Perform
    /// (gp_Cylinder, gp_Cone)`), else tracer.
    pub(crate) fn cylinder_cone(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        // Sorted order: face1 (sa) is the cone, face2 (sb) the cylinder.
        let cone = gp_cone_from_surface(sa).ok_or("FaceFace: cone extraction")?;
        let cyl = gp_cylinder_from_surface(sb).ok_or("FaceFace: cylinder extraction")?;
        let qi = quadric_quadric_cylinder_cone(&cyl, &cone, tol);
        let out = self.conics_to_curves(qi, fa, fb);
        if out.is_empty() {
            self.general(sa, sb, fa, fb, tol)
        } else {
            Ok(out)
        }
    }

    /// Cone ∩ cone — coincident-axis circles, parallel equal-angle conic, or
    /// shared-apex generatrices (via `Perform(gp_Cone, gp_Cone)`), else tracer.
    pub(crate) fn cone_cone(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        let c1 = gp_cone_from_surface(sa).ok_or("FaceFace: cone extraction (a)")?;
        let c2 = gp_cone_from_surface(sb).ok_or("FaceFace: cone extraction (b)")?;
        let qi = quadric_quadric_cone_cone(&c1, &c2, tol);
        let out = self.conics_to_curves(qi, fa, fb);
        if out.is_empty() {
            self.general(sa, sb, fa, fb, tol)
        } else {
            Ok(out)
        }
    }

    /// Wrap an `intana` conic (analytic section) into a `FaceFaceCurve`.
    pub(crate) fn conic_curve(
        &self,
        curve: Arc<dyn Curve>,
        kind: CurveKind,
        fa: &Face,
        fb: &Face,
    ) -> FaceFaceCurve {
        let range = curve_range(curve.as_ref());
        self.finish_curve(curve, kind, range, fa, fb)
    }

    /// Convert a `QuadricIntersection` (exact conic section) into section
    /// curves. A tangent `Point`, `Same` and `None` produce no curve — the
    /// caller falls back to the tracer.
    pub(crate) fn conics_to_curves(&self, qi: QuadricIntersection, fa: &Face, fb: &Face) -> Vec<FaceFaceCurve> {
        use QuadricIntersection::*;
        match qi {
            Line(l) => vec![self.conic_curve(Arc::new(GeomLine::new(l)), CurveKind::Line, fa, fb)],
            TwoLines(l1, l2) => vec![
                self.conic_curve(Arc::new(GeomLine::new(l1)), CurveKind::Line, fa, fb),
                self.conic_curve(Arc::new(GeomLine::new(l2)), CurveKind::Line, fa, fb),
            ],
            Circle(c) | PointAndCircle(_, c) => {
                vec![self.conic_curve(Arc::new(GeomCircle::new(c)), CurveKind::Circle, fa, fb)]
            }
            TwoCircles(c1, c2) => vec![
                self.conic_curve(Arc::new(GeomCircle::new(c1)), CurveKind::Circle, fa, fb),
                self.conic_curve(Arc::new(GeomCircle::new(c2)), CurveKind::Circle, fa, fb),
            ],
            Ellipse(e) => vec![self.conic_curve(Arc::new(GeomEllipse::new(e)), CurveKind::Ellipse, fa, fb)],
            TwoEllipses(e1, e2) => vec![
                self.conic_curve(Arc::new(GeomEllipse::new(e1)), CurveKind::Ellipse, fa, fb),
                self.conic_curve(Arc::new(GeomEllipse::new(e2)), CurveKind::Ellipse, fa, fb),
            ],
            Parabola(p) => vec![self.conic_curve(Arc::new(GeomParabola::new(p)), CurveKind::Parabola, fa, fb)],
            Hyperbola(h) => vec![self.conic_curve(Arc::new(GeomHyperbola::new(h)), CurveKind::Hyperbola, fa, fb)],
            TwoHyperbolas(h1, h2) => vec![
                self.conic_curve(Arc::new(GeomHyperbola::new(h1)), CurveKind::Hyperbola, fa, fb),
                self.conic_curve(Arc::new(GeomHyperbola::new(h2)), CurveKind::Hyperbola, fa, fb),
            ],
            Point(_) | Same | None | NotDone => Vec::new(),
        }
    }
}
