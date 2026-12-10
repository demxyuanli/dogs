//! Face–face surface intersection — thin orchestrator over `crate::intpatch`.
//!
//! Ports the orchestration of `IntTools_FaceFace` (TKBO) without the IntPatch
//! walker and `GeomInt_WLApprox`: the two faces' underlying surfaces are
//! classified and the *only* intersector is
//! `IntPatch_Intersection::Perform` (`IntTools_FaceFace.cxx:522-529`), i.e.
//! `crate::intpatch::PatchIntersection`. Two planes are the one exception —
//! `IntTools_FaceFace.cxx:396-438` resolves that pair analytically in
//! `PerformPlanes` and returns before any intersector runs.
//!
//! The output mirrors `IntTools_Curve`: a 3D curve plus the per-face 2D
//! pcurves (`pcurve_full::make_pcurve_full`) over a valid parameter range.

use std::cmp::Ordering;
use std::sync::Arc;

use occt_core::gp::GpPnt;
use occt_core::precision::CONFUSION;
use occt_geom::{Curve, Surface};
use occt_geom2d::curve::Curve2d;

use crate::abs::ShapeType;
use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::brep_tool::BRepTool;
use crate::int_tools_full::IntToolsContext;
use crate::intpatch;
use crate::inttools_data::{CurveKind, IntRange, PntOn2Faces};
use crate::pcurve_full::classify_surface_kind;
use crate::shape::Face;

/// Default intersection tolerance used when the caller does not call
/// [`FaceFace::set_tolerance`].
const DEFAULT_TOL: f64 = 1e-6;

// ---------------------------------------------------------------------------
// Data classes
// ---------------------------------------------------------------------------

/// One face/face intersection curve (mirrors `IntTools_Curve`).
///
/// Carries the 3D intersection curve, the parameter range over which it is
/// valid on both faces, and (when computable) the pcurve of the 3D curve on
/// each face — the same payload `IntTools_Curve::SetCurves` stores.
#[derive(Clone)]
pub struct FaceFaceCurve {
    /// The analytic family of the 3D curve.
    pub kind: CurveKind,
    /// The 3D intersection curve.
    pub curve: Arc<dyn Curve>,
    /// Parameter range `[first, last]` over which the curve is valid.
    pub range: IntRange,
    /// Index of the first face (0 — the sorted `FaceFace::face1`).
    pub face1_idx: usize,
    /// Index of the second face (1 — the sorted `FaceFace::face2`).
    pub face2_idx: usize,
    /// Pcurve of the 3D curve on face1 (if computable).
    pub pcurve1: Option<Arc<dyn Curve2d>>,
    /// Pcurve of the 3D curve on face2 (if computable).
    pub pcurve2: Option<Arc<dyn Curve2d>>,
    /// 3D tolerance reached (`IntTools_Curve::Tolerance`).
    pub tolerance: f64,
    /// Tangential tolerance (`IntTools_Curve::TangentialTolerance`).
    pub tangential_tolerance: f64,
}

impl std::fmt::Debug for FaceFaceCurve {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let mut d = f.debug_struct("FaceFaceCurve");
        d.field("kind", &self.kind).field("range", &self.range);
        d.field("face1_idx", &self.face1_idx).field("face2_idx", &self.face2_idx);
        // Sample a few points so the debug output stays human-readable.
        let (a, b) = (self.range.first, self.range.last);
        let pts: Vec<GpPnt> = (0..3)
            .map(|i| self.curve.d0(a + (b - a) * i as f64 / 2.0))
            .collect();
        d.field("points", &pts)
            .field("has_pcurve1", &self.pcurve1.is_some())
            .field("has_pcurve2", &self.pcurve2.is_some())
            .field("tolerance", &self.tolerance)
            .field("tangential_tolerance", &self.tangential_tolerance)
            .finish()
    }
}

/// The sequence of intersection curves of two faces (`IntTools_FaceFace::Lines`)
/// plus isolated points (`IntTools_FaceFace::Points`).
#[derive(Debug, Clone, Default)]
pub struct FaceFaceResult {
    curves: Vec<FaceFaceCurve>,
    points: Vec<PntOn2Faces>,
}

impl FaceFaceResult {
    /// Empty result.
    pub fn new() -> Self {
        Self {
            curves: Vec::new(),
            points: Vec::new(),
        }
    }

    /// Number of intersection curves.
    pub fn nb_curves(&self) -> usize {
        self.curves.len()
    }

    /// Number of isolated intersection points (`Points().Length()`).
    pub fn nb_points(&self) -> usize {
        self.points.len()
    }

    /// Whether no intersection curves were found.
    pub fn is_empty(&self) -> bool {
        self.curves.is_empty() && self.points.is_empty()
    }

    /// The `i`-th intersection curve (panics when `i >= nb_curves`).
    pub fn curve(&self, i: usize) -> &FaceFaceCurve {
        &self.curves[i]
    }

    /// The full slice of intersection curves.
    pub fn curves(&self) -> &[FaceFaceCurve] {
        &self.curves
    }

    /// Isolated intersection points (`IntTools_FaceFace::Points`).
    pub fn points(&self) -> &[PntOn2Faces] {
        &self.points
    }
}

/// `IntTools_FaceFace` context type — shared `IntTools_Context` caches.
pub type FaceFaceContext = IntToolsContext;

#[path = "int_face_face_helpers.rs"]
mod helpers;
pub(crate) use helpers::{gp_cone_from_surface, curve_range, gp_cylinder_from_surface, pcurve_of_curve, plane_torus_circles, same_curve, gp_sphere_from_surface, gp_torus_from_surface, surface_sort_index};
#[cfg(test)]
pub(crate) use helpers::mid;

#[path = "int_face_face_analytic.rs"]
mod analytic;
#[path = "int_face_face_bounds.rs"]
pub(crate) mod bounds;
#[path = "int_face_face_make_curve/mod.rs"]
mod make_curve;
#[path = "int_face_face_make_lin.rs"]
mod make_lin;
#[path = "int_face_face_plane_wline.rs"]
mod plane_wline;

// ---------------------------------------------------------------------------
// FaceFace
// ---------------------------------------------------------------------------

/// Intersects the underlying surfaces of two faces.
///
/// Mirrors `IntTools_FaceFace`: `SetParameters` stores the 3D/2D approximation
/// flags (defaults all-on, `1e-7`) for MakeCurve / WLine consumers;
/// `Perform` classifies the surfaces, dispatches to the analytic
/// `intpatch` closed forms when possible and the sampling tracer otherwise,
/// and stores the resulting curves in a [`FaceFaceResult`].
pub struct FaceFace {
    face1: Option<Face>,
    face2: Option<Face>,
    tol: f64,
    fuzzy_value: f64,
    approx: bool,
    approx1: bool,
    approx2: bool,
    tol_approx: f64,
    done: bool,
    tangent_faces: bool,
    result: FaceFaceResult,
    list_of_pnts: Vec<(f64, f64, f64, f64)>,
    /// `IntTools_FaceFace::myContext` (`IntTools_FaceFace.hxx`).
    context: Option<IntToolsContext>,
}

impl FaceFace {
    /// Empty constructor.
    pub fn new() -> Self {
        Self {
            face1: None,
            face2: None,
            tol: DEFAULT_TOL,
            fuzzy_value: CONFUSION,
            approx: true,
            approx1: true,
            approx2: true,
            tol_approx: 1.0e-7,
            done: false,
            tangent_faces: false,
            result: FaceFaceResult::new(),
            list_of_pnts: Vec::new(),
            context: None,
        }
    }

    /// Sets the first face.
    pub fn set_face1(&mut self, face: Face) {
        self.face1 = Some(face);
    }

    /// Sets the second face.
    pub fn set_face2(&mut self, face: Face) {
        self.face2 = Some(face);
    }

    /// Sets the intersection tolerance.
    pub fn set_tolerance(&mut self, tol: f64) {
        self.tol = tol;
    }

    /// `IntTools_FaceFace::SetParameters`.
    pub fn set_parameters(
        &mut self,
        to_approx_c3d: bool,
        to_approx_c2d_on_s1: bool,
        to_approx_c2d_on_s2: bool,
        approximation_tolerance: f64,
    ) {
        self.approx = to_approx_c3d;
        self.approx1 = to_approx_c2d_on_s1;
        self.approx2 = to_approx_c2d_on_s2;
        self.tol_approx = approximation_tolerance;
    }

    /// `IntTools_FaceFace::SetFuzzyValue`.
    pub fn set_fuzzy_value(&mut self, fuzz: f64) {
        self.fuzzy_value = fuzz.max(CONFUSION);
    }

    /// Approximation flags stored by [`Self::set_parameters`].
    pub fn parameters(&self) -> (bool, bool, bool, f64) {
        (self.approx, self.approx1, self.approx2, self.tol_approx)
    }

    /// `IntTools_FaceFace::FuzzyValue`.
    pub fn fuzzy_value(&self) -> f64 {
        self.fuzzy_value
    }

    /// `IntTools_FaceFace::SetList` — EF vertices used as IntPatch start points.
    pub fn set_list(&mut self, list: Vec<(f64, f64, f64, f64)>) {
        self.list_of_pnts = list;
    }

    /// `IntTools_FaceFace::SetContext` — shared ProjPS / UVBounds caches.
    pub fn set_context(&mut self, ctx: FaceFaceContext) {
        self.context = Some(ctx);
    }

    /// `IntTools_FaceFace::Context`.
    pub fn context(&self) -> Option<&IntToolsContext> {
        self.context.as_ref()
    }

    /// Ensure `myContext` is non-null (`IntTools_FaceFace.cxx:345-348`).
    fn ensure_context(&mut self) {
        if self.context.is_none() {
            self.context = Some(IntToolsContext::new());
        }
    }

    /// Intersects the underlying surfaces of the two faces.
    ///
    /// The surfaces are ordered internally so the "higher" analytic type becomes
    /// `Face1` (`IntTools_FaceFace.cxx:351-357`, `SortTypes`), and the
    /// intersectors express their pcurves in *that* order. OCCT swaps the
    /// pcurves back when `bReverse` is set — `cxx:420-436` for the plane/plane
    /// early return, `cxx:550-563` for the general path (the intersection points
    /// are re-bound the same way, `cxx:595-604`) — so on output
    /// `pcurve1` is the pcurve on the face passed as `face1` and `pcurve2` the
    /// one on `face2`, in the *caller's* order. That is the order
    /// `BOPAlgo_PaveFiller::MakeBlocks` consumes them in: it binds
    /// `aIC.FirstCurve2d()` to `myDS->Shape(nF1)` and `SecondCurve2d()` to
    /// `Shape(nF2)` (`BOPAlgo_PaveFiller_6.cxx:747-748`, `:914`).
    /// Output curves are sorted by curve parameter and deduplicated.
    pub fn perform(&mut self) -> Result<(), String> {
        self.done = false;
        self.result = FaceFaceResult::new();
        // `cxx:345-348`: allocate IntTools_Context when the caller left it null.
        self.ensure_context();
        let fa = self.face1.clone().ok_or("FaceFace::perform: face1 not set")?;
        let fb = self.face2.clone().ok_or("FaceFace::perform: face2 not set")?;
        let sa = BRepTool::face_surface_world(&fa)
            .ok_or("FaceFace::perform: face1 has no surface")?;
        let sb = BRepTool::face_surface_world(&fb)
            .ok_or("FaceFace::perform: face2 has no surface")?;
        let ka = classify_surface_kind(sa.as_ref());
        let kb = classify_surface_kind(sb.as_ref());

        // OCCT orders the faces so the higher analytic type becomes Face1.
        let reverse = surface_sort_index(sa.as_ref()) < surface_sort_index(sb.as_ref());
        let (fa, fb, sa, sb, ka, kb) = if reverse {
            let tmp = self.approx1;
            self.approx1 = self.approx2;
            self.approx2 = tmp;
            // `cxx:359-370`: start points swap UV with the faces.
            for p in &mut self.list_of_pnts {
                let (u1, v1, u2, v2) = *p;
                *p = (u2, v2, u1, v1);
            }
            (fb, fa, sb, sa, kb, ka)
        } else {
            (fa, fb, sa, sb, ka, kb)
        };

        // `IntTools_FaceFace.cxx:380-384`: the face tolerances used by the
        // intersector carry half of the fuzzy value, and `myTol` is their sum.
        let fuzz = self.fuzzy_value / 2.0;
        let tol_fa = BRepTool::face_tolerance(&fa) + fuzz;
        let tol_fb = BRepTool::face_tolerance(&fb) + fuzz;
        let tol = tol_fa + tol_fb;
        // `myTol` is what the rest of `Perform` reads (`cxx:386-489`, `:522`).
        self.tol = tol;

        self.tangent_faces = false;

        // `IntTools_FaceFace.cxx:396-438`: two planes are resolved by
        // `PerformPlanes` and the method returns right there -- they never reach
        // `IntPatch_Intersection`. Going through it instead yields the
        // vertex-free unbounded `gp_Lin` of `IntPP`
        // (`IntPatch_ImpImpIntersection.cxx:3106-3150`), which
        // `GeomInt_LineConstructor` declines to trim and `ComputeTolReached3d`
        // then evaluates over `[-Inf, +Inf]`.
        if ka == SurfaceKind::Plane && kb == SurfaceKind::Plane {
            // `cxx:399-403`: `myContext->UVBounds` then `myHS1/2->Load`.
            let ctx = self.context.as_ref().expect("ensure_context");
            let (u1min, u1max, v1min, v1max) = ctx.uv_bounds(&fa);
            let sa_b: Arc<dyn Surface> = Arc::new(bounds::BoundedSurface::new(
                sa.clone(),
                u1min,
                u1max,
                v1min,
                v1max,
            ));
            let (u2min, u2max, v2min, v2max) = ctx.uv_bounds(&fb);
            let sb_b: Arc<dyn Surface> = Arc::new(bounds::BoundedSurface::new(
                sb.clone(),
                u2min,
                u2max,
                v2min,
                v2max,
            ));
            // `cxx:406`: `TolAng = 1.e-8`.
            let (tangent, curves) = make_curve::perform_planes(
                sa_b.as_ref(),
                sb_b.as_ref(),
                tol_fa,
                tol_fb,
                1.0e-8,
                tol,
                self.approx1,
                self.approx2,
            );
            self.tangent_faces = tangent;
            self.result.curves = curves;
            if reverse {
                for c in &mut self.result.curves {
                    std::mem::swap(&mut c.pcurve1, &mut c.pcurve2);
                }
            }
            self.done = true;
            return Ok(());
        }

        // `IntTools_FaceFace.cxx:491-501`: on two non-decomposed analytic
        // surfaces a torus operand discards the start points handed in by
        // `SetList`. `GeomAbs_BSplineSurface` / `GeomAbs_BezierSurface` /
        // `GeomAbs_OtherSurface` all classify as `SurfaceKind::Other`.
        if ka != SurfaceKind::Other
            && kb != SurfaceKind::Other
            && (ka == SurfaceKind::Torus || kb == SurfaceKind::Torus)
        {
            self.list_of_pnts.clear();
        }

        let curves =
            self.intersect_surfaces(ka, kb, sa.as_ref(), sb.as_ref(), &fa, &fb, tol)?;

        // `IntTools_FaceFace.cxx:536-540`: `myTangentFaces` comes only from
        // `myIntersector.TangentFaces()`. When true, OCCT returns before
        // `MakeCurve` / `ComputeTolReached3d`. A prior port branch that set
        // `tangent_faces` from `myListOfPnts` (EF start UV) whenever
        // `S1(u1,v1)` and `S2(u2,v2)` were within `tol` had no cxx counterpart
        // and falsely marked Steinmetz cylinder/cylinder pairs as tangent
        // (bcommon_simple/I9), skipping `ComputeTolReached3d` so FF curves
        // kept `tol=0` → InvalidCurveOnSurface / SameParameter.
        if self.tangent_faces {
            self.result.curves.clear();
            self.result.points.clear();
            self.done = true;
            return Ok(());
        }

        // `IntTools_FaceFace.cxx:542-548`: `MakeCurve` binds both pcurves in the
        // *sorted* face order, and `ComputeTolReached3d` consumes them in that
        // same order, i.e. before the `bReverse` swap at `:550-563` undoes the
        // sort for the output. Running it after the swap pairs each pcurve with
        // the opposite surface. Points harvested in `general` stay on
        // `result.points`.
        self.result.curves = curves;
        self.compute_tol_reached_3d(&fa, &fb, tol_fa, tol_fb);

        // `IntTools_FaceFace.cxx:550-563` / `:596-604`: undo the sort for the
        // pcurves and isolated points, so they come out bound to the caller's
        // Face1/Face2.
        if reverse {
            for c in &mut self.result.curves {
                std::mem::swap(&mut c.pcurve1, &mut c.pcurve2);
            }
            for p in &mut self.result.points {
                std::mem::swap(&mut p.pnt1, &mut p.pnt2);
                std::mem::swap(&mut p.uv1, &mut p.uv2);
                std::mem::swap(&mut p.face1_index, &mut p.face2_index);
            }
        }

        // Output sorted by curve parameter, then deduplicated.
        self.result
            .curves
            .sort_by(|x, y| x.range.first.partial_cmp(&y.range.first).unwrap_or(Ordering::Equal));
        self.result.curves.dedup_by(|a, b| same_curve(a, b));

        self.done = true;
        Ok(())
    }

    /// Whether the intersection was computed successfully.
    pub fn is_done(&self) -> bool {
        self.done
    }

    /// The intersection curves (empty when not done or no intersection).
    pub fn result(&self) -> FaceFaceResult {
        self.result.clone()
    }

    /// The sorted first face.
    pub fn face1(&self) -> Option<&Face> {
        self.face1.as_ref()
    }

    /// The sorted second face.
    pub fn face2(&self) -> Option<&Face> {
        self.face2.as_ref()
    }

    /// Whether the faces are tangent (coincident over a region).
    pub fn tangent_faces(&self) -> bool {
        self.tangent_faces
    }

    // ------------------------------------------------------------------
    // Internal dispatch
    // ------------------------------------------------------------------

    fn intersect_surfaces(
        &mut self,
        kind_a: SurfaceKind,
        kind_b: SurfaceKind,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        // `IntTools_FaceFace::Perform` has a single intersector,
        // `IntPatch_Intersection::Perform` (`cxx:522-529`), whose Geom-Geom arm
        // is `IntPatch_ImpImpIntersection` (`cxx:1304-1322`, `:1778-1801`).
        // That class **is** ported (`intpatch_impimp*.rs`, 12 files), and
        // `general()` reaches it through `intpatch::PatchIntersection`. The
        // quadric arms below are exact closed forms for the same pairs; they are
        // kept because the intersector result for an *unbounded* face cannot be
        // consumed (`int_face_face/tests.rs::cylinder_cylinder_two_lines`):
        // `GeomInt_LineConstructor` (cxx:57-108) leaves an unbounded
        // `IntPatch_Lin` untrimmed (`GeomInt_LineTool::FirstParameter` is
        // `-Precision::Infinite()` when the line has no vertices), `MakeLines`
        // (GeomInt_IntSS_1.cxx:399-434) then appends the untrimmed `Geom_Line`,
        // and `ComputeTolReached3d` (IntTools_FaceFace.cxx:672) calls
        // `FindMaxDistance` (cxx:2937-2967) with `aFirst = -inf, aLast = +inf`,
        // whose `while (|aX1-aX2| > eps)` never terminates on an infinite
        // interval. Plane/plane is not in the list at all: `cxx:396-438`
        // resolves it in `PerformPlanes` before any intersector runs (see
        // `perform`).
        // `IntTools_FaceFace` never takes a closed form on its own: every line
        // the intersector returns is trimmed by `GeomInt_LineConstructor`
        // (`IntTools_FaceFace.cxx:755-757`), and the vertices that trim needs
        // are the ones `IntPatch_TheSOnBounds` puts on the line where it
        // crosses the face wires
        // (`IntPatch_ImpImpIntersection.cxx:2785-2856`, `PutPointsOnLine`
        // `:2909-2912`). The arms below answer `IntAna_QuadQuadGeo` straight
        // from `curve_range`, i.e. the **full period**, and carry no vertex, so
        // a face that *has* boundary edges is sent to the intersector instead:
        // that is the only path that can produce the split the trim consumes.
        // A face with no edge at all has nothing to trim against -- OCCT's
        // `Adaptor3d_TopolTool(face)` enumerates the wires and yields no
        // restriction (`Adaptor3d_TopolTool.cxx:26-45`, `:211-226`) -- so the
        // closed forms stay reachable for those port-only inputs.
        if face_has_boundary(fa) && face_has_boundary(fb) {
            return self.general(sa, sb, fa, fb, tol);
        }
        match (kind_a, kind_b) {
            // Unbounded faces only (boundary gate above): `IntAna_QuadQuadGeo`
            // closed forms without `GeomInt_LineConstructor`. Bounded pairs
            // already took `general()` so ImpImp / LineConstructor can trim.
            (SurfaceKind::Sphere, SurfaceKind::Sphere) => {
                self.sphere_sphere(sa, sb, fa, fb, tol)
            }
            (SurfaceKind::Plane, SurfaceKind::Sphere)
            | (SurfaceKind::Sphere, SurfaceKind::Plane) => {
                self.plane_sphere(sa, sb, fa, fb, tol)
            }
            (SurfaceKind::Plane, SurfaceKind::Cylinder)
            | (SurfaceKind::Cylinder, SurfaceKind::Plane) => {
                self.plane_cylinder(sa, sb, fa, fb, tol)
            }
            (SurfaceKind::Plane, SurfaceKind::Cone) | (SurfaceKind::Cone, SurfaceKind::Plane) => {
                self.plane_cone(sa, sb, fa, fb, tol)
            }
            (SurfaceKind::Plane, SurfaceKind::Torus) | (SurfaceKind::Torus, SurfaceKind::Plane) => {
                self.plane_torus(sa, sb, fa, fb, tol)
            }
            (SurfaceKind::Cylinder, SurfaceKind::Cylinder) => {
                self.cylinder_cylinder(sa, sb, fa, fb, tol)
            }
            (SurfaceKind::Sphere, SurfaceKind::Cylinder) => {
                self.cylinder_sphere(sa, sb, fa, fb, tol)
            }
            (SurfaceKind::Sphere, SurfaceKind::Cone) => self.sphere_cone(sa, sb, fa, fb, tol),
            (SurfaceKind::Cone, SurfaceKind::Cylinder) => {
                self.cylinder_cone(sa, sb, fa, fb, tol)
            }
            (SurfaceKind::Cone, SurfaceKind::Cone) => self.cone_cone(sa, sb, fa, fb, tol),
            _ => self.general(sa, sb, fa, fb, tol),
        }
    }

    /// General fallback: `GeomInt_IntSS` over `CorrectSurfaceBoundaries` UV
    /// boxes (domains from the faces). Walking / analytic lines go through
    /// `MakeCurve` (degree-1 B-spline when WLApprox is not done). Marks
    /// `tangent_faces` on coincidence.
    fn general(
        &mut self,
        sa: &dyn Surface,
        sb: &dyn Surface,
        fa: &Face,
        fb: &Face,
        tol: f64,
    ) -> Result<Vec<FaceFaceCurve>, String> {
        let sa_arc =
            BRepTool::face_surface_world(fa).unwrap_or_else(|| Arc::from(sa.clone_dyn()));
        let sb_arc =
            BRepTool::face_surface_world(fb).unwrap_or_else(|| Arc::from(sb.clone_dyn()));
        let ka = classify_surface(sa_arc.as_ref());
        let kb = classify_surface(sb_arc.as_ref());
        // `cxx:444-471`: UVBounds from myContext, then Correct*Boundaries.
        let ctx = self.context.as_ref().expect("ensure_context");
        let (u1min, u1max, v1min, v1max) =
            bounds::corrected_uv_box(fa, kb, ka, self.tol, ctx.uv_bounds(fa));
        let (u2min, u2max, v2min, v2max) =
            bounds::corrected_uv_box(fb, ka, kb, self.tol, ctx.uv_bounds(fb));
        let sa_b: Arc<dyn Surface> =
            Arc::new(bounds::BoundedSurface::new(sa_arc, u1min, u1max, v1min, v1max));
        let sb_b: Arc<dyn Surface> =
            Arc::new(bounds::BoundedSurface::new(sb_arc, u2min, u2max, v2min, v2max));

        // `cxx:475-476`: `new IntTools_TopolTool(myHS1/2)` — UV-box domain plus
        // `ComputeSamplePoints` (`IntTools_TopolTool.cxx:78-394`), not face wires
        // and not plain `Adaptor3d_TopolTool` sample counts.
        let d1 = crate::geom_int::TopolTool::from_int_tools_surface(sa_b.as_ref());
        let d2 = crate::geom_int::TopolTool::from_int_tools_surface(sb_b.as_ref());
        // `IntTools_FaceFace::Perform` (`cxx:522-529`): the **only** intersector
        // of the face/face algorithm is `IntPatch_Intersection::Perform`.
        // `GeomInt_IntSS` appears in this class solely for `MakeCurve` /
        // `BuildPCurves` (`cxx:825`, `:1035`), never for the intersection itself.
        //
        // `isTreatAnalityc` (`cxx:522`, `:250-324`) only selects between the
        // analytic and the parametric arm *inside* `IntPatch_Intersection`
        // (`cxx:1304-1322`); it never selects a different intersector. The port
        // reproduces that split inside `PatchIntersection`
        // (`perform_with_start_points_and_options`: `try_set_quad` /
        // `is_impprm_quadric` on both operands) and its own
        // `GeomGeomPerfom` fallback (`cxx:1792-1797`).
        let mut inter = intpatch::PatchIntersection::new();
        let uv_max_step = intpatch::PatchIntersection::define_uv_max_step(
            sa_b.as_ref(),
            &d1,
            sb_b.as_ref(),
            &d2,
        );
        // `cxx:482-489`: `Deflection = 0.1`, ten times tighter for two B-spline
        // surfaces.
        let deflection = if sa_b.is_bspline_surface() && sb_b.is_bspline_surface() {
            0.1 / 10.0
        } else {
            0.1
        };
        // `Tolerances` (`cxx:480`) may shrink `TolTang` when the cylinder
        // radius and the torus minor radius differ by less than `Confusion`.
        let mut tol_tang = tol;
        make_curve::tolerances(sa_b.as_ref(), sb_b.as_ref(), &mut tol_tang);
        inter.set_tolerances(tol, tol_tang, uv_max_step, deflection);
        // `cxx:522-529`: same face uses the overload whose `isGeomInt` default
        // is true and whose point list is empty. Distinct faces pass
        // `myListOfPnts` and `isTreatAnalityc`.
        let same = crate::topo_tools::is_same(fa, fb);
        // `cxx:522`: `isTreatAnalityc(aBAS1, aBAS2, myTol)` — cylinder V from
        // SurfaceAdaptor / UVBounds, not the Correct*Boundaries HS window.
        let ctx = self.context.as_ref().expect("ensure_context");
        let ka0 = classify_surface(sa_b.as_ref());
        let kb0 = classify_surface(sb_b.as_ref());
        let cyl_v = if ka0 == SurfaceKind::Cylinder {
            let (_, _, vmin, vmax) = ctx.uv_bounds(fa);
            (vmin, vmax)
        } else if kb0 == SurfaceKind::Cylinder {
            let (_, _, vmin, vmax) = ctx.uv_bounds(fb);
            (vmin, vmax)
        } else {
            (0.0, 0.0)
        };
        let is_geom_int =
            same || helpers::is_treat_analytic(sa_b.as_ref(), sb_b.as_ref(), fa, fb, tol, cyl_v);
        let mut starts = if same {
            Vec::new()
        } else {
            self.list_of_pnts
                .iter()
                .map(|&(u1, v1, u2, v2)| crate::int_tools_wline::PntOn2S {
                    p: sa_b.d0(u1, v1),
                    u1,
                    v1,
                    u2,
                    v2,
                })
                .collect()
        };
        inter.perform_with_list(
            sa_b.as_ref(),
            &d1,
            sb_b.as_ref(),
            &d2,
            tol,
            tol_tang,
            &mut starts,
            is_geom_int,
        );
        if inter.tangent_faces() {
            self.tangent_faces = true;
        }
        if !inter.is_done() {
            return Err("FaceFace: IntPatch_Intersection is NotDone".into());
        }

        // `IntTools_FaceFace.cxx:565-607`: isolated points survive even when
        // `NbLines() == 0`; do not early-return on `IsEmpty` before the harvest.
        self.harvest_intersector_points(&inter, fa, fb);

        if inter.is_empty() {
            return Ok(Vec::new());
        }

        // `cxx:542-546`: every line the intersector returned is turned into a
        // curve by `MakeCurve`; there is no acceptance test on the 3D result.
        // The former `curves_lie_on_both(.., max(4*tol, 0.2))` filter had no
        // OCCT counterpart -- `RejetLigne` inside
        // `IntPatch_PrmPrmIntersection.cxx:646-715` is duplicate-line
        // processing, not a distance gate.
        let mut out = Vec::new();
        let mut iss = crate::geom_int::IntSS::new();
        iss.load(d1, d2, sa_b.clone(), sb_b.clone());
        let walking_wlines: Vec<_> = inter
            .lines()
            .iter()
            .filter_map(|l| l.as_wline())
            .collect();
        for line in inter.lines() {
            if line.as_wline().is_some() {
                continue;
            }
            if std::env::var("ZZ_FF_DBG").is_ok() {
                let (nv, f0, l0) = if let Some(g) = line.as_gline() {
                    let f0 = if g.has_first_point {
                        g.first_point().param_on_line
                    } else {
                        f64::NEG_INFINITY
                    };
                    let l0 = if g.has_last_point {
                        g.last_point().param_on_line
                    } else {
                        f64::INFINITY
                    };
                    if matches!(
                        line.arc_type(),
                        crate::geom_int::IntPatchIType::Circle
                            | crate::geom_int::IntPatchIType::Ellipse
                    ) {
                        let mut vs = String::new();
                        for i in 1..=g.nb_vertex() {
                            let v = g.vertex(i);
                            let p = &v.p;
                            vs.push_str(&format!(
                                " v{i}=({:.4},{:.4},{:.4})@{:.4}",
                                p.x(),
                                p.y(),
                                p.z(),
                                v.param_on_line
                            ));
                        }
                        eprintln!(
                            "[FF-DBG] line typl={:?} nb_vtx={} t=[{f0:.4},{l0:.4}]{}",
                            line.arc_type(),
                            g.nb_vertex(),
                            vs
                        );
                    }
                    (g.nb_vertex(), f0, l0)
                } else {
                    (0, f64::NAN, f64::NAN)
                };
                if !matches!(
                    line.arc_type(),
                    crate::geom_int::IntPatchIType::Circle
                        | crate::geom_int::IntPatchIType::Ellipse
                ) {
                    eprintln!(
                        "[FF-DBG] line typl={:?} nb_vtx={nv} t=[{f0:.4},{l0:.4}] fin={}",
                        line.arc_type(),
                        f0.is_finite() && l0.is_finite()
                    );
                }
            }
            // `IntTools_FaceFace::MakeCurve` (`cxx:748-750`, `:1742-1830`):
            // Restriction always skips LineConstructor and runs TreatRLine on
            // the arc `C2d` (polygon `NbPnts` is ImpPrm-only metadata and is
            // not a gate in OCCT).
            if let Some(rl) = line.as_rline() {
                let pieces =
                    self.make_curve_restriction(rl, sa_b.as_ref(), sb_b.as_ref(), tol);
                out.extend(pieces);
                continue;
            }
            // Line / Parabola / Hyperbola and Circle / Ellipse are
            // `IntTools_FaceFace::MakeCurve` (`cxx:781-900`, `:907-1168`),
            // not `GeomInt_IntSS::MakeCurve`.
            let typl = line.arc_type();
            if matches!(
                typl,
                crate::geom_int::IntPatchIType::Lin
                    | crate::geom_int::IntPatchIType::Parabola
                    | crate::geom_int::IntPatchIType::Hyperbola
            ) {
                let pieces = self.make_curve_lin_parab_hypr(
                    line,
                    sa_b.as_ref(),
                    sb_b.as_ref(),
                    fa,
                    fb,
                );
                out.extend(pieces);
                continue;
            }
            if matches!(
                typl,
                crate::geom_int::IntPatchIType::Circle | crate::geom_int::IntPatchIType::Ellipse
            ) {
                let pieces = self.make_curve_circle_ellipse(
                    line,
                    sa_b.as_ref(),
                    sb_b.as_ref(),
                    fa,
                    fb,
                    tol,
                );
                out.extend(pieces);
                continue;
            }
            iss.make_curve(line, self.approx, self.approx1, self.approx2, tol);
        }
        if !walking_wlines.is_empty() {
            if std::env::var("ZZ_FF_DBG").is_ok() {
                for wl in &walking_wlines {
                    let n = wl.nb_pnts();
                    if n >= 1 {
                        let a = wl.point(1);
                        let b = wl.point(n);
                        let m = wl.point((n + 1) / 2);
                        eprintln!(
                            "[FF-DBG] wline n={n} p1=({:.4},{:.4},{:.4}) mid=({:.4},{:.4},{:.4}) pN=({:.4},{:.4},{:.4})",
                            a.p.x(),
                            a.p.y(),
                            a.p.z(),
                            m.p.x(),
                            m.p.y(),
                            m.p.z(),
                            b.p.x(),
                            b.p.y(),
                            b.p.z()
                        );
                    }
                }
            }
            let refs: Vec<_> = walking_wlines.iter().copied().collect();
            out.extend(self.make_curves_walking_batch(
                &refs,
                sa_b.as_ref(),
                sb_b.as_ref(),
                fa,
                fb,
            ));
        }
        for l in iss.lines() {
            out.push(FaceFaceCurve {
                // `IntTools_Curve::Type()` (`IntTools_Curve.cxx:83-88`) answers
                // `GeomAdaptor_Curve(my3dCurve).GetType()`, i.e. the family of
                // the 3D curve the intersector returned -- not a per-branch
                // constant. The `GeomAbs_BezierCurve`/`BSplineCurve` split has
                // no `CurveKind` arm and folds into `BSpline`; `OffsetCurve`
                // and `OtherCurve` fold into `Other` (`int_curve.rs:186-201`).
                kind: match crate::geom_abs_curve_type::curve_kind(l.curve.as_ref()) {
                    crate::geom_abs_curve_type::GeomAbsCurveType::Line => CurveKind::Line,
                    crate::geom_abs_curve_type::GeomAbsCurveType::Circle => CurveKind::Circle,
                    crate::geom_abs_curve_type::GeomAbsCurveType::Ellipse => CurveKind::Ellipse,
                    crate::geom_abs_curve_type::GeomAbsCurveType::Parabola => CurveKind::Parabola,
                    crate::geom_abs_curve_type::GeomAbsCurveType::Hyperbola => CurveKind::Hyperbola,
                    crate::geom_abs_curve_type::GeomAbsCurveType::BezierCurve
                    | crate::geom_abs_curve_type::GeomAbsCurveType::BSplineCurve => CurveKind::BSpline,
                    crate::geom_abs_curve_type::GeomAbsCurveType::OffsetCurve
                    | crate::geom_abs_curve_type::GeomAbsCurveType::OtherCurve => CurveKind::Other,
                },
                curve: l.curve.clone(),
                range: curve_range(l.curve.as_ref()),
                face1_idx: 0,
                face2_idx: 1,
                pcurve1: l.pcurve1.clone(),
                pcurve2: l.pcurve2.clone(),
                tolerance: iss.tol_reached_3d(),
                tangential_tolerance: 0.0,
            });
        }
        Ok(out)
    }

    /// Assemble a `FaceFaceCurve` from a curve, kind, range and the two faces.
    fn finish_curve(
        &self,
        curve: Arc<dyn Curve>,
        kind: CurveKind,
        range: IntRange,
        fa: &Face,
        fb: &Face,
    ) -> FaceFaceCurve {
        let pcurve1 = pcurve_of_curve(&curve, range, fa);
        let pcurve2 = pcurve_of_curve(&curve, range, fb);
        FaceFaceCurve {
            kind,
            curve,
            range,
            face1_idx: 0,
            face2_idx: 1,
            pcurve1,
            pcurve2,
            tolerance: 0.0,
            tangential_tolerance: 0.0,
        }
    }

    /// `IntTools_FaceFace.cxx:565-607` — keep `myIntersector.Point(i)` when both
    /// UV hits lie in/on the faces (`IsPointInOnFace`).
    fn harvest_intersector_points(
        &mut self,
        inter: &intpatch::PatchIntersection,
        fa: &Face,
        fb: &Face,
    ) {
        // `cxx:579-588`: `myContext->IsPointInOnFace` (shared with MakeCurve).
        self.ensure_context();
        let mut ctx = self.context.take().unwrap_or_else(IntToolsContext::new);
        let nb = inter.nb_pnts();
        for i in 1..=nb {
            let Some(pt) = inter.point(i) else {
                continue;
            };
            let (u1, v1) = (pt.u1, pt.v1);
            let (u2, v2) = (pt.u2, pt.v2);
            if !ctx.is_point_in_on_face_2d(fa, (u1, v1)) {
                continue;
            }
            if !ctx.is_point_in_on_face_2d(fb, (u2, v2)) {
                continue;
            }
            self.result.points.push(PntOn2Faces::new(
                0,
                1,
                pt.p,
                pt.p,
                (u1, v1),
                (u2, v2),
            ));
        }
        self.context = Some(ctx);
    }
}

impl Default for FaceFace {
    fn default() -> Self {
        Self::new()
    }
}

/// Whether the face carries a boundary at all.
///
/// `Adaptor3d_TopolTool(face)` walks the wires, so a face with no edge gives a
/// domain with no restriction arc (`Adaptor3d_TopolTool.cxx:26-45`) and
/// `IntPatch_TheSOnBounds` has nothing to intersect the line with.
fn face_has_boundary(face: &Face) -> bool {
    // Face children are wires; edges live one level down. `TopoDS_Iterator`
    // alone never sees them, so the IntAna closed-form arms would always win
    // and emit full-period circles (bfuse I8 stadium disks). Match
    // `TopExp_Explorer(face, EDGE)` / `Adaptor3d_TopolTool` wire walk.
    crate::topexp::Explorer::new(&face.0, ShapeType::Edge).more()
}

#[cfg(test)]
mod tests;
