//! `IntPatch_Intersection` — Geom-Geom / Geom-Param / Param-Param dispatch.
//! Source: `IntPatch_Intersection.cxx` Perform / GeomGeomPerfom /
//! GeomParamPerfom / ParamParamPerfom.

use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

use occt_core::gp::{GpAx1, GpCone, GpDir, GpLin, GpPnt, GpPnt2d, GpTrsf};
use occt_core::precision::{Precision, CONFUSION, INFINITE, PCONFUSION};
use occt_geom::extrema_surf::{ExtPs, ExtremaExtFlag};
use occt_geom::rectangular_trimmed::GeomRectangularTrimmedSurface;
use occt_geom::Surface;

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::fclass2d::FaceState;
use crate::geom_bnd_lib_surface3d::{surface_kind, GeomAbsSurfaceType};
use crate::geom_int::{GLine, GLineKind, GeomIntLine, TopolTool};
use crate::int_tools_wline::{PatchPoint, PntOn2S};
use crate::intpatch::aline_to_wline::ALineToWLine;
use crate::intpatch::impimp::{try_set_quad, ImpImpIntersection};
use crate::intpatch::wline_tool;

use super::impprm::ImpPrmIntersection;
use super::pl_intersection;
use super::prmprm::PrmPrmIntersection;
use super::trim_both_surf;
use super::trim_inf_surf;

/// `IntPatch_Intersection`.
#[derive(Clone)]
pub struct PatchIntersection {
    done: bool,
    empty: bool,
    tangent_faces: bool,
    opposite: bool,
    slin: Vec<GeomIntLine>,
    spnt: Vec<PatchPoint>,
    /// `myTolArc` (`IntPatch_Intersection.cxx:139`).
    tol_arc: f64,
    /// `myTolTang` (`:140`).
    tol_tang: f64,
    /// `myFleche` (`IntPatch_Intersection.cxx:1080`, `:185`).
    fleche: f64,
    /// `myUVMaxStep` (`:1084`, `:190`).
    uv_max_step: f64,
    /// `myIsStartPnt` (`hxx:250`): analytic arm of the UV `Perform` overload.
    my_is_start_pnt: bool,
    /// `myU1Start` (`hxx:251`).
    my_u1_start: f64,
    /// `myV1Start` (`hxx:252`).
    my_v1_start: f64,
    /// `myU2Start` (`hxx:253`).
    my_u2_start: f64,
    /// `myV2Start` (`hxx:254`).
    my_v2_start: f64,
}

impl PatchIntersection {
    pub fn new() -> Self {
        Self {
            done: false,
            empty: true,
            tangent_faces: false,
            opposite: false,
            slin: Vec::new(),
            spnt: Vec::new(),
            tol_arc: 1.0e-8,
            tol_tang: 1.0e-8,
            fleche: 0.01,
            uv_max_step: 0.01,
            my_is_start_pnt: false,
            my_u1_start: 0.0,
            my_v1_start: 0.0,
            my_u2_start: 0.0,
            my_v2_start: 0.0,
        }
    }

    /// `SetTolerances(TolArc, TolTang, UVMaxStep, Fleche)`
    /// (`IntPatch_Intersection.cxx:134-172`), including its clamps.
    pub fn set_tolerances(
        &mut self,
        tol_arc: f64,
        tol_tang: f64,
        uv_max_step: f64,
        fleche: f64,
    ) {
        self.tol_arc = tol_arc.clamp(1.0e-8, 0.5);
        self.tol_tang = tol_tang.clamp(1.0e-8, 0.5);
        self.fleche = fleche.clamp(1.0e-3, 10.0);
        self.uv_max_step = uv_max_step.min(0.5);
    }

    /// `Perform(S1, D1, S2, D2, TolArc, TolTang)` — the 8-argument overload
    /// with its defaults `isGeomInt = true`, `theIsReqToKeepRLine = false`,
    /// `theIsReqToPostWLProc = true` (`IntPatch_Intersection.hxx:92-94`).
    pub fn perform(
        &mut self,
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        d2: &TopolTool,
        tol_arc: f64,
        tol_tang: f64,
    ) {
        self.perform_with_options(s1, d1, s2, d2, tol_arc, tol_tang, true)
    }

    /// `Perform(..., theIsReqToPostWLProc)` (`IntPatch_Intersection.cxx:
    /// 1201-1372`): the dispatch, then the post-processing pass of
    /// `:1343-1372`.
    #[allow(clippy::too_many_arguments)]
    pub fn perform_with_options(
        &mut self,
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        d2: &TopolTool,
        tol_arc: f64,
        tol_tang: f64,
        post_wl_proc: bool,
    ) {
        let mut start_points = Vec::new();
        self.perform_with_start_points_and_options(
            s1,
            d1,
            s2,
            d2,
            tol_arc,
            tol_tang,
            &mut start_points,
            post_wl_proc,
        );
    }

    /// `Perform(S1, D1, S2, D2, TolArc, TolTang, LOfPnts, ...)`
    /// (`IntPatch_Intersection.hxx:109-118`, `cxx:1382-1655`).
    #[allow(clippy::too_many_arguments)]
    pub fn perform_with_start_points(
        &mut self,
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        d2: &TopolTool,
        tol_arc: f64,
        tol_tang: f64,
        start_points: &mut Vec<PntOn2S>,
    ) {
        self.perform_with_start_points_and_options(
            s1,
            d1,
            s2,
            d2,
            tol_arc,
            tol_tang,
            start_points,
            true,
        );
    }

    #[allow(clippy::too_many_arguments)]
    fn perform_with_start_points_and_options(
        &mut self,
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        d2: &TopolTool,
        tol_arc: f64,
        tol_tang: f64,
        start_points: &mut Vec<PntOn2S>,
        post_wl_proc: bool,
    ) {
        self.done = false;
        self.empty = true;
        self.tangent_faces = false;
        self.opposite = false;
        self.slin.clear();
        self.spnt.clear();

        let q1 = try_set_quad(s1).is_some();
        let q2 = try_set_quad(s2).is_some();
        let ip1 = is_impprm_quadric(s1);
        let ip2 = is_impprm_quadric(s2);

        if q1 && q2 {
            let mut imp = ImpImpIntersection::new();
            imp.perform(s1, d1, s2, d2, tol_arc, tol_tang);
            if imp.is_done() {
                self.take_impimp(&imp, s1, s2);
            } else {
                self.run_prmprm(s1, d1, s2, d2, tol_arc, tol_tang, start_points);
            }
        } else if ip1 != ip2 {
            // `GeomParamPerfom` (`cxx:1909-1927`): when `myIsStartPnt`, seed the
            // ImpPrm search on the parametric surface (`ts1 == 0` => U1/V1).
            let mut ip = ImpPrmIntersection::new();
            if self.my_is_start_pnt {
                if !ip1 {
                    ip.set_start_point(self.my_u1_start, self.my_v1_start);
                } else {
                    ip.set_start_point(self.my_u2_start, self.my_v2_start);
                }
            }
            ip.perform(
                s1,
                d1,
                s2,
                d2,
                tol_arc,
                tol_tang,
                self.fleche,
                self.uv_max_step,
            );
            if ip.is_done() {
                self.done = true;
                self.empty = ip.is_empty();
                self.slin.extend(ip.lines().iter().cloned());
            } else {
                self.run_prmprm(s1, d1, s2, d2, tol_arc, tol_tang, start_points);
            }
        } else {
            self.run_prmprm(s1, d1, s2, d2, tol_arc, tol_tang, start_points);
        }

        // `if (!theIsReqToPostWLProc) return;` (`cxx:1341-1344`).
        if post_wl_proc {
            self.post_wline_processing(s1, d1, s2, d2);
        }
    }

    /// `for (i = Lower(); i <= slin.Upper(); i++)` of `cxx:1346-1371`
    /// (`:1626-1652` in the `LOfPnts` overload and `:2072-2098` in the
    /// start-point one are the same loop).
    ///
    /// Every `IntPatch_WLine` whose `IsPurgingAllowed()` is `true` is replaced
    /// by `IntPatch_WLineTool::ComputePurgedWLine`; when that returns null the
    /// original line stays. `InsertAfter(i, aRW); Remove(i)` leaves `aRW` at
    /// index `i`, so the loop moves on to the next line.
    fn post_wline_processing(
        &mut self,
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        d2: &TopolTool,
    ) {
        let mut i = 0usize;
        while i < self.slin.len() {
            let Some(wl) = self.slin[i].as_wline() else {
                i += 1;
                continue;
            };
            if !wl.is_purging_allowed() {
                i += 1;
                continue;
            }
            if let Some(purged) = wline_tool::compute_purged_wline(wl, s1, s2, d1, d2) {
                self.slin[i] = GeomIntLine::Walking(purged);
            }
            i += 1;
        }
    }

    /// `GeomGeomPerfom` post-process after ImpImp (`IntPatch_Intersection.cxx:1770-1904`):
    /// convert ALines, then `JoinWLines` (cyl/cyl) and `ExtendTwoWLines` when any
    /// walking line was produced from analytics.
    fn take_impimp(&mut self, imp: &ImpImpIntersection, s1: &dyn Surface, s2: &dyn Surface) {
        self.done = true;
        self.empty = imp.is_empty();
        self.tangent_faces = imp.tangent_faces();
        self.opposite = imp.opposite_faces();
        let mut is_wl_exist = false;
        for line in imp.lines() {
            if matches!(line, GeomIntLine::Analytic(_)) {
                is_wl_exist = true;
                break;
            }
        }
        self.slin.extend(convert_alines(imp.lines(), s1, s2));
        for i in 1..=imp.nb_pnts() {
            if let Some(p) = imp.point(i) {
                self.spnt.push(p.clone());
            }
        }
        // `cxx:1845-1848`: JoinWLines for cylinder/cylinder.
        if classify_surface(s1) == SurfaceKind::Cylinder
            && classify_surface(s2) == SurfaceKind::Cylinder
        {
            wline_tool::join_wlines(&mut self.slin, &mut self.spnt, s1, s2, self.tol_tang);
        }
        // `cxx:1850-1903`: ExtendTwoWLines when analytic lines were converted.
        if is_wl_exist {
            geom_geom_extend_two_wlines(&mut self.slin, s1, s2, self.tol_tang);
        }
    }

    /// `ParamParamPerfom(S1, D1, S2, D2, TolArc, TolTang, ListOfPnts, typs1,
    /// typs2)` (`IntPatch_Intersection.cxx:1658-1768`).
    ///
    /// Both domains finite: the `LOfPnts` overload when the supplied list is
    /// non-empty (`:1674-1679`), otherwise the `ClearFlag` overload with
    /// `ClearFlag = true` (`:1680`).
    ///
    /// Exactly one domain infinite: `FUN_GetMinMaxXYZPnt` on the finite surface,
    /// `FUN_TrimInfSurf` on the infinite one (`:1685-1708`), then the
    /// 8-argument `Perform` on the trimmed pair (see
    /// `intpatch_trim_inf_surf.rs`).
    ///
    /// Both domains infinite (`:1710-1750`): `FUN_PL_Intersection` first
    /// (`:1718-1741`); when the two surfaces do share collinear iso lines the
    /// result is one `IntPatch_GLine` per point and the arm ends there.
    /// Otherwise `FUN_TrimBothSurf` with `TV = 1.e+8` (`:1742-1747`) cuts the
    /// unbounded directions and the ordinary `Perform` runs on the pair.
    fn run_prmprm(
        &mut self,
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        d2: &TopolTool,
        tol_arc: f64,
        tol_tang: f64,
        start_points: &mut Vec<PntOn2S>,
    ) {
        let mut pp = PrmPrmIntersection::new();
        let d1_inf = d1.domain_is_infinite();
        let d2_inf = d2.domain_is_infinite();
        if !d1_inf && !d2_inf {
            if start_points.is_empty() {
                pp.perform_clear_flag(
                    s1,
                    d1,
                    s2,
                    d2,
                    tol_tang,
                    tol_arc,
                    self.fleche,
                    self.uv_max_step,
                    true,
                );
            } else {
                pp.perform_from_points(
                    s1,
                    d1,
                    s2,
                    d2,
                    start_points,
                    tol_tang,
                    tol_arc,
                    self.fleche,
                    self.uv_max_step,
                );
            }
        } else if d1_inf ^ d2_inf {
            // `:1685-1708`: `AP = max(MU, MV)` of the *finite* surface, and the
            // infinite one is trimmed against the finite one's point cloud.
            let (finite, infinite, infinite_is_s1) = if d1_inf {
                (s2, s1, true)
            } else {
                (s1, s2, false)
            };
            let (u0, u1) = finite.u_range();
            let (v0, v1) = finite.v_range();
            let mu = u0.abs().max(u1.abs());
            let mv = v0.abs().max(v1.abs());
            let ap = mu.max(mv);
            let (pmin, pmax) = trim_inf_surf::get_min_max_xyz_pnt(finite);
            let trimmed = trim_inf_surf::trim_inf_surf(&pmin, &pmax, infinite, ap);
            let (ts1, ts2): (&dyn Surface, &dyn Surface) = if infinite_is_s1 {
                (&*trimmed, s2)
            } else {
                (s1, &*trimmed)
            };
            pp.perform(
                ts1,
                d1,
                ts2,
                d2,
                tol_tang,
                tol_arc,
                self.fleche,
                self.uv_max_step,
            );
        } else {
            // `:1710-1750`: both domains are infinite.
            let t1 = surface_kind(s1);
            let t2 = surface_kind(s2);
            // `if (typs1 == GeomAbs_OtherSurface || typs2 == GeomAbs_OtherSurface)
            // { done = false; return; }` (`:1712-1716`).
            if t1 == GeomAbsSurfaceType::OtherSurface || t2 == GeomAbsSurfaceType::OtherSurface {
                self.done = false;
                return;
            }
            let pl = pl_intersection::pl_intersection(s1, t1, s2, t2);
            if pl.is_ok {
                // `'COLLINEAR LINES'` (`:1722-1741`).
                if pl.points.is_empty() {
                    self.done = false;
                    return;
                }
                let Ok(d) = GpDir::from_vec(&pl.dir) else {
                    self.done = false;
                    return;
                };
                for p in &pl.points {
                    // `gp_Lin lin(sop.Value(ip), gp_Dir(v));
                    //  IntPatch_Line gl = new IntPatch_GLine(lin, false);`
                    let lin = GpLin::new(GpAx1::new(*p, d));
                    self.slin
                        .push(GeomIntLine::Geometric(GLine::new(GLineKind::Lin(lin))));
                }
                self.done = true;
                return;
            }
            // `'NON - COLLINEAR LINES'` (`:1742-1748`).
            let (ns1, ns2) = trim_both_surf::trim_both_surf(s1, t1, s2, t2, 1.0e8);
            let ts1: &dyn Surface = ns1.as_deref().unwrap_or(s1);
            let ts2: &dyn Surface = ns2.as_deref().unwrap_or(s2);
            pp.perform(
                ts1,
                d1,
                ts2,
                d2,
                tol_tang,
                tol_arc,
                self.fleche,
                self.uv_max_step,
            );
        }
        self.done = pp.is_done();
        self.empty = pp.is_empty();
        self.slin.extend(pp.lines().iter().cloned());
    }

    pub fn is_done(&self) -> bool {
        self.done
    }

    pub fn is_empty(&self) -> bool {
        self.empty
    }

    pub fn tangent_faces(&self) -> bool {
        self.tangent_faces
    }

    pub fn opposite_faces(&self) -> bool {
        self.opposite
    }

    pub fn lines(&self) -> &[GeomIntLine] {
        &self.slin
    }

    pub fn nb_lines(&self) -> i32 {
        self.slin.len() as i32
    }

    pub fn nb_pnts(&self) -> i32 {
        self.spnt.len() as i32
    }

    /// `Perform(S1, D1, TolArc, TolTang)` (`IntPatch_Intersection.cxx:177-248`):
    /// surface against itself. Analytic types leave the result empty; otherwise
    /// `IntPatch_PrmPrmIntersection::Perform(S1, D1, ...)`
    /// (`perform_self_surface`, `cxx:232-245`).
    pub fn perform_self(
        &mut self,
        s1: &dyn Surface,
        d1: &TopolTool,
        tol_arc: f64,
        tol_tang: f64,
    ) {
        if self.fleche == 0.0 {
            self.fleche = 0.01;
        }
        if self.uv_max_step == 0.0 {
            self.uv_max_step = 0.01;
        }
        self.done = true;
        self.spnt.clear();
        self.slin.clear();
        self.empty = true;
        self.tangent_faces = false;
        self.opposite = false;

        // `cxx:201-230`: Plane/Cylinder/Sphere/Cone/Torus break with empty
        // result. SurfaceOfExtrusion early-exits when the projected basis
        // curve has no self-intersection (`cxx:209-230`).
        if matches!(
            classify_surface(s1),
            SurfaceKind::Plane
                | SurfaceKind::Cylinder
                | SurfaceKind::Sphere
                | SurfaceKind::Cone
        ) || s1.gp_torus().is_some()
        {
            return;
        }
        if s1.is_surface_of_linear_extrusion() {
            if extrusion_projected_basis_has_no_self_intersect(s1) {
                return;
            }
            // `[[fallthrough]]` (`cxx:231`): continue to PrmPrm self.
        }
        let mut pp = PrmPrmIntersection::new();
        pp.perform_self_surface(
            s1,
            d1,
            tol_tang,
            tol_arc,
            self.fleche,
            self.uv_max_step,
        );
        if pp.is_done() {
            self.done = true;
            self.tangent_faces = false;
            self.empty = pp.is_empty();
            self.slin.extend(pp.lines().iter().cloned());
        }
    }

    /// `Perform(S1, D1, S2, D2, U1, V1, U2, V2, TolArc, TolTang)`
    /// (`IntPatch_Intersection.cxx:2030-2071`): start-UV overload used by
    /// `GeomInt_IntSS::InternalPerform` (`GeomInt_IntSS.cxx:146`).
    #[allow(clippy::too_many_arguments)]
    pub fn perform_with_uv(
        &mut self,
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        d2: &TopolTool,
        u1: f64,
        v1: f64,
        u2: f64,
        v2: f64,
        tol_arc: f64,
        tol_tang: f64,
    ) {
        // Analytic arm (`:2043-2053`) sets `myIsStartPnt` then falls into the
        // ordinary Perform so GeomParam can `SetStartPoint` on ImpPrm.
        let analytic = |s: &dyn Surface| {
            matches!(
                classify_surface(s),
                SurfaceKind::Plane
                    | SurfaceKind::Cylinder
                    | SurfaceKind::Sphere
                    | SurfaceKind::Cone
            )
        };
        if analytic(s1) || analytic(s2) {
            self.my_is_start_pnt = true;
            self.my_u1_start = u1;
            self.my_v1_start = v1;
            self.my_u2_start = u2;
            self.my_v2_start = v2;
            self.perform(s1, d1, s2, d2, tol_arc, tol_tang);
            self.my_is_start_pnt = false;
        } else {
            // `:2033-2038` then `:2055-2069`: PrmPrm from the given UV depart.
            self.done = false;
            self.spnt.clear();
            self.slin.clear();
            self.empty = true;
            self.tangent_faces = false;
            self.opposite = false;
            let mut pp = PrmPrmIntersection::new();
            pp.perform_from_point(
                s1,
                d1,
                s2,
                d2,
                [u1, v1, u2, v2],
                tol_tang,
                tol_arc,
                self.fleche,
                self.uv_max_step,
            );
            if pp.is_done() {
                self.done = true;
                self.tangent_faces = false;
                self.empty = pp.is_empty();
                self.slin.extend(pp.lines().iter().cloned());
            }
            self.post_wline_processing(s1, d1, s2, d2);
        }
    }

    /// `CheckSingularPoints` (`IntPatch_Intersection.cxx:2286-2368`).
    pub fn check_singular_points(
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        dist: &mut f64,
    ) -> bool {
        *dist = INFINITE;
        if std::ptr::eq(s1, s2) {
            return false;
        }
        let a_nb_bnd_pnts = 5;
        let a_tol = CONFUSION;
        let mut is_singular = false;
        for arc in d1.restriction_arcs() {
            let pinf = arc.first;
            let psup = arc.last;
            if Precision::is_negative_infinite(pinf) || Precision::is_positive_infinite(psup) {
                continue;
            }
            let dt = (psup - pinf) / (a_nb_bnd_pnts as f64 - 1.0);
            let (p1_mid, a_dir) = arc.d1((pinf + psup) / 2.0);
            let _ = p1_mid;
            let is_u = a_dir.x().abs() > a_dir.y().abs();
            let mut a_d1_norm_max: f64 = 0.0;
            let mut a_pmid = [0.0, 0.0, 0.0];
            let mut a_nb = 0i32;
            let mut t = pinf;
            while t <= psup {
                let a_p1 = arc.value(t);
                let (a_pp1, a_du, a_dv) = s1.d1(a_p1.x(), a_p1.y());
                if is_u {
                    a_d1_norm_max = a_d1_norm_max.max(a_du.magnitude());
                } else {
                    a_d1_norm_max = a_d1_norm_max.max(a_dv.magnitude());
                }
                a_pmid[0] += a_pp1.x();
                a_pmid[1] += a_pp1.y();
                a_pmid[2] += a_pp1.z();
                a_nb += 1;
                if a_d1_norm_max > a_tol {
                    break;
                }
                t += dt;
            }
            if a_d1_norm_max <= a_tol && a_nb > 0 {
                let a_pp1 = GpPnt::new(
                    a_pmid[0] / a_nb as f64,
                    a_pmid[1] / a_nb as f64,
                    a_pmid[2] / a_nb as f64,
                );
                let (u0, u1) = s2.u_range();
                let (v0, v1) = s2.v_range();
                let mut proj = ExtPs::new();
                proj.initialize(s2, u0, u1, v0, v1, PCONFUSION, PCONFUSION);
                proj.set_flag(ExtremaExtFlag::Min);
                proj.perform(&a_pp1);
                if proj.is_done() {
                    for i in 1..=proj.nb_ext() {
                        *dist = dist.min(proj.square_distance(i));
                    }
                }
            }
        }
        if !Precision::is_infinite(*dist) {
            *dist = dist.sqrt();
            is_singular = true;
        }
        is_singular
    }

    /// `DefineUVMaxStep` (`IntPatch_Intersection.cxx:2372-2408`).
    pub fn define_uv_max_step(
        s1: &dyn Surface,
        d1: &TopolTool,
        s2: &dyn Surface,
        d2: &TopolTool,
    ) -> f64 {
        let mut an_uv_max_step = 0.001;
        let a_tol_min = CONFUSION;
        let a_tol_max = 1.0e-5;
        if !std::ptr::eq(s1, s2) {
            let mut a_dist_to_sing1 = INFINITE;
            let mut is_sing1 = Self::check_singular_points(s1, d1, s2, &mut a_dist_to_sing1);
            if is_sing1 {
                if a_dist_to_sing1 > a_tol_min && a_dist_to_sing1 < a_tol_max {
                    an_uv_max_step = 0.0001;
                } else {
                    is_sing1 = false;
                }
            }
            if !is_sing1 {
                let mut a_dist_to_sing2 = INFINITE;
                let is_sing2 = Self::check_singular_points(s2, d2, s1, &mut a_dist_to_sing2);
                if is_sing2 && a_dist_to_sing2 > a_tol_min && a_dist_to_sing2 < a_tol_max {
                    an_uv_max_step = 0.0001;
                }
            }
        }
        an_uv_max_step
    }

    /// `PrepareSurfaces` (`IntPatch_Intersection.cxx:2449-2477`): cone with
    /// half-angle near `pi/2` is V-split at the apex when the apex is IN/ON.
    pub fn prepare_surfaces(
        s1: Arc<dyn Surface>,
        d1: &TopolTool,
        s2: Arc<dyn Surface>,
        d2: &TopolTool,
        tol: f64,
    ) -> (Vec<Arc<dyn Surface>>, Vec<Arc<dyn Surface>>) {
        let mut vec1 = Vec::new();
        let mut vec2 = Vec::new();
        if let Some(cone) = s1.gp_cone() {
            if (FRAC_PI_2 - cone.semi_angle().abs()).abs() < tol {
                split_cone(s1, d1, tol, &mut vec1);
            } else {
                vec1.push(s1);
            }
        } else {
            vec1.push(s1);
        }
        if let Some(cone) = s2.gp_cone() {
            if (FRAC_PI_2 - cone.semi_angle().abs()).abs() < tol {
                split_cone(s2, d2, tol, &mut vec2);
            } else {
                vec2.push(s2);
            }
        } else {
            vec2.push(s2);
        }
        (vec1, vec2)
    }
}

/// `Adaptor3d_TopolTool::GetConeApexParam` (`Adaptor3d_TopolTool.cxx:1660-1696`).
fn cone_apex_param(cone: &GpCone) -> (f64, f64) {
    let pos = cone.position();
    let radius = cone.radius();
    let s_angle = cone.semi_angle();
    let p = cone.apex();
    let mut t = GpTrsf::identity();
    t.set_transformation(&pos);
    let ploc = p.transformed(&t);
    let mut the_u = if ploc.x() == 0.0 && ploc.y() == 0.0 {
        0.0
    } else if -radius > ploc.z() * s_angle.tan() {
        (-ploc.y()).atan2(-ploc.x())
    } else {
        ploc.y().atan2(ploc.x())
    };
    if the_u < -1.0e-16 {
        the_u += std::f64::consts::PI + std::f64::consts::PI;
    } else if the_u < 0.0 {
        the_u = 0.0;
    }
    let the_v = s_angle.sin() * (ploc.x() * the_u.cos() + ploc.y() * the_u.sin() - radius)
        + s_angle.cos() * ploc.z();
    (the_u, the_v)
}

/// `splitCone` (`IntPatch_Intersection.cxx:2412-2443`).
fn split_cone(
    s: Arc<dyn Surface>,
    d: &TopolTool,
    tol: f64,
    vec: &mut Vec<Arc<dyn Surface>>,
) {
    let Some(cone) = s.gp_cone() else {
        vec.push(s);
        return;
    };
    let (a_u0, a_v0) = cone_apex_param(&cone);
    let state = d.classify(GpPnt2d::new(a_u0, a_v0), tol);
    if state == FaceState::In || state == FaceState::On {
        let (u0, u1) = s.u_range();
        let (v_first, v_last) = s.v_range();
        let dn = GeomRectangularTrimmedSurface::window(s.clone(), u0, u1, v_first, a_v0);
        let up = GeomRectangularTrimmedSurface::window(s.clone(), u0, u1, a_v0, v_last);
        match (dn, up) {
            (Ok(dn), Ok(up)) => {
                vec.push(Arc::new(dn));
                vec.push(Arc::new(up));
            }
            _ => vec.push(s),
        }
    } else {
        vec.push(s);
    }
}

impl Default for PatchIntersection {
    fn default() -> Self {
        Self::new()
    }
}

/// `IntPatch_Intersection.cxx:1852-1903` ExtendTwoWLines setup (boxes, periods,
/// cone apex / sphere poles as critical points).
fn geom_geom_extend_two_wlines(
    slin: &mut Vec<GeomIntLine>,
    s1: &dyn Surface,
    s2: &dyn Surface,
    tol_tang: f64,
) {
    use occt_core::bnd::BndBox2d;
    let (u1f, u1l) = s1.u_range();
    let (v1f, v1l) = s1.v_range();
    let (u2f, u2l) = s2.u_range();
    let (v2f, v2l) = s2.v_range();
    let mut bx1 = BndBox2d::new();
    bx1.add_point(&GpPnt2d::new(u1f, v1f));
    bx1.add_point(&GpPnt2d::new(u1l, v1f));
    bx1.add_point(&GpPnt2d::new(u1l, v1l));
    bx1.add_point(&GpPnt2d::new(u1f, v1l));
    let mut bx2 = BndBox2d::new();
    bx2.add_point(&GpPnt2d::new(u2f, v2f));
    bx2.add_point(&GpPnt2d::new(u2l, v2f));
    bx2.add_point(&GpPnt2d::new(u2l, v2l));
    bx2.add_point(&GpPnt2d::new(u2f, v2l));
    bx1.enlarge(PCONFUSION);
    bx2.enlarge(PCONFUSION);
    let periods = [
        if s1.is_u_periodic() {
            s1.u_period()
        } else {
            0.0
        },
        if s1.is_v_periodic() {
            s1.v_period()
        } else {
            0.0
        },
        if s2.is_u_periodic() {
            s2.u_period()
        } else {
            0.0
        },
        if s2.is_v_periodic() {
            s2.v_period()
        } else {
            0.0
        },
    ];
    let mut critical: Vec<occt_core::gp::GpPnt> = Vec::new();
    match classify_surface(s1) {
        SurfaceKind::Cone => {
            if let Some(c) = s1.gp_cone() {
                critical.push(c.apex());
            }
        }
        SurfaceKind::Sphere => {
            critical.push(s1.d0(0.0, FRAC_PI_2));
            critical.push(s1.d0(0.0, -FRAC_PI_2));
        }
        _ => {}
    }
    match classify_surface(s2) {
        SurfaceKind::Cone => {
            if let Some(c) = s2.gp_cone() {
                critical.push(c.apex());
            }
        }
        SurfaceKind::Sphere => {
            critical.push(s2.d0(0.0, FRAC_PI_2));
            critical.push(s2.d0(0.0, -FRAC_PI_2));
        }
        _ => {}
    }
    wline_tool::extend_two_wlines(slin, s1, s2, tol_tang, &periods, &bx1, &bx2, &critical);
}

fn convert_alines(lines: &[GeomIntLine], s1: &dyn Surface, s2: &dyn Surface) -> Vec<GeomIntLine> {
    let conv = ALineToWLine::new(s1, s2, 200);
    let mut out = Vec::with_capacity(lines.len());
    for line in lines {
        match line {
            GeomIntLine::Analytic(a) => {
                for wl in conv.make_wline(a) {
                    // `if (aWLine->NbPnts() > 1) theLines.Append(aWLine)`
                    // (`IntPatch_ALineToWLine.cxx:955-960`). The line carries
                    // `EnablePurging(false)` set at `:956`, so the
                    // post-processing pass skips it.
                    if wl.nb_pnts() > 1 {
                        out.push(GeomIntLine::Walking(wl));
                    }
                }
            }
            other => out.push(other.clone()),
        }
    }
    out
}

fn is_impprm_quadric(s: &dyn Surface) -> bool {
    matches!(
        classify_surface(s),
        SurfaceKind::Plane | SurfaceKind::Cylinder | SurfaceKind::Sphere | SurfaceKind::Cone
    )
}

/// `GeomAbs_SurfaceOfExtrusion` arm of `Perform(S1,D1,...)` (`cxx:209-230`):
/// project the basis curve onto the plane normal to the extrusion direction;
/// if the 2d projection has no self-intersection (or a closed curve with a
/// single point), the surface does not self-intersect.
fn extrusion_projected_basis_has_no_self_intersect(s1: &dyn Surface) -> bool {
    use occt_core::gp::GpAx3;
    use occt_geom::plane::GeomPlane;
    use occt_geom::projlib::{make_pcurve_of_type, ProjectOnPlane, ProjectedCurve};
    use occt_geom2d::geom2d_int::Geom2dIntGInter;

    let Some(direction) = s1.extrusion_direction() else {
        return false;
    };
    let Some(basis) = s1.extrusion_basis_curve() else {
        return false;
    };
    let an_axis = GpAx3::from_ax1(&GpAx1::new(GpPnt::zero(), direction));
    let mut projector = ProjectOnPlane::from_plane(an_axis);
    projector.load(basis, CONFUSION, false);
    let Some(proj_curve) = projector.get_result().cloned() else {
        return false;
    };
    let plane: Arc<dyn Surface> = Arc::new(GeomPlane::new(occt_core::gp::GpPln::new(an_axis)));
    let projected = ProjectedCurve::with_surface_curve_tol(plane, proj_curve, CONFUSION);
    let Some(pcurve) = make_pcurve_of_type(&projected) else {
        return false;
    };
    let mut intersector = Geom2dIntGInter::new();
    let first = projected.first_parameter();
    let last = projected.last_parameter();
    let domain = Geom2dIntGInter::domain_over_range(pcurve.as_ref(), first, last, CONFUSION);
    intersector.perform_curve(pcurve.as_ref(), &domain, CONFUSION, CONFUSION);
    if !intersector.is_done() {
        return false;
    }
    let empty = intersector.nb_points() == 0 && intersector.nb_segments() == 0;
    let closed = {
        let p0 = pcurve.d0(first);
        let p1 = pcurve.d0(last);
        p0.distance(&p1) <= CONFUSION
    };
    empty || (closed && intersector.nb_points() == 1)
}
