//! OCCT port: GeomAPI projection, intersection and extremum helpers.
//! Source: `GeomAPI_ProjectPointOnCurve.hxx`, `GeomAPI_ProjectPointOnSurf.hxx`,
//! `GeomAPI_IntCS.hxx`, `GeomAPI_ExtremaCurveCurve.hxx`,
//! `GeomAPI_ExtremaSurfaceSurface.hxx` (see [`ExtremaSurfaceSurface`]).
//!
//! **Ported (faithful)**: [`project_point_on_curve`] = `Extrema_ExtPC` via
//! [`crate::extrema_pc`] with `GeomAPI_ProjectPointOnCurve`'s own
//! `IsDone`/minimum rules (`GeomAPI_ProjectPointOnCurve.cxx:135-155`), and
//! [`project_point_on_surface`] = `Extrema_ExtPS` via [`crate::extrema_surf::ExtPs`]
//! with `GeomAPI_ProjectPointOnSurf`'s rules
//! (`GeomAPI_ProjectPointOnSurf.cxx:214-246`).
//!
//! **A16 求交 half — 已解决（2026-09-21 批 81）**: the three port-internal
//! samplers that used to stand in for the intersection APIs
//! (`curve_surface_intersections`, `curve_curve_intersections`,
//! `curve_curve_distance`) are **deleted** together with their private helpers
//! and unit tests. Their production callers in `occt-topo` now use the faithful
//! engines: `crate::intcurvesurface::perform_curve_surface`
//! (= `IntCurveSurface_HInter`, `IntTools_EdgeFace.cxx:426-445`) and
//! `crate::edge_edge::EdgeEdge`
//! (= `IntTools_EdgeEdge`, `IntTools_EdgeEdge.cxx:185-243`). `occt-geom` cannot
//! host those (it is the lower crate), so nothing replaces them here.

use std::sync::Arc;

use occt_core::gp::{
    GpAx2d, GpAx22d, GpDir2d, GpPln, GpPnt, GpPnt2d, GpVec,
};
use occt_geom2d::bezier_curve::Geom2dBezierCurve;
use occt_geom2d::bspline_curve::Geom2dBSplineCurve;
use occt_geom2d::circle::Geom2dCircle;
use occt_geom2d::curve::Curve2d;
use occt_geom2d::ellipse::Geom2dEllipse;
use occt_geom2d::hyperbola::Geom2dHyperbola;
use occt_geom2d::line::Geom2dLine;
use occt_geom2d::parabola::Geom2dParabola;

use crate::curve::Curve;
use crate::extrema::ExtremaPair;
use crate::extrema_ss::ExtremaExtSS;
use crate::projlib;
use crate::surface::Surface;
use occt_core::precision::PCONFUSION;

/// Orthogonal projection of a point onto a curve (nearest solution).
pub struct PointOnCurve {
    pub parameter: f64,
    pub point: GpPnt,
    pub distance: f64,
}

/// Orthogonal projection of a point onto a surface (nearest solution).
pub struct PointOnSurface {
    pub u: f64,
    pub v: f64,
    pub point: GpPnt,
    pub distance: f64,
}

/// Nearest point on `c` to `p`.
///
/// Port of `GeomAPI_ProjectPointOnCurve::Perform`
/// (`GeomAPI_ProjectPointOnCurve.cxx:135-155`): the extrema engine is
/// `Extrema_ExtPC` over the curve's own range (`myExtPC.Initialize(myC,
/// myC.FirstParameter(), myC.LastParameter())`, `cxx:58`), `IsDone()` requires
/// `IsDone() && NbExt() > 0` (`cxx:139`) and the answer is the **minimum**
/// (`cxx:143-152`). OCCT performs **no** endpoint adjustment here — that is
/// `ShapeAnalysis_Curve::Project`'s job (`ShapeAnalysis_Curve.cxx:161-182`).
/// The faithful `Extrema_ExtPC` port is [`crate::extrema_pc::point_curve_extrema`]
/// (audit A7/T-43: `ExtPElC` analytic arms + `Extrema_GGExtPC`'s `default:` arm,
/// with `None` standing for OCCT's `IsDone() == false`).
///
/// The previous body was an invented coarse scan + golden-section refinement
/// over an expanding window (audit A16).
pub fn project_point_on_curve(c: &dyn Curve, p: &GpPnt, _tol: f64) -> Option<PointOnCurve> {
    let e = crate::extrema_pc::point_curve_extrema(c, p)?;
    Some(PointOnCurve { parameter: e.u1, point: e.p2, distance: e.distance })
}

/// Nearest (u, v) parameters of `p` on `s` (the minimum of the extrema).
///
/// Port of `GeomAPI_ProjectPointOnSurf::Perform`
/// (`GeomAPI_ProjectPointOnSurf.cxx:214-246`): `Extrema_ExtPS` over the
/// surface's own range with `Tolerance` used for both parameters, `IsDone()`
/// requiring `IsDone() && NbExt() > 0` (`cxx:83`) and the answer being the
/// smallest `SquareDistance` (`cxx:88-100`). The engine is
/// [`crate::extrema_surf::ExtPs`] (audit A1/T-67 step 2): elementary surfaces go
/// to the exact `Extrema_ExtPElS` arms, extrusion/revolution surfaces to
/// `Extrema_ExtPExtS` / `Extrema_ExtPRevS`, everything else to the ported
/// `Extrema_GenExtPS` (`extrema_surf/gen_ext_ps.rs`, `Extrema_ExtPS.cxx:346`).
/// The grid+Newton `point_surface_newton_all*` helpers are not on this path.
///
/// The previous body was an invented 16×16 grid + hill-climb + golden-section
/// over an expanding window (audit A16).
pub fn project_point_on_surface(s: &dyn Surface, p: &GpPnt, tol: f64) -> Option<PointOnSurface> {
    let tol = if tol > 0.0 { tol } else { occt_core::precision::PCONFUSION };
    let ex = crate::extrema_surf::ExtPs::with_surface(p, s, tol, tol);
    if !ex.is_done() {
        return None;
    }
    let n = ex.nb_ext();
    if n == 0 {
        return None;
    }
    let mut best = 1usize;
    for i in 2..=n {
        if ex.square_distance(i) < ex.square_distance(best) {
            best = i;
        }
    }
    let (u, v, point) = ex.point(best);
    Some(PointOnSurface { u, v, point, distance: point.distance(p) })
}

/// `GeomAPI_ExtremaCurveCurve`
/// (`GeomAPI_ExtremaCurveCurve.hxx:48-190`,
/// `GeomAPI_ExtremaCurveCurve.cxx:27-236`).
///
/// `Init` runs `Extrema_ExtCC` with `Tol = Precision::PConfusion()`
/// (`cxx:100-114`): the explicit-range overload installs its own
/// `U1min/U1max/U2min/U2max`, the two-handle one the curves' own ranges. The
/// result is `myIsDone = myExtCC.IsDone() && myExtCC.NbExt() > 0` plus the
/// index of the smallest `SquareDistance` (`cxx:116-131`). `Points`,
/// `Parameters` and `Distance` answer for the index their caller passes
/// (`cxx:152-236`).
///
/// `NearestPoints` / `LowerDistance*` (`cxx:189-212`) and `Total*`
/// (`cxx:228-479`) are available; `TotalPerform` needs the two curve
/// references because this port does not retain `myC1`/`myC2` adaptors.
pub struct ExtremaCurveCurve {
    /// The `myExtCC` solution vector. `Extrema_ExtCC` keeps its solutions in
    /// the order its `Perform` produced them; `myIndex` only records *which*
    /// one is the smallest, it does not reorder them.
    extrema: Vec<ExtremaPair>,
    /// `myIsDone` (`cxx:115`).
    is_done: bool,
    /// `myIndex` (`cxx:120`), 1-based; `0` while `!myIsDone`.
    index: i32,
    /// `myExtCC.IsParallel()` retained for `TotalPerform` (`cxx:297`, `:319`).
    is_parallel: bool,
    /// `myTotalExt` (`hxx`): `TotalPerform` has been run.
    total_ext: bool,
    /// `myIsInfinite` (`hxx`).
    is_infinite: bool,
    /// `myTotalPoints[0..1]` (`hxx`).
    total_points: [GpPnt; 2],
    /// `myTotalPars[0..1]` (`hxx`).
    total_pars: [f64; 2],
    /// `myTotalDist` (`hxx`).
    total_dist: f64,
}

impl ExtremaCurveCurve {
    /// `GeomAPI_ExtremaCurveCurve(C1, C2)` (`cxx:42-46`): the two curves' own
    /// ranges (`cxx:63-93`).
    pub fn new(c1: &dyn Curve, c2: &dyn Curve) -> Self {
        let (extrema, is_parallel) = crate::extrema_cc::curve_curve_extrema_all_range_ex(
            c1,
            c2,
            c1.first_parameter(),
            c1.last_parameter(),
            c2.first_parameter(),
            c2.last_parameter(),
        );
        Self::from_solutions(extrema, is_parallel)
    }

    /// `GeomAPI_ExtremaCurveCurve(C1, C2, U1min, U1max, U2min, U2max)`
    /// (`cxx:48-57`) -> `Init(C1, C2, U1min, U1max, U2min, U2max)`
    /// (`cxx:96-131`).
    pub fn with_ranges(
        c1: &dyn Curve,
        c2: &dyn Curve,
        u1min: f64,
        u1max: f64,
        u2min: f64,
        u2max: f64,
    ) -> Self {
        let (extrema, is_parallel) = crate::extrema_cc::curve_curve_extrema_all_range_ex(
            c1, c2, u1min, u1max, u2min, u2max,
        );
        Self::from_solutions(extrema, is_parallel)
    }

    /// `cxx:115-131`: `myIsDone` and `myIndex`.
    fn from_solutions(extrema: Vec<ExtremaPair>, is_parallel: bool) -> Self {
        let is_done = !extrema.is_empty();
        let mut index = 0;
        if is_done {
            let mut dist2_min = extrema[0].distance * extrema[0].distance;
            index = 1;
            for (i, e) in extrema.iter().enumerate().skip(1) {
                let dist2 = e.distance * e.distance;
                if dist2 < dist2_min {
                    dist2_min = dist2;
                    index = i as i32 + 1;
                }
            }
        }
        Self {
            extrema,
            is_done,
            index,
            is_parallel,
            total_ext: false,
            is_infinite: false,
            total_points: [GpPnt::zero(), GpPnt::zero()],
            total_pars: [0.0, 0.0],
            total_dist: 0.0,
        }
    }

    /// `NbExtrema()` (`cxx:136-148`): `myExtCC.NbExt()` while done, else `0`.
    pub fn nb_extrema(&self) -> i32 {
        if self.is_done {
            self.extrema.len() as i32
        } else {
            0
        }
    }

    /// `myIndex`: the 1-based index of the smallest distance, `0` when not
    /// done.
    pub fn index(&self) -> i32 {
        self.index
    }

    /// `Points(Index, P1, P2)` (`cxx:152-165`).
    pub fn points(&self, index: i32) -> (GpPnt, GpPnt) {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaCurveCurve::Points: Standard_OutOfRange"
        );
        let e = &self.extrema[index as usize - 1];
        (e.p1, e.p2)
    }

    /// `Parameters(Index, U1, U2)` (`cxx:170-185`).
    pub fn parameters(&self, index: i32) -> (f64, f64) {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaCurveCurve::Parameters: Standard_OutOfRange"
        );
        let e = &self.extrema[index as usize - 1];
        (e.u1, e.u2)
    }

    /// `Distance(Index)` (`cxx:190-203`).
    pub fn distance(&self, index: i32) -> f64 {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaCurveCurve::Distance: Standard_OutOfRange"
        );
        self.extrema[index as usize - 1].distance
    }

    /// `NearestPoints(P1, P2)` (`cxx:189-194`).
    pub fn nearest_points(&self) -> (GpPnt, GpPnt) {
        assert!(
            self.is_done,
            "GeomAPI_ExtremaCurveCurve::NearestPoints: StdFail_NotDone"
        );
        self.points(self.index)
    }

    /// `TotalNearestPoints` (`cxx:228-247`): runs [`Self::total_perform`] once.
    /// Returns `None` when `myIsInfinite` (`cxx:238-241`).
    pub fn total_nearest_points(
        &mut self,
        c1: &dyn Curve,
        c2: &dyn Curve,
    ) -> Option<(GpPnt, GpPnt)> {
        if !self.total_ext {
            self.total_perform(c1, c2);
            self.total_ext = true;
        }
        if self.is_infinite {
            return None;
        }
        Some((self.total_points[0], self.total_points[1]))
    }

    /// `TotalPerform` (`cxx:281-479`).
    pub fn total_perform(&mut self, c1: &dyn Curve, c2: &dyn Curve) {
        use occt_core::precision::{Precision, CONFUSION};

        let u11 = c1.first_parameter();
        let u12 = c1.last_parameter();
        let u21 = c2.first_parameter();
        let u22 = c2.last_parameter();

        let infinite = Precision::is_infinite(u11)
            && Precision::is_infinite(u12)
            && Precision::is_infinite(u21)
            && Precision::is_infinite(u22);

        self.is_infinite = false;

        // `if (infinite && myExtCC.IsParallel())` (`cxx:297-308`).
        if infinite && self.is_parallel {
            self.is_infinite = true;
            let pon_c1 = c1.d0(0.0);
            if let Some(proj) = project_point_on_curve(c2, &pon_c1, CONFUSION) {
                self.total_dist = proj.distance;
            }
            return;
        }

        self.total_dist = f64::MAX;

        // `if (myIsDone && !myExtCC.IsParallel())` (`cxx:319-332`).
        if self.is_done && !self.is_parallel {
            let (p1, p2) = self.points(self.index);
            let (par1, par2) = self.parameters(self.index);
            self.total_points = [p1, p2];
            self.total_pars = [par1, par2];
            self.total_dist = self.distance(self.index);
            if self.total_dist <= CONFUSION {
                return;
            }
        }

        let p11 = c1.d0(u11);
        let p12 = c1.d0(u12);
        let p21 = c2.d0(u21);
        let p22 = c2.d0(u22);
        let d11 = p11.square_distance(&p21);
        let d12 = p11.square_distance(&p22);
        let d21 = p12.square_distance(&p21);
        let d22 = p12.square_distance(&p22);

        // OCCT keeps `aTotalDist2` from the initial `myTotalDist` (`cxx:330`).
        let a_total_dist2 = self.total_dist * self.total_dist;
        if a_total_dist2 > d11 {
            self.total_dist = d11.sqrt();
            self.total_points = [p11, p21];
            self.total_pars = [u11, u21];
            if self.total_dist <= CONFUSION {
                return;
            }
        }
        if a_total_dist2 > d12 {
            self.total_dist = d12.sqrt();
            self.total_points = [p11, p22];
            self.total_pars = [u11, u22];
            if self.total_dist <= CONFUSION {
                return;
            }
        }
        if a_total_dist2 > d21 {
            self.total_dist = d21.sqrt();
            self.total_points = [p12, p21];
            self.total_pars = [u12, u21];
            if self.total_dist <= CONFUSION {
                return;
            }
        }
        if a_total_dist2 > d22 {
            self.total_dist = d22.sqrt();
            self.total_points = [p12, p22];
            self.total_pars = [u12, u22];
            if self.total_dist <= CONFUSION {
                return;
            }
        }

        if !Precision::is_infinite(u11) {
            if let Some(proj) =
                crate::extrema_pc::point_curve_extrema_range(c2, &p11, u21, u22)
            {
                if self.total_dist > proj.distance {
                    self.total_dist = proj.distance;
                    self.total_points = [p11, proj.p2];
                    self.total_pars = [u11, proj.u1];
                    if self.total_dist <= CONFUSION {
                        return;
                    }
                }
            }
        }
        if !Precision::is_infinite(u12) {
            if let Some(proj) =
                crate::extrema_pc::point_curve_extrema_range(c2, &p12, u21, u22)
            {
                if self.total_dist > proj.distance {
                    self.total_dist = proj.distance;
                    self.total_points = [p12, proj.p2];
                    self.total_pars = [u12, proj.u1];
                    if self.total_dist <= CONFUSION {
                        return;
                    }
                }
            }
        }
        if !Precision::is_infinite(u21) {
            if let Some(proj) =
                crate::extrema_pc::point_curve_extrema_range(c1, &p21, u11, u12)
            {
                if self.total_dist > proj.distance {
                    self.total_dist = proj.distance;
                    self.total_points = [proj.p2, p21];
                    self.total_pars = [proj.u1, u21];
                    if self.total_dist <= CONFUSION {
                        return;
                    }
                }
            }
        }
        if !Precision::is_infinite(u22) {
            if let Some(proj) =
                crate::extrema_pc::point_curve_extrema_range(c1, &p22, u11, u12)
            {
                if self.total_dist > proj.distance {
                    self.total_dist = proj.distance;
                    self.total_points = [proj.p2, p22];
                    self.total_pars = [proj.u1, u22];
                }
            }
        }
    }
}

/// One `Extrema_ExtCS` solution: the curve parameter, the surface parameters
/// and the two points (`Extrema_POnCurv` / `Extrema_POnSurf`).
#[derive(Debug, Clone, Copy, Default)]
struct ExtremaCurveSurfacePair {
    /// `Extrema_POnCurv::Parameter()`.
    w: f64,
    /// `Extrema_POnSurf::Parameter(U, V)`.
    u: f64,
    /// `Extrema_POnSurf::Parameter(U, V)`.
    v: f64,
    /// `Extrema_POnCurv::Value()`.
    p_curve: GpPnt,
    /// `Extrema_POnSurf::Value()`.
    p_surf: GpPnt,
    /// `sqrt(myExtCS.SquareDistance(Index))`.
    distance: f64,
}

/// `GeomAPI_ExtremaCurveSurface`
/// (`GeomAPI_ExtremaCurveSurface.hxx:54-167`,
/// `GeomAPI_ExtremaCurveSurface.cxx:29-227`).
///
/// `Init` runs `Extrema_ExtCS` with `Tol = Precision::PConfusion()`
/// (`cxx:65-68`): the two-argument overload takes the curve's own range, the
/// explicit-range one installs `[Wmin, Wmax]` on the curve adaptor and
/// `[Umin, Umax] x [Vmin, Vmax]` on the surface adaptor before `Initialize` /
/// `Perform` (`cxx:103-107`). The result is
/// `myIsDone = myExtCS.IsDone() && (myExtCS.IsParallel() || myExtCS.NbExt() > 0)`
/// plus the index of the smallest `SquareDistance` (`cxx:69-87`).
/// `Points`, `Parameters` and `Distance` answer for the index their caller
/// passes (`cxx:146-182`).
///
/// Like [`ExtremaCurveCurve`], the port extracts the solutions eagerly instead
/// of retaining a `myExtCS`: the adaptors' `&dyn` borrows cannot outlive the
/// call. `Extrema()` (`hxx:161`) therefore has no counterpart here.
pub struct ExtremaCurveSurface {
    /// `myExtCS` solution vector, in the order `Perform` produced it.
    extrema: Vec<ExtremaCurveSurfacePair>,
    /// `myIsDone` (`cxx:69` / `cxx:109`).
    is_done: bool,
    /// `myIndex` (`cxx:74` / `cxx:114`), 1-based; `0` while `!myIsDone`.
    index: i32,
    /// `myExtCS.IsDone()` (`cxx:69`), kept because `IsParallel()` (hxx:142)
    /// answers from `myExtCS` rather than from `myIsDone`.
    ext_cs_done: bool,
    /// `myExtCS.IsParallel()` (`cxx:69`).
    is_parallel: bool,
}

impl ExtremaCurveSurface {
    /// `GeomAPI_ExtremaCurveSurface(Curve, Surface)` (`cxx:38-42`) -> `Init`
    /// (`cxx:60-88`).
    pub fn new(c: &dyn Curve, s: &dyn Surface) -> Self {
        Self::from_ext_cs(Self::run(c, s, c.first_parameter(), c.last_parameter(), None))
    }

    /// `GeomAPI_ExtremaCurveSurface(Curve, Surface, Wmin, Wmax, Umin, Umax,
    /// Vmin, Vmax)` (`cxx:45-56`) -> `Init` (`cxx:92-127`).
    #[allow(clippy::too_many_arguments)]
    pub fn with_ranges(
        c: &dyn Curve,
        s: &dyn Surface,
        wmin: f64,
        wmax: f64,
        umin: f64,
        umax: f64,
        vmin: f64,
        vmax: f64,
    ) -> Self {
        Self::from_ext_cs(Self::run(
            c,
            s,
            wmin,
            wmax,
            Some((umin, umax, vmin, vmax)),
        ))
    }

    /// `Init(Curve, Surface)` (`cxx:60-88`).
    pub fn init(&mut self, c: &dyn Curve, s: &dyn Surface) {
        *self = Self::new(c, s);
    }

    /// `Init(Curve, Surface, Wmin, Wmax, Umin, Umax, Vmin, Vmax)`
    /// (`cxx:92-127`).
    #[allow(clippy::too_many_arguments)]
    pub fn init_with_ranges(
        &mut self,
        c: &dyn Curve,
        s: &dyn Surface,
        wmin: f64,
        wmax: f64,
        umin: f64,
        umax: f64,
        vmin: f64,
        vmax: f64,
    ) {
        *self = Self::with_ranges(c, s, wmin, wmax, umin, umax, vmin, vmax);
    }

    /// The `GeomAdaptor_Curve` / `GeomAdaptor_Surface` construction plus
    /// `Initialize` / `Perform` of `cxx:62-68` and `cxx:104-108`.
    fn run<'a>(
        c: &dyn Curve,
        s: &'a dyn Surface,
        wmin: f64,
        wmax: f64,
        surf_range: Option<(f64, f64, f64, f64)>,
    ) -> crate::extrema_cs::ExtCS<'a> {
        let mut ext_cs = crate::extrema_cs::ExtCS::new();
        match surf_range {
            Some((umin, umax, vmin, vmax)) => {
                ext_cs.initialize_range(s, umin, umax, vmin, vmax, PCONFUSION, PCONFUSION);
            }
            None => ext_cs.initialize(s, PCONFUSION, PCONFUSION),
        }
        ext_cs.perform(c, wmin, wmax);
        ext_cs
    }

    /// `cxx:69-87` / `cxx:109-126`: `myIsDone`, `myIndex` and the solutions.
    fn from_ext_cs(ext_cs: crate::extrema_cs::ExtCS<'_>) -> Self {
        let ext_cs_done = ext_cs.is_done();
        let is_parallel = if ext_cs_done {
            ext_cs.is_parallel()
        } else {
            false
        };
        let nb = if ext_cs_done { ext_cs.nb_ext() } else { 0 };
        let is_done = ext_cs_done && (is_parallel || nb > 0);

        let mut extrema = Vec::with_capacity(nb);
        let mut index = 0i32;
        if is_done {
            for i in 1..=nb {
                let (pc, ps) = ext_cs.points(i);
                let (u, v) = ps.parameter();
                extrema.push(ExtremaCurveSurfacePair {
                    w: pc.parameter(),
                    u,
                    v,
                    p_curve: *pc.value(),
                    p_surf: ps.value(),
                    distance: ext_cs.square_distance(i).sqrt(),
                });
            }
            // `myIndex` is the first solution of the smallest distance
            // (`cxx:75-86`).
            index = 1;
            let mut dist2_min = ext_cs.square_distance(1);
            for i in 2..=nb {
                let dist2 = ext_cs.square_distance(i);
                if dist2 < dist2_min {
                    dist2_min = dist2;
                    index = i as i32;
                }
            }
        }

        Self {
            extrema,
            is_done,
            index,
            ext_cs_done,
            is_parallel,
        }
    }

    /// `NbExtrema()` (`cxx:132-143`): `myExtCS.NbExt()` while done, else `0`.
    pub fn nb_extrema(&self) -> i32 {
        if self.is_done {
            self.extrema.len() as i32
        } else {
            0
        }
    }

    /// `myIndex`: the 1-based index of the smallest distance, `0` when not
    /// done.
    pub fn index(&self) -> i32 {
        self.index
    }

    /// `IsParallel()` (`hxx:142`): `myExtCS.IsParallel()`, which raises
    /// `StdFail_NotDone` when `myExtCS` is not done.
    pub fn is_parallel(&self) -> bool {
        assert!(
            self.ext_cs_done,
            "Extrema_ExtCS::IsParallel: StdFail_NotDone"
        );
        self.is_parallel
    }

    /// `Points(Index, P1, P2)` (`cxx:146-155`): `P1` on the curve, `P2` on the
    /// surface.
    pub fn points(&self, index: i32) -> (GpPnt, GpPnt) {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaCurveSurface::Points: Standard_OutOfRange"
        );
        let e = &self.extrema[index as usize - 1];
        (e.p_curve, e.p_surf)
    }

    /// `Parameters(Index, W, U, V)` (`cxx:161-171`).
    pub fn parameters(&self, index: i32) -> (f64, f64, f64) {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaCurveSurface::Parameters: Standard_OutOfRange"
        );
        let e = &self.extrema[index as usize - 1];
        (e.w, e.u, e.v)
    }

    /// `Distance(Index)` (`cxx:176-182`): `sqrt(myExtCS.SquareDistance(Index))`.
    pub fn distance(&self, index: i32) -> f64 {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaCurveSurface::Distance: Standard_OutOfRange"
        );
        self.extrema[index as usize - 1].distance
    }

    /// `NearestPoints(PC, PS)` (`cxx:187-192`): `Points(myIndex, PC, PS)`.
    pub fn nearest_points(&self) -> (GpPnt, GpPnt) {
        assert!(
            self.is_done,
            "GeomAPI_ExtremaCurveSurface::NearestPoints: StdFail_NotDone"
        );
        self.points(self.index)
    }

    /// `LowerDistanceParameters(W, U, V)` (`cxx:196-200`):
    /// `Parameters(myIndex, W, U, V)`.
    pub fn lower_distance_parameters(&self) -> (f64, f64, f64) {
        assert!(
            self.is_done,
            "GeomAPI_ExtremaCurveSurface::LowerDistanceParameters: StdFail_NotDone"
        );
        self.parameters(self.index)
    }

    /// `LowerDistance()` (`cxx:204-209`):
    /// `sqrt(myExtCS.SquareDistance(myIndex))`.
    pub fn lower_distance(&self) -> f64 {
        assert!(
            self.is_done,
            "GeomAPI_ExtremaCurveSurface::LowerDistance: StdFail_NotDone"
        );
        self.extrema[self.index as usize - 1].distance
    }
}

/// `GeomAPI_ExtremaSurfaceSurface`
/// (`GeomAPI_ExtremaSurfaceSurface.hxx:49-182`,
/// `GeomAPI_ExtremaSurfaceSurface.cxx:26-243`).
///
/// `Init` runs `Extrema_ExtSS(TheSurface1, TheSurface2, Tol, Tol)` with
/// `Tol = Precision::PConfusion()` (`cxx:60-69`) and then keeps the index of
/// the smallest `SquareDistance` in `myIndex` (`cxx:75-89`). `NearestPoints`
/// (`cxx:202-208`), `LowerDistanceParameters` (`cxx:210-221`) and
/// `LowerDistance` (`cxx:223-231`) all read that index; `Points`, `Parameters`
/// and `Distance` answer for the index their caller passes (`cxx:162-200`).
///
/// UNPORTED overloads: the 10-argument `Init` (`cxx:93-145`) and its
/// constructor (`cxx:43-56`), which take explicit parameter windows instead of
/// the adaptor's own; no consumer in this port uses them.
pub struct ExtremaSurfaceSurface {
    /// `myExtSS`.
    ext_ss: ExtremaExtSS,
    /// `myIsDone`: `myExtSS.IsDone() && (myExtSS.NbExt() > 0)` (`cxx:68`).
    is_done: bool,
    /// `myIndex`: the index of the smallest `SquareDistance` (`cxx:79-88`);
    /// `0` while `!myIsDone`, as in the cxx default constructor (`cxx:29-30`).
    index: i32,
}

impl ExtremaSurfaceSurface {
    /// `GeomAPI_ExtremaSurfaceSurface(S1, S2)` (`cxx:37-40`) -> `Init`.
    pub fn new(s1: &dyn Surface, s2: &dyn Surface) -> Self {
        let ext_ss = ExtremaExtSS::new(
            s1,
            s2,
            occt_core::precision::PCONFUSION,
            occt_core::precision::PCONFUSION,
        );
        let is_done = ext_ss.is_done() && (ext_ss.nb_ext() > 0);
        let mut index = 0;
        if is_done {
            // evaluate the lower distance and its index (cxx:75-89)
            let mut dist2_min = ext_ss.square_distance(1);
            index = 1;
            for i in 2..=ext_ss.nb_ext() as i32 {
                let dist2 = ext_ss.square_distance(i);
                if dist2 < dist2_min {
                    dist2_min = dist2;
                    index = i;
                }
            }
        }
        ExtremaSurfaceSurface {
            ext_ss,
            is_done,
            index,
        }
    }

    /// `NbExtrema()` (`cxx:147-157`): `myExtSS.NbExt()` while done, else `0`.
    pub fn nb_extrema(&self) -> i32 {
        if self.is_done {
            self.ext_ss.nb_ext() as i32
        } else {
            0
        }
    }

    /// `IsParallel()` (`hxx:150`).
    pub fn is_parallel(&self) -> bool {
        self.ext_ss.is_parallel()
    }

    /// `Points(Index, P1, P2)` (`cxx:162-172`).
    pub fn points(&self, index: i32) -> (GpPnt, GpPnt) {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaSurfaceSurface::Points: Standard_OutOfRange"
        );
        let (ps1, ps2) = self.ext_ss.points(index);
        (ps1.value(), ps2.value())
    }

    /// `Parameters(Index, U1, V1, U2, V2)` (`cxx:174-190`).
    pub fn parameters(&self, index: i32) -> (f64, f64, f64, f64) {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaSurfaceSurface::Parameters: Standard_OutOfRange"
        );
        let (ps1, ps2) = self.ext_ss.points(index);
        let (u1, v1) = ps1.parameter();
        let (u2, v2) = ps2.parameter();
        (u1, v1, u2, v2)
    }

    /// `Distance(Index)` (`cxx:192-200`):
    /// `sqrt(myExtSS.SquareDistance(Index))`.
    pub fn distance(&self, index: i32) -> f64 {
        assert!(
            index >= 1 && index <= self.nb_extrema(),
            "GeomAPI_ExtremaSurfaceSurface::Distance: Standard_OutOfRange"
        );
        self.ext_ss.square_distance(index).sqrt()
    }

    /// `NearestPoints(P1, P2)` (`cxx:202-208`): `Points(myIndex, P1, P2)`.
    ///
    /// `StdFail_NotDone` when `!myIsDone` (`cxx:206`); on the parallel-plane
    /// arm the recorded index has no points and `Extrema_ExtSS::Points`
    /// (`Extrema_ExtSS.cxx:292-300`) raises `Standard_OutOfRange`.
    pub fn nearest_points(&self) -> (GpPnt, GpPnt) {
        assert!(
            self.is_done,
            "GeomAPI_ExtremaSurfaceSurface::NearestPoints: StdFail_NotDone"
        );
        self.points(self.index)
    }

    /// `LowerDistanceParameters(U1, V1, U2, V2)` (`cxx:210-221`):
    /// `Parameters(myIndex, ...)`.
    pub fn lower_distance_parameters(&self) -> (f64, f64, f64, f64) {
        assert!(
            self.is_done,
            "GeomAPI_ExtremaSurfaceSurface::LowerDistanceParameters: StdFail_NotDone"
        );
        self.parameters(self.index)
    }

    /// `LowerDistance()` (`cxx:223-231`):
    /// `sqrt(myExtSS.SquareDistance(myIndex))`.
    pub fn lower_distance(&self) -> f64 {
        assert!(
            self.is_done,
            "GeomAPI_ExtremaSurfaceSurface::LowerDistance: StdFail_NotDone"
        );
        self.ext_ss.square_distance(self.index).sqrt()
    }

    /// `Extrema()` (`hxx:176`): the algorithmic object from `Extrema`.
    pub fn extrema(&self) -> &ExtremaExtSS {
        &self.ext_ss
    }
}

/// Distance from point `p` to the nearest point on curve `c`.
pub fn distance_point_curve(c: &dyn Curve, p: &GpPnt) -> f64 {
    project_point_on_curve(c, p, 1e-7).map_or(f64::INFINITY, |pc| pc.distance)
}

/// Distance from point `p` to the nearest point on surface `s`.
pub fn distance_point_surface(s: &dyn Surface, p: &GpPnt) -> f64 {
    project_point_on_surface(s, p, 1e-7).map_or(f64::INFINITY, |ps| ps.distance)
}

/// Unit tangent vector of `c` at `u` (from `d1`, normalized).
pub fn tangent_at(c: &dyn Curve, u: f64) -> GpVec {
    let (_, v) = c.d1(u);
    v.normalized()
}

// 2026-12-05: `curve_bounding_box` (sampling envelope over a clamped `[-1, 1]`
// proxy window) and `pcurve_of_curve_on_surface` (per-sample projection) were
// removed. Neither exists in OCCT: the curve box is
// `GeomBndLib_Curve::Box(U1, U2, Tol)`, already ported as
// `crate::geom_bnd_lib::curve3d::box_curve` (analytic conic/spline arms, exact
// `Bnd_Box` open/closed flags); the p-curve is
// `BRepTools_CurveOnSurface` / `ProjLib_ProjectedCurve`. Both helpers had zero
// production callers.

// --- internals -------------------------------------------------------------

/// `ProjLib_Plane::Project` overloads (`ProjLib_Plane.cxx:99-169`): the exact
/// projection of an elementary curve onto a plane. `None` is the arm the
/// OCCT dispatch skips (`Project(ProjLib_Projector&, C)` breaking for
/// `GeomAbs_BSplineCurve` / `GeomAbs_BezierCurve` / `GeomAbs_OtherCurve`,
/// `ProjLib_ProjectedCurve.cxx:262-268`).
///
/// `ProjLib_Plane::EvalPnt2d` / `EvalDir2d` are
/// [`projlib::eval_pln_pnt2d`] / [`projlib::eval_pln_dir2d`].
fn proj_lib_plane_project(c: &dyn Curve, pln: &GpPln) -> Option<Arc<dyn Curve2d>> {
    // `void ProjLib_Plane::Project(const gp_Lin& L)` (`cxx:101-106`).
    if let Some(l) = c.gp_line() {
        let p = projlib::eval_pln_pnt2d(pln, &l.location());
        let (dx, dy) = projlib::eval_pln_dir2d(pln, &l.direction());
        let d = GpDir2d::new(dx, dy).ok()?;
        return Some(Arc::new(Geom2dLine::new(GpAx2d::new(p, d))));
    }
    // `Project(const gp_Circ& C)` (`cxx:110-123`).
    if let Some(cc) = c.gp_circ() {
        let _p = projlib::eval_pln_pnt2d(pln, &cc.location());
        let ax = ax22d_on_plane(pln, &cc.position())?;
        return Some(Arc::new(Geom2dCircle::new(
            occt_core::gp::GpCirc2d::new(ax, cc.radius()),
        )));
    }
    // `Project(const gp_Elips& E)` (`cxx:127-139`).
    if let Some(e) = c.gp_ellipse() {
        let ax = ax22d_on_plane(pln, e.position())?;
        return Some(Arc::new(Geom2dEllipse::new(
            occt_core::gp::GpElips2d::new(ax, e.major_radius, e.minor_radius),
        )));
    }
    // `Project(const gp_Parab& P)` (`cxx:143-153`).
    if let Some(p) = c.gp_parabola() {
        let ax = ax22d_on_plane(pln, p.position())?;
        return Some(Arc::new(Geom2dParabola::new(occt_core::gp::GpParab2d::new(
            ax, p.focal,
        ))));
    }
    // `Project(const gp_Hypr& H)` (`cxx:157-168`).
    if let Some(h) = c.gp_hyperbola() {
        let ax = ax22d_on_plane(pln, h.position())?;
        return Some(Arc::new(Geom2dHyperbola::new(
            occt_core::gp::GpHypr2d::new(ax, h.major_radius, h.minor_radius),
        )));
    }
    None
}

/// `gp_Ax22d Ax(EvalPnt2d(C.Location(), myPlane),
/// EvalDir2d(C.Position().XDirection(), myPlane),
/// EvalDir2d(C.Position().YDirection(), myPlane))` (`ProjLib_Plane.cxx:116-119`).
fn ax22d_on_plane(pln: &GpPln, pos: &occt_core::gp::GpAx2) -> Option<GpAx22d> {
    let p = projlib::eval_pln_pnt2d(pln, &pos.location());
    let (xx, xy) = projlib::eval_pln_dir2d(pln, pos.x_direction());
    let (yx, yy) = projlib::eval_pln_dir2d(pln, pos.y_direction());
    let x2d = GpDir2d::new(xx, xy).ok()?;
    let y2d = GpDir2d::new(yx, yy).ok()?;
    GpAx22d::new(p, x2d, y2d).ok()
}

/// `GeomAPI::To2d(const Handle(Geom_Curve)& C, const gp_Pln& P)`
/// (`GeomAPI.cxx:37-52`).
///
/// The projection runs through `ProjLib_ProjectedCurve(S = Geom_Plane(P), C)`:
/// `Perform` dispatches `GeomAbs_Plane` to `ProjLib_Plane` + `Project`
/// (`ProjLib_ProjectedCurve.cxx:391-396`); when that leaves the result not done
/// for a B-spline / Bezier curve, the analytic arm
/// `ProjLib_ComputeApprox::Perform` projects the poles exactly
/// (`ProjLib_ComputeApprox.cxx:1197-1253`). GeomAPI keeps the result only for
/// `GetType() != GeomAbs_OffsetCurve && != GeomAbs_OtherCurve` (`cxx:46-49`).
///
/// UNPORTED arm: the general approximation
/// (`ProjLib_ComputeApprox::Perform`'s `ProjLib_Function` branch,
/// `ProjLib_ComputeApprox.cxx:1254+`) for a non-elementary curve on a plane.
/// Not reachable from `ShapeFix_Wire::RemoveLoop`, whose `To2d` input is always
/// the B-spline that `GeomConvert_CompCurveToBSplineCurve` produced.
pub fn to_2d(c: &dyn Curve, pln: &GpPln) -> Option<Arc<dyn Curve2d>> {
    if let Some(c2d) = proj_lib_plane_project(c, pln) {
        return Some(c2d);
    }
    // `if (CType == GeomAbs_BSplineCurve && SType == GeomAbs_Plane)`
    // (`ProjLib_ComputeApprox.cxx:1197-1227`): project every pole, keep the
    // knots, multiplicities, degree, weights and the periodicity flag.
    if let (Some(poles), Some(degree), Some(knots)) =
        (c.bspline_poles(), c.nurbs_degree(), c.bspline_knots())
    {
        let xs: Vec<f64> = poles.iter().map(|p| projlib::eval_pln_pnt2d(pln, p).x()).collect();
        let ys: Vec<f64> = poles.iter().map(|p| projlib::eval_pln_pnt2d(pln, p).y()).collect();
        let weights = c.bspline_weights().map(|w| w.to_vec());
        let bs = Geom2dBSplineCurve::from_flat(
            xs,
            ys,
            weights,
            knots.to_vec(),
            degree,
            // `myResult.SetPeriodic()` (`ProjLib_ProjectedCurve.cxx:781-784`).
            c.is_periodic(),
        )
        .ok()?;
        return Some(Arc::new(bs));
    }
    // `else if (CType == GeomAbs_BezierCurve && SType == GeomAbs_Plane)`
    // (`ProjLib_ComputeApprox.cxx:1229-1253`).
    if let Some(poles) = c.bezier_poles() {
        let poles2d: Vec<GpPnt2d> = poles.iter().map(|p| projlib::eval_pln_pnt2d(pln, p)).collect();
        let bez = Geom2dBezierCurve::new(poles2d).ok()?;
        return Some(Arc::new(bez));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::circle::GeomCircle;
    use crate::plane::GeomPlane;
    use occt_core::gp::{GpAx2, GpAx3, GpCirc, GpPln};

    #[test]
    fn project_point_onto_circle() {
        let circle = GeomCircle::new(GpCirc::new(GpAx2::standard(), 1.0));
        let pc = project_point_on_curve(&circle as &dyn Curve, &GpPnt::new(0.0, 2.0, 0.0), 1e-6).unwrap();
        assert!((pc.distance - 1.0).abs() < 1e-6, "distance={}", pc.distance);
        assert!((pc.parameter - std::f64::consts::FRAC_PI_2).abs() < 1e-4, "parameter={}", pc.parameter);
        assert!(pc.point.distance(&GpPnt::new(0.0, 1.0, 0.0)) < 1e-6);
    }

    #[test]
    fn project_point_onto_plane() {
        let plane = GeomPlane::new(GpPln::new(GpAx3::standard()));
        let ps = project_point_on_surface(&plane as &dyn Surface, &GpPnt::new(0.5, 0.5, 1.0), 1e-6).unwrap();
        assert!((ps.distance - 1.0).abs() < 1e-6, "distance={}", ps.distance);
        assert!(ps.point.distance(&GpPnt::new(0.5, 0.5, 0.0)) < 1e-6);
        // Far point on the unbounded plane forces window expansion.
        let ps2 = project_point_on_surface(&plane as &dyn Surface, &GpPnt::new(10.0, 10.0, 1.0), 1e-6).unwrap();
        assert!((ps2.distance - 1.0).abs() < 1e-6, "distance={}", ps2.distance);
        assert!(ps2.point.distance(&GpPnt::new(10.0, 10.0, 0.0)) < 1e-6);
    }

    #[test]
    fn distance_and_tangent() {
        let circle = GeomCircle::new(GpCirc::new(GpAx2::standard(), 1.0));
        let d = distance_point_curve(&circle as &dyn Curve, &GpPnt::new(3.0, 0.0, 0.0));
        assert!((d - 2.0).abs() < 1e-6, "d={d}");
        let t = tangent_at(&circle as &dyn Curve, 0.0);
        assert!(t.subtracted(&GpVec::new(0.0, 1.0, 0.0)).magnitude() < 1e-6, "tangent={t:?}");
    }

    #[test]
    fn curve_box_matches_geom_bnd_lib() {
        // The curve box is `GeomBndLib_Curve::Box(U1, U2, Tol)` -- the analytic
        // Circle arm (`GeomBndLib_Circle::Box`), not a sampling envelope.
        let circle = GeomCircle::new(GpCirc::new(GpAx2::standard(), 1.0));
        let b = crate::geom_bnd_lib::curve3d::box_curve(
            &circle as &dyn Curve,
            0.0,
            std::f64::consts::TAU,
            0.0,
        );
        let (xmin, xmax, ymin, ymax, zmin, zmax) = b.get().expect("circle box");
        assert!((xmin + 1.0).abs() < 1e-9 && (xmax - 1.0).abs() < 1e-9, "x {xmin} {xmax}");
        assert!((ymin + 1.0).abs() < 1e-9 && (ymax - 1.0).abs() < 1e-9, "y {ymin} {ymax}");
        assert!(zmin.abs() < 1e-9 && zmax.abs() < 1e-9, "z {zmin} {zmax}");
    }
}
