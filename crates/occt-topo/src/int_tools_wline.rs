//! Walking-line helpers. Source: `IntTools_WLineTool.cxx`.
//!
//! `NotUseSurfacesForApprox` reports whether a walking-line segment starts or
//! ends in a degenerated zone of either face, in which case surface normals
//! must not drive the 3D approximation.
//!
//! `DecompositionOfWLine` splits a walking line at periodic-boundary crossings
//! so each piece stays in one period of each surface.

use std::sync::Arc;

use occt_core::bnd::{BndBox, BndBox2d};
use occt_core::gp::{GpPnt, GpPnt2d, GpVec2d};
use occt_core::precision::{ANGULAR, PCONFUSION, RESOLUTION};
use occt_geom::Surface;

use crate::brep_adaptor_curve2d::Curve2dAdaptor;
use crate::brep_tool::BRepTool;
use crate::intpatch::IntersectionCurve;
use crate::intpatch_line::IntPatchLine;
use crate::shape::Face;

#[path = "int_tools_wline_decomp.rs"]
mod decomp;
pub use decomp::decomposition_of_wline;

#[path = "int_tools_wline/patch_point.rs"]
mod patch_point;
pub use patch_point::{arc_id, ArcId, PatchPoint, TransType};

#[path = "int_tools_wline/periodic.rs"]
mod periodic;
pub use periodic::{u_period, v_period};

/// One point of a walking line (`IntSurf_PntOn2S`).
#[derive(Debug, Clone, Copy)]
pub struct PntOn2S {
    /// 3D intersection point.
    pub p: GpPnt,
    /// Parameters on surface 1.
    pub u1: f64,
    pub v1: f64,
    /// Parameters on surface 2.
    pub u2: f64,
    pub v2: f64,
}

impl PntOn2S {
    /// 3D value (`IntSurf_PntOn2S::Value`).
    pub fn value(&self) -> GpPnt {
        self.p
    }

    /// `(u1, v1, u2, v2)` (`Parameters`).
    pub fn parameters(&self) -> (f64, f64, f64, f64) {
        (self.u1, self.v1, self.u2, self.v2)
    }

    /// Parameters on surface 1 (`ParametersOnS1`).
    pub fn parameters_on_s1(&self) -> (f64, f64) {
        (self.u1, self.v1)
    }

    /// Parameters on surface 2 (`ParametersOnS2`).
    pub fn parameters_on_s2(&self) -> (f64, f64) {
        (self.u2, self.v2)
    }

    /// `SetValue(onFirst, u, v)` — replace one surface's UV.
    pub fn set_uv_on(&mut self, on_first: bool, u: f64, v: f64) {
        if on_first {
            self.u1 = u;
            self.v1 = v;
        } else {
            self.u2 = u;
            self.v2 = v;
        }
    }

    /// `SetValue(P, u1, v1, u2, v2)`.
    pub fn set_value(&mut self, p: GpPnt, u1: f64, v1: f64, u2: f64, v2: f64) {
        self.p = p;
        self.u1 = u1;
        self.v1 = v1;
        self.u2 = u2;
        self.v2 = v2;
    }

    /// `IntSurf_PntOn2S::SetValue(P)` (`IntSurf_PntOn2S.lxx:26-29`): the 3D
    /// point only, the four parameters are kept.
    pub fn set_point(&mut self, p: GpPnt) {
        self.p = p;
    }

    /// `IntSurf_PntOn2S::SetValue(U1, V1, U2, V2)` (`IntSurf_PntOn2S.lxx:33-39`):
    /// the parameters only, the 3D point is kept.
    pub fn set_parameters(&mut self, u1: f64, v1: f64, u2: f64, v2: f64) {
        self.u1 = u1;
        self.v1 = v1;
        self.u2 = u2;
        self.v2 = v2;
    }

    /// `IntSurf_PntOn2S::IsSame`. `tol2d < 0` compares 3D only.
    pub fn is_same(&self, other: &Self, tol3d: f64, tol2d: f64) -> bool {
        if self.p.square_distance(&other.p) > tol3d * tol3d {
            return false;
        }
        if tol2d < 0.0 {
            return true;
        }
        let d1 = (self.u1 - other.u1).hypot(self.v1 - other.v1);
        if d1 > tol2d {
            return false;
        }
        let d2 = (self.u2 - other.u2).hypot(self.v2 - other.v2);
        d2 <= tol2d
    }
}

/// How an [`WLine`] was created (`IntPatch_WLine::IntPatch_WL*`,
/// `IntPatch_WLine.hxx:43-49`). The constructors start at `IntPatch_WLUnknown`
/// (`IntPatch_WLine.cxx:40`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum WLineWay {
    #[default]
    Unknown,
    ImpImp,
    ImpPrm,
    PrmPrm,
}

/// Walking line (`IntPatch_WLine` / `IntSurf_LineOn2S`).
#[derive(Clone, Default)]
pub struct WLine {
    /// `IntPatch_Line` base state (`tg`, `tS1`/`tS2`, `sit1`/`sit2`, iso flags).
    pub base: IntPatchLine,
    /// Sampled points, 0-based. OCCT `Point(i)` is 1-based.
    pub points: Vec<PntOn2S>,
    /// Vertices on the walking line (`NbVertex` / `Vertex`).
    pub vertices: Vec<PatchPoint>,
    /// `HasFirstPoint` / `HasLastPoint`.
    pub has_first_point: bool,
    pub has_last_point: bool,
    /// `myIndFirst` / `myIndLast`: 1-based vertex indices of the first / last
    /// point (`IntPatch_WLine.cxx:SetFirstPoint` / `SetLastPoint`).
    pub first_index: i32,
    pub last_index: i32,
    /// `myArcOnS1` / `myArcOnS2` (`IntPatch_WLine.hxx:207-208`).
    pub arc_on_s1: Option<Arc<Curve2dAdaptor>>,
    pub arc_on_s2: Option<Arc<Curve2dAdaptor>>,
    /// `myU1Period` / `myV1Period` / `myU2Period` / `myV2Period`
    /// (`IntPatch_WLine.cxx:SetPeriod`).
    pub u1_period: f64,
    pub v1_period: f64,
    pub u2_period: f64,
    pub v2_period: f64,
    /// Creating intersector (`GetCreatingWay`).
    pub creating_way: WLineWay,
    /// `myIsPurgerAllowed` (`IntPatch_WLine.hxx:186-189`), `true` from every
    /// constructor (`IntPatch_WLine.cxx:39`, `:56`, `:70`).
    pub purger_allowed: bool,
}

impl WLine {
    /// Empty walking line.
    pub fn new() -> Self {
        Self {
            base: IntPatchLine::default(),
            points: Vec::new(),
            vertices: Vec::new(),
            has_first_point: false,
            has_last_point: false,
            first_index: 0,
            last_index: 0,
            arc_on_s1: None,
            arc_on_s2: None,
            u1_period: 0.0,
            v1_period: 0.0,
            u2_period: 0.0,
            v2_period: 0.0,
            creating_way: WLineWay::Unknown,
            purger_allowed: true,
        }
    }

    /// `EnablePurging(theIsEnabled)` (`IntPatch_WLine.hxx:186`).
    pub fn enable_purging(&mut self, is_enabled: bool) {
        self.purger_allowed = is_enabled;
    }

    /// `IsPurgingAllowed()` (`IntPatch_WLine.hxx:189`).
    pub fn is_purging_allowed(&self) -> bool {
        self.purger_allowed
    }

    /// `SetFirstPoint(IndFirst)` (`IntPatch_WLine.cxx`).
    pub fn set_first_point(&mut self, ind_first: i32) {
        self.has_first_point = true;
        self.first_index = ind_first;
    }

    /// `SetLastPoint(IndLast)` (`IntPatch_WLine.cxx`).
    pub fn set_last_point(&mut self, ind_last: i32) {
        self.has_last_point = true;
        self.last_index = ind_last;
    }

    /// `FirstPoint()` (`IntPatch_WLine.cxx`).
    pub fn first_point(&self) -> &PatchPoint {
        self.vertex(self.first_index)
    }

    /// `LastPoint()` (`IntPatch_WLine.cxx`).
    pub fn last_point(&self) -> &PatchPoint {
        self.vertex(self.last_index)
    }

    /// `SetArcOnS1(A)` (`IntPatch_WLine.cxx`).
    pub fn set_arc_on_s1(&mut self, a: Arc<Curve2dAdaptor>) {
        self.arc_on_s1 = Some(a);
    }

    /// `SetArcOnS2(A)` (`IntPatch_WLine.cxx`).
    pub fn set_arc_on_s2(&mut self, a: Arc<Curve2dAdaptor>) {
        self.arc_on_s2 = Some(a);
    }

    /// `HasArcOnS1()` (`IntPatch_WLine.cxx`).
    pub fn has_arc_on_s1(&self) -> bool {
        self.arc_on_s1.is_some()
    }

    /// `HasArcOnS2()` (`IntPatch_WLine.cxx`).
    pub fn has_arc_on_s2(&self) -> bool {
        self.arc_on_s2.is_some()
    }

    /// `SetPeriod(pu1, pv1, pu2, pv2)` (`IntPatch_WLine.cxx`).
    pub fn set_period(&mut self, pu1: f64, pv1: f64, pu2: f64, pv2: f64) {
        self.u1_period = pu1;
        self.v1_period = pv1;
        self.u2_period = pu2;
        self.v2_period = pv2;
    }

    /// `NbVertex`.
    pub fn nb_vertex(&self) -> i32 {
        self.vertices.len() as i32
    }

    /// 1-based `Vertex(i)`.
    pub fn vertex(&self, i1: i32) -> &PatchPoint {
        &self.vertices[(i1 as usize).saturating_sub(1)]
    }

    /// 1-based `ChangeValue(i)` of the vertex sequence.
    pub fn vertex_mut(&mut self, i1: i32) -> &mut PatchPoint {
        let i = (i1 as usize).saturating_sub(1);
        &mut self.vertices[i]
    }

    /// `IntPatch_WLine::Replace(Index, Pnt)` (`IntPatch_WLine.cxx`): overwrite
    /// the 1-based vertex `Index`.
    pub fn replace(&mut self, index: i32, p: PatchPoint) {
        let i = (index as usize).saturating_sub(1);
        if i < self.vertices.len() {
            self.vertices[i] = p;
        }
    }

    /// `IntPatch_WLine::AddVertex(Pnt, theIsPrepend)` (`IntPatch_WLine.lxx:21-27`).
    pub fn add_vertex(&mut self, pnt: PatchPoint, prepend: bool) {
        if prepend {
            self.vertices.insert(0, pnt);
        } else {
            self.vertices.push(pnt);
        }
    }

    /// `IntPatch_WLine::ClearVertexes()` (`IntPatch_WLine.lxx:119-122`).
    pub fn clear_vertexes(&mut self) {
        self.vertices.clear();
    }

    /// `IntPatch_WLine::RemoveVertex(theIndex)` (`IntPatch_WLine.lxx:124-129`), 1-based.
    pub fn remove_vertex(&mut self, index: i32) {
        let i = (index as usize).saturating_sub(1);
        if i < self.vertices.len() {
            self.vertices.remove(i);
        }
    }

    /// `IntSurf_LineOn2S::Value(Index, Pnt)` — overwrite 1-based sample.
    pub fn set_point(&mut self, i1: i32, p: PntOn2S) {
        let i = (i1 as usize).saturating_sub(1);
        if i < self.points.len() {
            self.points[i] = p;
        }
    }

    /// `GetCreatingWay`.
    pub fn creating_way(&self) -> WLineWay {
        self.creating_way
    }

    /// `SetCreatingWayInfo`.
    pub fn set_creating_way(&mut self, way: WLineWay) {
        self.creating_way = way;
    }

    /// Number of points (`NbPnts`).
    pub fn nb_pnts(&self) -> i32 {
        self.points.len() as i32
    }

    /// 1-based point access (`Point(i)`).
    pub fn point(&self, i1: i32) -> &PntOn2S {
        &self.points[(i1 as usize).saturating_sub(1)]
    }

    /// 1-based mutable point access.
    pub fn point_mut(&mut self, i1: i32) -> &mut PntOn2S {
        &mut self.points[(i1 as usize).saturating_sub(1)]
    }

    /// Append a point (`IntSurf_LineOn2S::Add`).
    pub fn add(&mut self, p: PntOn2S) {
        self.points.push(p);
    }

    /// `IntSurf_LineOn2S::Clear()` (`LineOn2S.lxx:49-52`): `mySeq.Clear()`.
    pub fn clear(&mut self) {
        self.points.clear();
    }

    /// 1-based `IntSurf_LineOn2S::InsertBefore`.
    pub fn insert_before(&mut self, i1: i32, p: PntOn2S) {
        let i = (i1 as usize).saturating_sub(1).min(self.points.len());
        self.points.insert(i, p);
    }

    /// 1-based `IntSurf_LineOn2S::RemovePoint`.
    pub fn remove_point(&mut self, i1: i32) {
        let i = (i1 as usize).saturating_sub(1);
        if i < self.points.len() {
            self.points.remove(i);
        }
    }

    /// `IntSurf_LineOn2S::IsOutBox(Pxyz)` (`IntSurf_LineOn2S.cxx:78-124`).
    ///
    /// OCCT caches the box in `myBxyz` and invalidates it on `RemovePoint`;
    /// the port recomputes it per call. Every call site here queries the box
    /// while the point set is stable, so the answer is the cached one.
    pub fn is_out_box(&self, p: &GpPnt) -> bool {
        if self.points.is_empty() {
            return false;
        }
        let mut b = BndBox::new();
        for q in &self.points {
            b.add_point(&q.p);
        }
        if let Some((x0, y0, z0, x1, y1, z1)) = b.get() {
            let (dx, dy, dz) = (x1 - x0, y1 - y0, z1 - z0);
            let e = if dx > dy { dx.max(dz) } else { dy.max(dz) };
            b.enlarge(e * 0.01);
        }
        b.is_out(p)
    }

    /// `IntSurf_LineOn2S::IsOutSurf1Box(P1uv)` (`cxx:126-157`).
    pub fn is_out_surf1_box(&self, p: &GpPnt2d) -> bool {
        self.is_out_uv_box(p, true)
    }

    /// `IntSurf_LineOn2S::IsOutSurf2Box(P2uv)` (`cxx:159-190`).
    pub fn is_out_surf2_box(&self, p: &GpPnt2d) -> bool {
        self.is_out_uv_box(p, false)
    }

    /// Shared body of the two UV box queries (`cxx:126-190`).
    fn is_out_uv_box(&self, p: &GpPnt2d, on_first: bool) -> bool {
        if self.points.is_empty() {
            return false;
        }
        let mut b = BndBox2d::new();
        for q in &self.points {
            let (u, v) = if on_first {
                (q.u1, q.v1)
            } else {
                (q.u2, q.v2)
            };
            b.add_point(&GpPnt2d::new(u, v));
        }
        if let Some((u0, v0, u1, v1)) = b.get() {
            let (du, dv) = (u1 - u0, v1 - v0);
            b.enlarge(if du > dv { du * 0.01 } else { dv * 0.01 });
        }
        b.is_out(p)
    }

    /// First/last vertices when none were attached (`ComputeVertexParameters` empty case).
    pub fn ensure_end_vertices(&mut self) {
        if !self.vertices.is_empty() || self.points.is_empty() {
            return;
        }
        let a = self.points[0];
        self.vertices
            .push(PatchPoint::new(a.p, 1.0, a.u1, a.v1, a.u2, a.v2));
        self.has_first_point = true;
        if self.points.len() > 1 {
            let n = self.points.len();
            let b = self.points[n - 1];
            self.vertices
                .push(PatchPoint::new(b.p, n as f64, b.u1, b.v1, b.u2, b.v2));
            self.has_last_point = true;
        }
    }

    /// Build from an `intpatch` intersection curve (3D samples + UV on both faces).
    pub fn from_intersection_curve(ic: &IntersectionCurve) -> Self {
        Self::from_intersection_curve_way(ic, WLineWay::PrmPrm)
    }

    /// `from_intersection_curve` with `IntPatch_WLine::SetCreatingWay`.
    pub fn from_intersection_curve_way(ic: &IntersectionCurve, way: WLineWay) -> Self {
        let n = ic.points.len().min(ic.on_a.len()).min(ic.on_b.len());
        let mut points = Vec::with_capacity(n);
        for i in 0..n {
            points.push(PntOn2S {
                p: ic.points[i],
                u1: ic.on_a[i].0,
                v1: ic.on_a[i].1,
                u2: ic.on_b[i].0,
                v2: ic.on_b[i].1,
            });
        }
        let mut vertices = Vec::new();
        let has_ends = n >= 1;
        if has_ends {
            let a = points[0];
            let b = points[n - 1];
            vertices.push(PatchPoint::new(a.p, 1.0, a.u1, a.v1, a.u2, a.v2));
            if n > 1 {
                vertices.push(PatchPoint::new(
                    b.p,
                    n as f64,
                    b.u1,
                    b.v1,
                    b.u2,
                    b.v2,
                ));
            }
        }
        Self {
            base: IntPatchLine::default(),
            points,
            vertices,
            has_first_point: has_ends,
            has_last_point: has_ends && n > 1,
            first_index: if has_ends { 1 } else { 0 },
            last_index: if has_ends && n > 1 { 2 } else { 1 },
            arc_on_s1: None,
            arc_on_s2: None,
            u1_period: 0.0,
            v1_period: 0.0,
            u2_period: 0.0,
            v2_period: 0.0,
            creating_way: way,
            purger_allowed: true,
        }
    }
}

/// Whether the walking-line ends at `ifprm` / `ilprm` sit in a degenerated
/// zone of `f1` or `f2`. Port of `IntTools_WLineTool::NotUseSurfacesForApprox`.
///
/// `first` / `last` are the `(u1, v1, u2, v2)` parameters of the walking-line
/// points at those indices (`IntSurf_PntOn2S::Parameters`).
pub fn not_use_surfaces_for_approx(
    f1: &Face,
    f2: &Face,
    first: (f64, f64, f64, f64),
    last: (f64, f64, f64, f64),
) -> bool {
    if is_point_in_degenerated_zone(first, f1, f2) {
        return true;
    }
    is_point_in_degenerated_zone(last, f1, f2)
}

/// 1-based walking-line overload used by `MakeCurve`.
pub fn not_use_surfaces_for_approx_wline(
    f1: &Face,
    f2: &Face,
    wl: &WLine,
    ifprm: i32,
    ilprm: i32,
) -> bool {
    if wl.nb_pnts() < 1 || ifprm < 1 || ilprm < 1 {
        return false;
    }
    let n = wl.nb_pnts();
    let i0 = ifprm.min(n);
    let i1 = ilprm.min(n);
    not_use_surfaces_for_approx(f1, f2, wl.point(i0).parameters(), wl.point(i1).parameters())
}

fn is_degenerated_zone(p2d: &GpPnt2d, s: &dyn Surface, i_dir: i32) -> bool {
    let b_flag = true;
    let (us1, us2) = s.u_range();
    let (vs1, vs2) = s.v_range();
    let xm = p2d.x();
    let ym = p2d.y();
    let pm = s.d0(xm, ym);
    let d_x = 1.0e-5;
    let d_y = 1.0e-5;
    let d_d = 1.0e-12;
    if i_dir == 1 {
        let xb = xm;
        let xe = xm;
        let mut yb = ym - d_y;
        if yb < vs1 {
            yb = vs1;
        }
        let mut ye = ym + d_y;
        if ye > vs2 {
            ye = vs2;
        }
        let pb = s.d0(xb, yb);
        let pe = s.d0(xe, ye);
        let d1 = pm.distance(&pb);
        let d2 = pm.distance(&pe);
        if d1 < d_d && d2 < d_d {
            return b_flag;
        }
        return !b_flag;
    } else if i_dir == 2 {
        let yb = ym;
        let ye = ym;
        let mut xb = xm - d_x;
        if xb < us1 {
            xb = us1;
        }
        let mut xe = xm + d_x;
        if xe > us2 {
            xe = us2;
        }
        let pb = s.d0(xb, yb);
        let pe = s.d0(xe, ye);
        let d1 = pm.distance(&pb);
        let d2 = pm.distance(&pe);
        if d1 < d_d && d2 < d_d {
            return b_flag;
        }
        return !b_flag;
    }
    !b_flag
}

pub use occt_geom::approx_same_parameter::{u_resolution, v_resolution};

/// `GeomAdaptor_Surface::UResolution` (`GeomAdaptor_Surface.cxx:1818-1895`).
/// OCCT call site: `IntTools_WLineTool.cxx:153`
/// (`aD = aGAS1.UResolution(aDelta)`), with `aDelta = 1.e-7`
/// (`cxx:149`). Kept as a wrapper so every `IntPatch` / `IntWalk` caller of
/// this helper keeps resolving to one implementation.

/// `GeomAdaptor_Surface::VResolution` (`GeomAdaptor_Surface.cxx:1900-1957`).
/// OCCT call site: `IntTools_WLineTool.cxx:169`
/// (`aD = aGAS1.VResolution(aDelta)`).

fn is_point_in_degenerated_zone(
    p2s: (f64, f64, f64, f64),
    f1: &Face,
    f2: &Face,
) -> bool {
    let mut b_flag = true;
    let Some(s1) = BRepTool::face_surface(f1) else {
        return false;
    };
    let Some(s2) = BRepTool::face_surface(f2) else {
        return false;
    };
    let (us11, us12) = s1.u_range();
    let (vs11, vs12) = s1.v_range();
    // OCCT: `aS1->Bounds(US21, ...)` after fetching S2 (copy as written).
    let (us21, us22) = s1.u_range();
    let (vs21, vs22) = s1.v_range();
    let (u1, v1, u2, v2) = p2s;
    let delta = 1.0e-7;
    let d = u_resolution(s1.as_ref(), delta);
    let mut p2d = GpPnt2d::new(u1, v1);
    if (u1 - us11).abs() < d {
        b_flag = is_degenerated_zone(&p2d, s1.as_ref(), 1);
        if b_flag {
            return b_flag;
        }
    }
    if (u1 - us12).abs() < d {
        b_flag = is_degenerated_zone(&p2d, s1.as_ref(), 1);
        if b_flag {
            return b_flag;
        }
    }
    // `cxx:167` (`aD = aGAS1.VResolution`) is never read: the V/U/V2 tests below
    // all use `aDelta`, so OCCT's later `aD` stores are dead. Same for cxx:185/203.
    if (v1 - vs11).abs() < delta {
        b_flag = is_degenerated_zone(&p2d, s1.as_ref(), 2);
        if b_flag {
            return b_flag;
        }
    }
    if (v1 - vs12).abs() < delta {
        b_flag = is_degenerated_zone(&p2d, s1.as_ref(), 2);
        if b_flag {
            return b_flag;
        }
    }
    // `cxx:185` (`aD = aGAS2.UResolution`) is dead for the same reason.
    p2d = GpPnt2d::new(u2, v2);
    if (u2 - us21).abs() < delta {
        b_flag = is_degenerated_zone(&p2d, s2.as_ref(), 1);
        if b_flag {
            return b_flag;
        }
    }
    if (u2 - us22).abs() < delta {
        b_flag = is_degenerated_zone(&p2d, s2.as_ref(), 1);
        if b_flag {
            return b_flag;
        }
    }
    // `cxx:203` (`aD = aGAS2.VResolution`) is dead for the same reason.
    if (v2 - vs21).abs() < delta {
        b_flag = is_degenerated_zone(&p2d, s2.as_ref(), 2);
        if b_flag {
            return b_flag;
        }
    }
    if (v2 - vs22).abs() < delta {
        b_flag = is_degenerated_zone(&p2d, s2.as_ref(), 2);
        if b_flag {
            return b_flag;
        }
    }
    !b_flag
}

/// `GeomInt::AdjustPeriodic` (`GeomInt.cxx:21`). Default `theEps` is 0.
pub fn wline_adjust_periodic(
    par: f64,
    par_min: f64,
    par_max: f64,
    period: f64,
    eps: f64,
) -> (f64, f64) {
    let mut offset = 0.0;
    let mut new_par = par;
    let b_min = par_min - par > eps;
    let b_max = par - par_max > eps;
    if b_min || b_max {
        let dp = if b_min {
            par_max - par
        } else {
            par_min - par
        };
        let nb_per = (dp / period).trunc();
        offset = nb_per * period;
        new_par += offset;
    }
    (new_par, offset)
}

/// `IsPointOnBoundary` — static subfunction of `DecompositionOfWLine`.
pub fn is_point_on_boundary(
    parameter: f64,
    first_boundary: f64,
    second_boundary: f64,
    resolution: f64,
    is_on_first_boundary: &mut bool,
) -> bool {
    let b_ret = false;
    for i in 0..2 {
        *is_on_first_boundary = i == 0;
        let adist = if *is_on_first_boundary {
            (parameter - first_boundary).abs()
        } else {
            (parameter - second_boundary).abs()
        };
        if adist < resolution {
            return !b_ret;
        }
    }
    b_ret
}

/// `AdjustByNeighbour` — pick the periodic image of `original` nearest `neighbor`.
pub fn adjust_by_neighbor(
    neighbor: &GpPnt2d,
    original: &GpPnt2d,
    s: &dyn Surface,
) -> GpPnt2d {
    let ap1 = *neighbor;
    let mut ap2 = *original;
    if let Some(period) = u_period(s) {
        let mut sq_dist_min = 1.0e100;
        for p_it in -1..=1 {
            let p_test = GpPnt2d::new(original.x() + period * p_it as f64, original.y());
            let dd = ap1.square_distance(&p_test);
            if dd < sq_dist_min {
                ap2 = p_test;
                sq_dist_min = dd;
            }
        }
    }
    if let Some(period) = v_period(s) {
        let mut sq_dist_min = 1.0e100;
        for p_it in -1..=1 {
            let p_test = GpPnt2d::new(ap2.x(), original.y() + period * p_it as f64);
            let dd = ap1.square_distance(&p_test);
            if dd < sq_dist_min {
                ap2 = p_test;
                sq_dist_min = dd;
            }
        }
    }
    ap2
}

/// `RefineVector` — snap a 2D vector whose one component is nearly ±1.
pub fn refine_vector(v2d: &mut GpVec2d) {
    let eps = f64::EPSILON;
    let r1 = 1.0 - eps;
    let r2 = 1.0 + eps;
    let mut c = [v2d.x(), v2d.y()];
    for k in 0..2 {
        let m = (k + 1) % 2;
        let num = c[k].abs();
        if num > r1 && num < r2 {
            c[k] = if c[k] < 0.0 { -1.0 } else { 1.0 };
            c[m] = 0.0;
            break;
        }
    }
    v2d.set_coord(c[0], c[1]);
}

/// `FindPoint` — intersect the last→first walk with the UV rectangle.
pub fn find_point(
    first_point: &GpPnt2d,
    last_point: &GpPnt2d,
    umin: f64,
    umax: f64,
    vmin: f64,
    vmax: f64,
) -> Option<GpPnt2d> {
    let vec = GpVec2d::new(
        last_point.x() - first_point.x(),
        last_point.y() - first_point.y(),
    );
    for i in 0..4 {
        let (an_other_vec, an_other_vec_normal, aprojpoint) = if i % 2 == 0 {
            let mut p = *last_point;
            if i < 2 {
                p.set_x(umin);
            } else {
                p.set_x(umax);
            }
            (GpVec2d::new(0.0, 1.0), GpVec2d::new(1.0, 0.0), p)
        } else {
            let mut p = *last_point;
            if i < 2 {
                p.set_y(vmin);
            } else {
                p.set_y(vmax);
            }
            (GpVec2d::new(1.0, 0.0), GpVec2d::new(0.0, 1.0), p)
        };
        let Ok(mut anormvec) = vec.normalized() else {
            continue;
        };
        refine_vector(&mut anormvec);
        let adot1 = anormvec.dot(&an_other_vec_normal);
        if adot1.abs() < ANGULAR {
            continue;
        }
        let (adist, b_is_out) = if i % 2 == 0 {
            if i < 2 {
                (
                    (last_point.x() - umin).abs(),
                    last_point.x() < umin,
                )
            } else {
                (
                    (last_point.x() - umax).abs(),
                    last_point.x() > umax,
                )
            }
        } else if i < 2 {
            (
                (last_point.y() - vmin).abs(),
                last_point.y() < vmin,
            )
        } else {
            (
                (last_point.y() - vmax).abs(),
                last_point.y() > vmax,
            )
        };
        let mut anoffset = adist * an_other_vec.dot(&anormvec) / adot1;
        for j in 0..2 {
            anoffset = if j == 0 { anoffset } else { -anoffset };
            let shift = an_other_vec.multiplied_scalar(anoffset);
            let acurpoint = GpPnt2d::new(aprojpoint.x() + shift.x(), aprojpoint.y() + shift.y());
            let mut acurvec = GpVec2d::new(
                acurpoint.x() - last_point.x(),
                acurpoint.y() - last_point.y(),
            );
            if b_is_out {
                acurvec.reverse();
            }
            let dot_x = vec.dot(&acurvec);
            let an_angle_x = vec.angle(&acurvec);
            if dot_x > 0.0 && an_angle_x.abs() < PCONFUSION {
                if i % 2 == 0 {
                    if acurpoint.y() >= vmin && acurpoint.y() <= vmax {
                        return Some(acurpoint);
                    }
                } else if acurpoint.x() >= umin && acurpoint.x() <= umax {
                    return Some(acurpoint);
                }
            }
        }
        let _ = aprojpoint;
    }
    let _ = RESOLUTION;
    None
}
