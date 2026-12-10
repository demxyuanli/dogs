//! Helpers for `IntPatch_WLineTool::JoinWLines` / `ExtendTwoWLines`.
//! Source: `IntPatch_WLineTool.cxx` ~620-1454.

use occt_core::bnd::BndBox2d;
use occt_core::elib::{clib, slib};
use occt_core::gp::{GpPnt, GpPnt2d, GpVec};
use occt_core::precision::{Precision, CONFUSION, REAL_SMALL};
use occt_geom::Surface;

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::int_tools_wline::{PntOn2S, WLine};
use crate::intpatch::special_points::adjust_point_and_vertex;
/// `IntPatch_WLineTool::myMaxConcatAngle` (`cxx:27`) = PI/6.
pub(super) const MAX_CONCAT_ANGLE: f64 = std::f64::consts::PI / 6.0;

pub(super) fn empty_pon2s() -> PntOn2S {
    PntOn2S {
        p: GpPnt::default(),
        u1: 0.0,
        v1: 0.0,
        u2: 0.0,
        v2: 0.0,
    }
}

pub(super) const WT_EN_ALL: u32 = 0x00;
pub(super) const WT_DIS_LAST_LAST: u32 = 0x01;
pub(super) const WT_DIS_LAST_FIRST: u32 = 0x02;
pub(super) const WT_DIS_FIRST_LAST: u32 = 0x04;
pub(super) const WT_DIS_FIRST_FIRST: u32 = 0x08;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum WlsConnection {
    NotConnected,
    Singular,
    Common,
    ReqExtend,
}

#[derive(Clone, Copy)]
pub(super) struct BndRange {
    first: f64,
    last: f64,
    void: bool,
}

impl BndRange {
    fn void() -> Self {
        Self {
            first: 0.0,
            last: -1.0,
            void: true,
        }
    }

    fn new(min: f64, max: f64) -> Self {
        Self {
            first: min,
            last: max,
            void: false,
        }
    }

    fn set_void(&mut self) {
        self.first = 0.0;
        self.last = -1.0;
        self.void = true;
    }

    fn add(&mut self, x: f64) {
        if self.void {
            self.first = x;
            self.last = x;
            self.void = false;
        } else {
            self.first = self.first.min(x);
            self.last = self.last.max(x);
        }
    }

    /// `Bnd_Range::IsIntersected` (`Bnd_Range.cxx:65-128`).
    /// Returns 0=Out, 1=In, 2=Boundary.
    fn is_intersected(&self, val: f64, period: f64) -> i32 {
        if self.void {
            return 0;
        }
        let period = period.abs();
        let df = self.first - val;
        let dl = self.last - val;
        if period <= REAL_SMALL {
            let delta = df * dl;
            if delta == 0.0 {
                return 2;
            }
            if delta > 0.0 {
                return 0;
            }
            return 1;
        }
        let v1 = df / period;
        let v2 = dl / period;
        let p1 = v1.floor() as i32;
        let p2 = v2.floor() as i32;
        if p1 != p2 {
            if (v2 - p2 as f64).abs() <= f64::EPSILON {
                return 2;
            }
            return 1;
        }
        if (v1 - p1 as f64).abs() <= f64::EPSILON {
            return 2;
        }
        0
    }

    fn is_intersected_any(&self, val: f64, period: f64) -> bool {
        self.is_intersected(val, period) != 0
    }
}

fn min_max(a: &mut f64, b: &mut f64) {
    if *a > *b {
        std::mem::swap(a, b);
    }
}

/// `IntPatch_PointLine::CurvatureRadiusOfIntersLine` (`IntPatch_PointLine.cxx:50-141`).
///
/// Shared by `IntPatch_WLineTool` and
/// `IntPatch_ALineToWLine::StepComputing` (`IntPatch_ALineToWLine.cxx:1029`).
pub(crate) fn curvature_radius_of_inters_line(s1: &dyn Surface, s2: &dyn Surface, uv: &PntOn2S) -> f64 {
    let small = 1.0 / Precision::INFINITE;
    let sq_small = small * small;
    let (u1, v1, u2, v2) = uv.parameters();
    let (_p1, du1, dv1, duu1, dvv1, duv1) = s1.d2(u1, v1);
    let (_p2, du2, dv2, duu2, dvv2, duv2) = s2.d2(u2, v2);
    let n1 = du1.crossed(&dv1);
    let n2 = du2.crossed(&dv2);
    let c_tan = n1.crossed(&n2);
    let sq_magn_f = c_tan.square_magnitude();
    if sq_magn_f < 1.0e-8 {
        return -1.0;
    }
    let sq_n1 = n1.square_magnitude();
    let tg_u = c_tan.crossed(&du1);
    let tg_v = c_tan.crossed(&dv1);
    let du_s1 = (tg_v.square_magnitude() / sq_n1)
        .sqrt()
        .copysign(tg_v.dot(&n1));
    let dv_s1 = -(tg_u.square_magnitude() / sq_n1)
        .sqrt()
        .copysign(tg_u.dot(&n1));
    let sq_n2 = n2.square_magnitude();
    let tg_u2 = c_tan.crossed(&du2);
    let tg_v2 = c_tan.crossed(&dv2);
    let du_s2 = (tg_v2.square_magnitude() / sq_n2)
        .sqrt()
        .copysign(tg_v2.dot(&n2));
    let dv_s2 = -(tg_u2.square_magnitude() / sq_n2)
        .sqrt()
        .copysign(tg_u2.dot(&n2));

    let a = n1.dot(&n1);
    let b = n1.dot(&n2);
    let c = n2.dot(&n2);
    let det = b * b - a * c;
    if det.abs() < small {
        return -1.0;
    }
    let f1 = du_s1 * du_s1 * duu1.dot(&n1)
        + 2.0 * du_s1 * dv_s1 * duv1.dot(&n1)
        + dv_s1 * dv_s1 * dvv1.dot(&n1);
    let f2 = du_s2 * du_s2 * duu2.dot(&n2)
        + 2.0 * du_s2 * dv_s2 * duv2.dot(&n2)
        + dv_s2 * dv_s2 * dvv2.dot(&n2);
    let c_norm = n1
        .multiplied_scalar((f1 * c - f2 * b) / det)
        .added(&n2.multiplied_scalar((a * f2 - f1 * b) / det));
    let sq_magn_s = c_norm.cross_square_magnitude(&c_tan);
    if sq_magn_s < sq_small {
        return Precision::INFINITE;
    }
    let fact_sq = sq_magn_f * sq_magn_f * sq_magn_f / sq_magn_s;
    fact_sq.sqrt()
}

/// `IsSeamOrBound` (`IntPatch_WLineTool.cxx:636-725`).
pub(super) fn is_seam_or_bound(
    ptf: &PntOn2S,
    ptl: &PntOn2S,
    ptmid: &PntOn2S,
    periods: &[f64; 4],
    f_bound: &[f64; 4],
    l_bound: &[f64; 4],
) -> bool {
    let par_f = [ptf.u1, ptf.v1, ptf.u2, ptf.v2];
    let par_l = [ptl.u1, ptl.v1, ptl.u2, ptl.v2];
    let mut bnd = [BndRange::void(); 4];
    for i in 0..4 {
        bnd[i].add(par_f[i]);
        bnd[i].add(par_l[i]);
        if bnd[i].is_intersected(f_bound[i], periods[i]) == 1 {
            return true;
        }
        if bnd[i].is_intersected(l_bound[i], periods[i]) == 1 {
            return true;
        }
    }
    for i in 0..4 {
        if periods[i] == 0.0 {
            continue;
        }
        let delta = (par_l[i] - par_f[i]).abs();
        if 2.0 * delta > periods[i] {
            return true;
        }
        if bnd[i].is_intersected(0.0, periods[i]) == 1 {
            return true;
        }
    }
    let mpar = [ptmid.u1, ptmid.v1, ptmid.u2, ptmid.v2];
    for i in 0..4 {
        let br = BndRange::new(mpar[i], mpar[i]);
        if br.is_intersected_any(f_bound[i], periods[i]) {
            return true;
        }
        if br.is_intersected_any(l_bound[i], periods[i]) {
            return true;
        }
        if br.is_intersected_any(0.0, periods[i]) {
            return true;
        }
    }
    false
}

fn quadric_uv(s: &dyn Surface, p: &GpPnt) -> Option<(f64, f64)> {
    match classify_surface(s) {
        SurfaceKind::Plane => {
            let pl = s.gp_pln()?;
            let pos = pl.position();
            Some(slib::plane_parameters(&pos, p))
        }
        SurfaceKind::Cylinder => {
            let cy = s.gp_cylinder()?;
            let pos = cy.position();
            Some(slib::cylinder_parameters(&pos, p))
        }
        SurfaceKind::Sphere => {
            let sp = s.gp_sphere()?;
            let pos = sp.position();
            Some(slib::sphere_parameters(&pos, p))
        }
        SurfaceKind::Cone => {
            let co = s.gp_cone()?;
            let pos = co.position();
            Some(slib::cone_parameters(&pos, co.radius(), co.semi_angle(), p))
        }
        SurfaceKind::Torus => {
            let to = s.gp_torus()?;
            let pos = to.position();
            Some(slib::torus_parameters(
                &pos,
                to.major_radius(),
                to.minor_radius(),
                p,
            ))
        }
        _ => None,
    }
}

/// `IsIntersectionPoint` (`IntPatch_WLineTool.cxx:734-804`).
pub(super) fn is_intersection_point(
    pmid: &GpPnt,
    s1: &dyn Surface,
    s2: &dyn Surface,
    ref_pt: &PntOn2S,
    tol: f64,
    periods: &[f64; 4],
    new_pt: &mut PntOn2S,
) -> bool {
    let Some((u1, v1)) = quadric_uv(s1, pmid) else {
        return false;
    };
    let Some((u2, v2)) = quadric_uv(s2, pmid) else {
        return false;
    };
    new_pt.set_value(*pmid, u1, v1, u2, v2);
    adjust_point_and_vertex(ref_pt, periods, new_pt, None);
    let (u1, v1, u2, v2) = new_pt.parameters();
    let p1 = s1.d0(u1, v1);
    let p2 = s2.d0(u2, v2);
    p1.square_distance(&p2) <= tol * tol
}

/// `ExtendFirst` (`cxx:810-850`).
pub(super) fn extend_first(wl: &mut WLine, added: &PntOn2S) {
    let (u1, v1, u2, v2) = added.parameters();
    if added.is_same(wl.point(1), CONFUSION, -1.0) {
        wl.set_point(1, *added);
        for i in 1..=wl.nb_vertex() {
            let vert = wl.vertex_mut(i);
            if vert.parameter_on_line() != 1.0 {
                break;
            }
            vert.set_parameters(u1, v1, u2, v2);
            vert.p = added.p;
        }
        return;
    }
    wl.insert_before(1, *added);
    for i in 1..=wl.nb_vertex() {
        let vert = wl.vertex_mut(i);
        if vert.parameter_on_line() == 1.0 {
            vert.set_parameters(u1, v1, u2, v2);
            vert.p = added.p;
        } else {
            let p = vert.parameter_on_line() + 1.0;
            vert.set_parameter(p);
        }
    }
}

/// `ExtendLast` (`cxx:856-884`).
pub(super) fn extend_last(wl: &mut WLine, added: &PntOn2S) {
    let (u1, v1, u2, v2) = added.parameters();
    let nb = wl.nb_pnts();
    if added.is_same(wl.point(nb), CONFUSION, -1.0) {
        wl.set_point(nb, *added);
    } else {
        wl.add(*added);
    }
    let new_nb = wl.nb_pnts() as f64;
    for i in (1..=wl.nb_vertex()).rev() {
        let vert = wl.vertex_mut(i);
        if vert.parameter_on_line() != nb as f64 {
            break;
        }
        vert.set_parameters(u1, v1, u2, v2);
        vert.p = added.p;
        vert.set_parameter(new_nb);
    }
}

/// `IsOutOfDomain` (`cxx:891-911`).
pub(super) fn is_out_of_domain(
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    pon2s: &PntOn2S,
    periods: &[f64; 4],
) -> bool {
    let (Some((u1min, v1min, u1max, v1max)), Some((u2min, v2min, u2max, v2max))) =
        (box_s1.get(), box_s2.get())
    else {
        return true;
    };
    let _ = (u1max, v1max, u2max, v2max);
    let (mut u1, mut v1, mut u2, mut v2) = pon2s.parameters();
    u1 = clib::in_period(u1, u1min, u1min + periods[0]);
    v1 = clib::in_period(v1, v1min, v1min + periods[1]);
    u2 = clib::in_period(u2, u2min, u2min + periods[2]);
    v2 = clib::in_period(v2, v2min, v2min + periods[3]);
    box_s1.is_out(&GpPnt2d::new(u1, v1)) || box_s2.is_out(&GpPnt2d::new(u2, v2))
}

/// `CheckArgumentsToExtend` (`cxx:918-1067`).
pub(super) fn check_arguments_to_extend(
    s1: &dyn Surface,
    s2: &dyn Surface,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    new_point: &mut PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
) -> WlsConnection {
    let sq_toler = toler3d * toler3d;
    let mut ret = WlsConnection::NotConnected;
    if vec3.square_magnitude() <= sq_toler {
        if vec1.angle(vec2) > MAX_CONCAT_ANGLE {
            return ret;
        }
        ret = WlsConnection::Common;
    } else if vec1.angle(vec2) > MAX_CONCAT_ANGLE
        || vec1.angle(vec3) > MAX_CONCAT_ANGLE
        || vec2.angle(vec3) > MAX_CONCAT_ANGLE
    {
        return ret;
    }

    let pmid = GpPnt::new(
        0.5 * (pt_wl1.p.x() + pt_wl2.p.x()),
        0.5 * (pt_wl1.p.y() + pt_wl2.p.y()),
        0.5 * (pt_wl1.p.z() + pt_wl2.p.z()),
    );

    let (Some((u1min, v1min, _, _)), Some((u2min, v2min, _, _))) = (box_s1.get(), box_s2.get())
    else {
        return WlsConnection::NotConnected;
    };
    let par_lbc = [u1min, v1min, u2min, v2min];

    if !is_intersection_point(&pmid, s1, s2, pt_wl1, toler3d, periods, new_point) {
        if std::env::var_os("ZZ_EXT_DBG").is_some() {
            eprintln!(
                "[EXT-DBG] NotConnected: pmid=({:.3},{:.3},{:.3}) |v3|={:.6}",
                pmid.x(),
                pmid.y(),
                pmid.z(),
                vec3.magnitude()
            );
        }
        return WlsConnection::NotConnected;
    }
    if is_out_of_domain(box_s1, box_s2, new_point, periods) {
        return WlsConnection::NotConnected;
    }

    let mut par_wl1 = [pt_wl1.u1, pt_wl1.v1, pt_wl1.u2, pt_wl1.v2];
    let mut par_wl2 = [pt_wl2.u1, pt_wl2.v1, pt_wl2.u2, pt_wl2.v2];
    let new_par = [new_point.u1, new_point.v1, new_point.u2, new_point.v2];

    let mut is_on_boundary = false;
    for i in 0..4 {
        if periods[i] == 0.0 {
            continue;
        }
        let mut r1 = BndRange::void();
        r1.add(par_wl1[i]);
        r1.add(par_wl2[i]);
        if r1.is_intersected_any(par_lbc[i], periods[i]) {
            min_max(&mut par_wl1[i], &mut par_wl2[i]);
            if new_par[i] > par_wl2[i] {
                let par = par_wl1[i]
                    + periods[i] * ((new_par[i] - par_wl1[i]) / periods[i]).ceil();
                par_wl1[i] = par_wl2[i];
                par_wl2[i] = par;
            } else if new_par[i] < par_wl1[i] {
                let par = par_wl2[i]
                    - periods[i] * ((par_wl2[i] - new_par[i]) / periods[i]).ceil();
                par_wl2[i] = par_wl1[i];
                par_wl1[i] = par;
            }
            let mut ra = BndRange::void();
            let mut rb = BndRange::void();
            ra.add(par_wl1[i]);
            ra.add(new_par[i]);
            rb.add(new_par[i]);
            rb.add(par_wl2[i]);
            if ra.is_intersected_any(par_lbc[i], periods[i])
                || rb.is_intersected_any(par_lbc[i], periods[i])
            {
                return WlsConnection::NotConnected;
            }
            is_on_boundary = true;
        }
    }
    let _ = new_par;
    if is_on_boundary {
        return WlsConnection::Singular;
    }
    if ret == WlsConnection::Common {
        return WlsConnection::Common;
    }
    WlsConnection::ReqExtend
}

/// `CheckArgumentsToJoin` (`cxx:1074-1119`).
pub(super) fn check_arguments_to_join(
    s1: &dyn Surface,
    s2: &dyn Surface,
    pnt: &PntOn2S,
    p1: &GpPnt,
    p2: &GpPnt,
    p3: &GpPnt,
    min_rad: f64,
) -> bool {
    let rad = curvature_radius_of_inters_line(s1, s2, pnt);
    if rad > min_rad {
        return true;
    } else if rad > 0.0 {
        return false;
    }
    let v12f = GpVec::from_pnts(p1, p2);
    let v12l = GpVec::from_pnts(p2, p3);
    if v12f.angle(&v12l) > MAX_CONCAT_ANGLE {
        return false;
    }
    let v13 = GpVec::from_pnts(p1, p3);
    let sq13 = v13.square_magnitude();
    v12f.cross_square_magnitude(&v13) < 1.0e-4 * sq13 * sq13
}
pub(super) fn is_need_skip_wl(
    wl: &WLine,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    periods: &[f64; 4],
) -> bool {
    let nb_vtx = wl.nb_vertex();
    for i in 1..nb_vtx {
        let firstp = wl.vertex(i).parameter_on_line();
        let lastp = wl.vertex(i + 1).parameter_on_line();
        let pmid = ((firstp + lastp) / 2.0) as i32;
        if pmid < 1 || pmid > wl.nb_pnts() {
            continue;
        }
        if is_out_of_domain(box_s1, box_s2, wl.point(pmid), periods) {
            return true;
        }
    }
    false
}
