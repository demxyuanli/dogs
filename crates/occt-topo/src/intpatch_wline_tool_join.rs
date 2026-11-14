//! `IntPatch_WLineTool::JoinWLines` / `ExtendTwoWLines` and helpers.
//! Source: `IntPatch_WLineTool.cxx` ~620-1454, 1605-2153.

use occt_core::bnd::BndBox2d;
use occt_core::elib::{clib, slib};
use occt_core::gp::{GpPnt, GpPnt2d, GpVec};
use occt_core::precision::{Precision, CONFUSION, PCONFUSION, REAL_SMALL};
use occt_geom::Surface;

use crate::brep_surface::{classify_surface, SurfaceKind};
use crate::geom_int::GeomIntLine;
use crate::int_tools_wline::{PatchPoint, PntOn2S, WLine};
use crate::intpatch::special_points::adjust_point_and_vertex;
use crate::intpatch_vparams::compute_vertex_parameters_wline;

/// `IntPatch_WLineTool::myMaxConcatAngle` (`cxx:27`) = PI/6.
const MAX_CONCAT_ANGLE: f64 = std::f64::consts::PI / 6.0;

fn empty_pon2s() -> PntOn2S {
    PntOn2S {
        p: GpPnt::default(),
        u1: 0.0,
        v1: 0.0,
        u2: 0.0,
        v2: 0.0,
    }
}

const WT_EN_ALL: u32 = 0x00;
const WT_DIS_LAST_LAST: u32 = 0x01;
const WT_DIS_LAST_FIRST: u32 = 0x02;
const WT_DIS_FIRST_LAST: u32 = 0x04;
const WT_DIS_FIRST_FIRST: u32 = 0x08;

#[derive(Clone, Copy, PartialEq, Eq)]
enum WlsConnection {
    NotConnected,
    Singular,
    Common,
    ReqExtend,
}

#[derive(Clone, Copy)]
struct BndRange {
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
fn curvature_radius_of_inters_line(s1: &dyn Surface, s2: &dyn Surface, uv: &PntOn2S) -> f64 {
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
fn is_seam_or_bound(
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
fn is_intersection_point(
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
fn extend_first(wl: &mut WLine, added: &PntOn2S) {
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
fn extend_last(wl: &mut WLine, added: &PntOn2S) {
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
fn is_out_of_domain(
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
fn check_arguments_to_extend(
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
fn check_arguments_to_join(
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

fn extend_two_wl_first_first(
    s1: &dyn Surface,
    s2: &dyn Surface,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
    check_result: &mut u32,
    has_been_joined: &mut bool,
) {
    let mut a_pon2s = empty_pon2s();
    let check_res = check_arguments_to_extend(
        s1, s2, pt_wl1, pt_wl2, &mut a_pon2s, vec1, vec2, vec3, box_s1, box_s2, toler3d, periods,
    );
    if check_res != WlsConnection::NotConnected {
        *check_result |= WT_DIS_FIRST_LAST | WT_DIS_LAST_FIRST;
    } else {
        return;
    }
    adjust_point_and_vertex(pt_wl1, periods, &mut a_pon2s, None);
    extend_first(wl1, &a_pon2s);
    adjust_point_and_vertex(pt_wl2, periods, &mut a_pon2s, None);
    extend_first(wl2, &a_pon2s);
    if *has_been_joined || check_res == WlsConnection::Singular {
        return;
    }
    if wl1.nb_vertex() > 0 {
        let prm = wl1.vertex(1).parameter_on_line();
        while wl1.nb_vertex() > 0 && wl1.vertex(1).parameter_on_line() == prm {
            wl1.remove_vertex(1);
        }
    }
    if wl2.nb_vertex() > 0 {
        let prm = wl2.vertex(1).parameter_on_line();
        while wl2.nb_vertex() > 0 && wl2.vertex(1).parameter_on_line() == prm {
            wl2.remove_vertex(1);
        }
    }
    let nb_pts = wl2.nb_pnts();
    for npt in 2..=nb_pts {
        let pt = *wl2.point(npt);
        wl1.insert_before(1, pt);
    }
    for nv in 1..=wl1.nb_vertex() {
        let cur = wl1.vertex(nv).parameter_on_line();
        wl1.vertex_mut(nv).set_parameter(nb_pts as f64 + cur - 1.0);
    }
    for nv in 1..=wl2.nb_vertex() {
        let mut vert = wl2.vertex(nv).clone();
        let cur = vert.parameter_on_line();
        vert.set_parameter(nb_pts as f64 - cur + 1.0);
        wl1.add_vertex(vert, true);
    }
    *has_been_joined = true;
}

fn extend_two_wl_first_last(
    s1: &dyn Surface,
    s2: &dyn Surface,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
    check_result: &mut u32,
    has_been_joined: &mut bool,
) {
    let mut a_pon2s = empty_pon2s();
    let check_res = check_arguments_to_extend(
        s1, s2, pt_wl1, pt_wl2, &mut a_pon2s, vec1, vec2, vec3, box_s1, box_s2, toler3d, periods,
    );
    if check_res != WlsConnection::NotConnected {
        *check_result |= WT_DIS_LAST_LAST;
    } else {
        return;
    }
    adjust_point_and_vertex(pt_wl1, periods, &mut a_pon2s, None);
    extend_first(wl1, &a_pon2s);
    adjust_point_and_vertex(pt_wl2, periods, &mut a_pon2s, None);
    extend_last(wl2, &a_pon2s);
    if *has_been_joined || check_res == WlsConnection::Singular {
        return;
    }
    if wl1.nb_vertex() > 0 {
        let prm = wl1.vertex(1).parameter_on_line();
        while wl1.nb_vertex() > 0 && wl1.vertex(1).parameter_on_line() == prm {
            wl1.remove_vertex(1);
        }
    }
    if wl2.nb_vertex() > 0 {
        let last = wl2.nb_vertex();
        let prm = wl2.vertex(last).parameter_on_line();
        while wl2.nb_vertex() > 0 && wl2.vertex(wl2.nb_vertex()).parameter_on_line() == prm {
            let n = wl2.nb_vertex();
            wl2.remove_vertex(n);
        }
    }
    let nb_pts = wl2.nb_pnts();
    for npt in (1..=nb_pts - 1).rev() {
        let pt = *wl2.point(npt);
        wl1.insert_before(1, pt);
    }
    for nv in 1..=wl1.nb_vertex() {
        let cur = wl1.vertex(nv).parameter_on_line();
        wl1.vertex_mut(nv).set_parameter(nb_pts as f64 + cur - 1.0);
    }
    for nv in (1..=wl2.nb_vertex()).rev() {
        let vert = wl2.vertex(nv).clone();
        wl1.add_vertex(vert, true);
    }
    *has_been_joined = true;
}

fn extend_two_wl_last_first(
    s1: &dyn Surface,
    s2: &dyn Surface,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
    check_result: &mut u32,
    has_been_joined: &mut bool,
) {
    let mut a_pon2s = empty_pon2s();
    let check_res = check_arguments_to_extend(
        s1, s2, pt_wl1, pt_wl2, &mut a_pon2s, vec1, vec2, vec3, box_s1, box_s2, toler3d, periods,
    );
    if check_res != WlsConnection::NotConnected {
        *check_result |= WT_DIS_LAST_LAST;
    } else {
        return;
    }
    adjust_point_and_vertex(pt_wl1, periods, &mut a_pon2s, None);
    extend_last(wl1, &a_pon2s);
    adjust_point_and_vertex(pt_wl2, periods, &mut a_pon2s, None);
    extend_first(wl2, &a_pon2s);
    if *has_been_joined || check_res == WlsConnection::Singular {
        return;
    }
    if wl1.nb_vertex() > 0 {
        let prm = wl1.vertex(wl1.nb_vertex()).parameter_on_line();
        while wl1.nb_vertex() > 0 && wl1.vertex(wl1.nb_vertex()).parameter_on_line() == prm {
            let n = wl1.nb_vertex();
            wl1.remove_vertex(n);
        }
    }
    if wl2.nb_vertex() > 0 {
        let prm = wl2.vertex(1).parameter_on_line();
        while wl2.nb_vertex() > 0 && wl2.vertex(1).parameter_on_line() == prm {
            wl2.remove_vertex(1);
        }
    }
    let nb_pts = wl1.nb_pnts();
    for npt in 2..=wl2.nb_pnts() {
        let pt = *wl2.point(npt);
        wl1.add(pt);
    }
    for nv in 1..=wl2.nb_vertex() {
        let mut vert = wl2.vertex(nv).clone();
        let cur = vert.parameter_on_line();
        vert.set_parameter(nb_pts as f64 + cur - 1.0);
        wl1.add_vertex(vert, false);
    }
    *has_been_joined = true;
}

fn extend_two_wl_last_last(
    s1: &dyn Surface,
    s2: &dyn Surface,
    wl1: &mut WLine,
    wl2: &mut WLine,
    pt_wl1: &PntOn2S,
    pt_wl2: &PntOn2S,
    vec1: &GpVec,
    vec2: &GpVec,
    vec3: &GpVec,
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    toler3d: f64,
    periods: &[f64; 4],
    check_result: &mut u32,
    has_been_joined: &mut bool,
) {
    let mut a_pon2s = empty_pon2s();
    let check_res = check_arguments_to_extend(
        s1, s2, pt_wl1, pt_wl2, &mut a_pon2s, vec1, vec2, vec3, box_s1, box_s2, toler3d, periods,
    );
    if check_res != WlsConnection::NotConnected {
        *check_result |= WT_DIS_LAST_LAST;
    } else {
        return;
    }
    adjust_point_and_vertex(pt_wl1, periods, &mut a_pon2s, None);
    extend_last(wl1, &a_pon2s);
    adjust_point_and_vertex(pt_wl2, periods, &mut a_pon2s, None);
    extend_last(wl2, &a_pon2s);
    if *has_been_joined || check_res == WlsConnection::Singular {
        return;
    }
    if wl1.nb_vertex() > 0 {
        let prm = wl1.vertex(wl1.nb_vertex()).parameter_on_line();
        while wl1.nb_vertex() > 0 && wl1.vertex(wl1.nb_vertex()).parameter_on_line() == prm {
            let n = wl1.nb_vertex();
            wl1.remove_vertex(n);
        }
    }
    if wl2.nb_vertex() > 0 {
        let prm = wl2.vertex(wl2.nb_vertex()).parameter_on_line();
        while wl2.nb_vertex() > 0 && wl2.vertex(wl2.nb_vertex()).parameter_on_line() == prm {
            let n = wl2.nb_vertex();
            wl2.remove_vertex(n);
        }
    }
    let nb_pts = wl1.nb_pnts() + wl2.nb_pnts();
    for npt in (1..=wl2.nb_pnts() - 1).rev() {
        let pt = *wl2.point(npt);
        wl1.add(pt);
    }
    for nv in (1..=wl2.nb_vertex()).rev() {
        let mut vert = wl2.vertex(nv).clone();
        let cur = vert.parameter_on_line();
        vert.set_parameter(nb_pts as f64 - cur);
        wl1.add_vertex(vert, false);
    }
    *has_been_joined = true;
}

/// `IntPatch_WLineTool::JoinWLines` (`cxx:1605-1838`).
pub fn join_wlines(
    slin: &mut Vec<GeomIntLine>,
    spnt: &mut Vec<PatchPoint>,
    s1: &dyn Surface,
    s2: &dyn Surface,
    tol3d: f64,
) {
    if slin.is_empty() {
        return;
    }
    let (Some(c1), Some(c2)) = (s1.gp_cylinder(), s2.gp_cylinder()) else {
        // OCCT assumes cylinders at call site; keep no-op if not.
        return;
    };
    let min_rad = 1.0e-3 * c1.radius().min(c2.radius());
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
    let (u1f, u1l) = s1.u_range();
    let (v1f, v1l) = s1.v_range();
    let (u2f, u2l) = s2.u_range();
    let (v2f, v2l) = s2.v_range();
    let f_bonds = [u1f, v1f, u2f, v2f];
    let l_bonds = [u1l, v1l, u2l, v2l];

    let mut n1 = 0usize;
    while n1 < slin.len() {
        let Some(wl1) = slin[n1].as_wline().cloned() else {
            n1 += 1;
            continue;
        };
        let nb1 = wl1.nb_pnts();
        if nb1 < 2 {
            n1 += 1;
            continue;
        }
        let pnt_f = *wl1.point(1);
        let pnt_l = *wl1.point(nb1);

        let mut pi = 0usize;
        while pi < spnt.len() {
            let cur = spnt[pi].pnt_on_2s();
            if cur.is_same(&pnt_f, CONFUSION, -1.0) || cur.is_same(&pnt_l, CONFUSION, -1.0) {
                spnt.remove(pi);
            } else {
                pi += 1;
            }
        }

        let mut list_fc: Vec<usize> = Vec::new();
        let mut list_lc: Vec<usize> = Vec::new();

        for n2 in 0..slin.len() {
            if n2 == n1 {
                continue;
            }
            let Some(wl2) = slin[n2].as_wline() else {
                continue;
            };
            let nb2 = wl2.nb_pnts();
            if nb2 < 2 {
                continue;
            }
            let pnt_f2 = *wl2.point(1);
            let pnt_l2 = *wl2.point(nb2);

            let mut is_first = false;
            let mut is_last = false;

            let mut sq_f = pnt_f.p.square_distance(&pnt_f2.p);
            let mut sq_l = pnt_f.p.square_distance(&pnt_l2.p);
            let sq_min_f = sq_f.min(sq_l);
            if sq_min_f < Precision::SQUARE_CONFUSION {
                let is_fm = sq_f < sq_l;
                let pt1 = *wl1.point(2);
                let pt2 = if is_fm {
                    *wl2.point(2)
                } else {
                    *wl2.point(nb2 - 1)
                };
                if !is_seam_or_bound(&pt1, &pt2, &pnt_f, &periods, &f_bonds, &l_bonds) {
                    is_first = true;
                }
            }

            sq_f = pnt_l.p.square_distance(&pnt_f2.p);
            sq_l = pnt_l.p.square_distance(&pnt_l2.p);
            let sq_min_l = sq_f.min(sq_l);
            if sq_min_l < Precision::SQUARE_CONFUSION {
                let is_fm = sq_f < sq_l;
                let pt1 = *wl1.point(nb1 - 1);
                let pt2 = if is_fm {
                    *wl2.point(2)
                } else {
                    *wl2.point(nb2 - 1)
                };
                if !is_seam_or_bound(&pt1, &pt2, &pnt_l, &periods, &f_bonds, &l_bonds) {
                    is_last = true;
                }
            }

            if is_first && is_last {
                if sq_min_f < sq_min_l {
                    list_fc.push(n2);
                } else {
                    list_lc.push(n2);
                }
            } else if is_first {
                list_fc.push(n2);
            } else if is_last {
                list_lc.push(n2);
            }
        }

        let is_first_conn = list_fc.len() == 1;
        let is_last_conn = list_lc.len() == 1;
        if !(is_first_conn || is_last_conn) {
            n1 += 1;
            continue;
        }

        let index_wl2 = if is_first_conn { list_fc[0] } else { list_lc[0] };
        let Some(wl2) = slin[index_wl2].as_wline().cloned() else {
            n1 += 1;
            continue;
        };
        let nb2 = wl2.nb_pnts();
        let pnt_f2 = *wl2.point(1);
        let pnt_l2 = *wl2.point(nb2);

        let Some(wl1_mut) = slin[n1].as_wline_mut() else {
            n1 += 1;
            continue;
        };

        if is_first_conn {
            let sq_f = pnt_f.p.square_distance(&pnt_f2.p);
            let sq_l = pnt_f.p.square_distance(&pnt_l2.p);
            let is_fm = sq_f < sq_l;
            let pt1 = *wl1_mut.point(2);
            let pt2 = if is_fm {
                *wl2.point(2)
            } else {
                *wl2.point(nb2 - 1)
            };
            if !check_arguments_to_join(s1, s2, &pnt_f, &pt1.p, &pnt_f.p, &pt2.p, min_rad) {
                n1 += 1;
                continue;
            }
            wl1_mut.clear_vertexes();
            if is_fm {
                for npt in 1..=nb2 {
                    wl1_mut.insert_before(1, *wl2.point(npt));
                }
            } else {
                for npt in (1..=nb2).rev() {
                    wl1_mut.insert_before(1, *wl2.point(npt));
                }
            }
        } else {
            let sq_f = pnt_l.p.square_distance(&pnt_f2.p);
            let sq_l = pnt_l.p.square_distance(&pnt_l2.p);
            let is_fm = sq_f < sq_l;
            let pt1 = *wl1_mut.point(nb1 - 1);
            let pt2 = if is_fm {
                *wl2.point(2)
            } else {
                *wl2.point(nb2 - 1)
            };
            if !check_arguments_to_join(s1, s2, &pnt_l, &pt1.p, &pnt_l.p, &pt2.p, min_rad) {
                n1 += 1;
                continue;
            }
            wl1_mut.clear_vertexes();
            if is_fm {
                for npt in 1..=nb2 {
                    wl1_mut.add(*wl2.point(npt));
                }
            } else {
                for npt in (1..=nb2).rev() {
                    wl1_mut.add(*wl2.point(npt));
                }
            }
        }
        compute_vertex_parameters_wline(wl1_mut, tol3d);
        slin.remove(index_wl2);
        // OCCT: aN1--; then for-loop ++ — stay on same index.
    }
}

fn is_need_skip_wl(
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

/// `IntPatch_WLineTool::ExtendTwoWLines` (`cxx:1874-2153`).
pub fn extend_two_wlines(
    slin: &mut Vec<GeomIntLine>,
    s1: &dyn Surface,
    s2: &dyn Surface,
    toler3d: f64,
    periods: &[f64; 4],
    box_s1: &BndBox2d,
    box_s2: &BndBox2d,
    critical: &[GpPnt],
) {
    if slin.len() < 2 {
        return;
    }
    let mut n1 = 0usize;
    while n1 < slin.len() {
        let mut joined_counter = 0u32;
        // Snapshot / mutate through indices carefully.
        let need_continue = {
            let Some(wl1) = slin[n1].as_wline() else {
                n1 += 1;
                continue;
            };
            if wl1.nb_vertex() < 1 || wl1.nb_pnts() < 2 {
                true
            } else if wl1.vertex(1).parameter_on_line() != 1.0 {
                true
            } else if wl1.vertex(wl1.nb_vertex()).parameter_on_line() != wl1.nb_pnts() as f64 {
                true
            } else if is_need_skip_wl(wl1, box_s1, box_s2, periods) {
                true
            } else {
                false
            }
        };
        if need_continue {
            n1 += 1;
            continue;
        }

        let mut check_result = WT_EN_ALL;
        // First pass: disable flags from already-connected / critical points.
        {
            let wl1 = slin[n1].as_wline().unwrap();
            let nb1 = wl1.nb_pnts();
            let pnt_f1 = *wl1.point(1);
            let pnt_l1 = *wl1.point(nb1);
            for n2 in (n1 + 1)..slin.len() {
                let Some(wl2) = slin[n2].as_wline() else {
                    continue;
                };
                let pnt_f2 = *wl2.point(1);
                let pnt_l2 = *wl2.point(wl2.nb_pnts());
                if !pnt_f1.is_same(&pnt_f2, toler3d, PCONFUSION)
                    && !pnt_f1.is_same(&pnt_l2, toler3d, PCONFUSION)
                    && (pnt_f1.is_same(&pnt_f2, toler3d, -1.0)
                        || pnt_f1.is_same(&pnt_l2, toler3d, -1.0))
                {
                    check_result |= WT_DIS_FIRST_FIRST | WT_DIS_FIRST_LAST;
                }
                if !pnt_l1.is_same(&pnt_f2, toler3d, PCONFUSION)
                    && !pnt_l1.is_same(&pnt_l2, toler3d, PCONFUSION)
                    && (pnt_l1.is_same(&pnt_f2, toler3d, -1.0)
                        || pnt_l1.is_same(&pnt_l2, toler3d, -1.0))
                {
                    check_result |= WT_DIS_LAST_FIRST | WT_DIS_LAST_LAST;
                }
                for pt in critical {
                    if check_result & (WT_DIS_FIRST_FIRST | WT_DIS_FIRST_LAST) == 0
                        && pt.square_distance(&pnt_f1.p) < CONFUSION
                    {
                        check_result |= WT_DIS_FIRST_FIRST | WT_DIS_FIRST_LAST;
                    }
                    if check_result & (WT_DIS_LAST_FIRST | WT_DIS_LAST_LAST) == 0
                        && pt.square_distance(&pnt_l1.p) < CONFUSION
                    {
                        check_result |= WT_DIS_LAST_FIRST | WT_DIS_LAST_LAST;
                    }
                    if check_result & (WT_DIS_FIRST_FIRST | WT_DIS_LAST_FIRST) == 0
                        && pt.square_distance(&pnt_f2.p) < CONFUSION
                    {
                        check_result |= WT_DIS_FIRST_FIRST | WT_DIS_LAST_FIRST;
                    }
                    if check_result & (WT_DIS_FIRST_LAST | WT_DIS_LAST_LAST) == 0
                        && pt.square_distance(&pnt_l2.p) < CONFUSION
                    {
                        check_result |= WT_DIS_FIRST_LAST | WT_DIS_LAST_LAST;
                    }
                }
            }
        }

        if check_result
            == (WT_DIS_FIRST_FIRST | WT_DIS_FIRST_LAST | WT_DIS_LAST_FIRST | WT_DIS_LAST_LAST)
        {
            n1 += 1;
            continue;
        }

        let mut n2 = n1 + 1;
        while n2 < slin.len() {
            let skip = {
                let Some(wl2) = slin[n2].as_wline() else {
                    n2 += 1;
                    continue;
                };
                if wl2.nb_vertex() < 1 || wl2.nb_pnts() < 2 {
                    true
                } else if wl2.vertex(1).parameter_on_line() != 1.0 {
                    true
                } else if wl2.vertex(wl2.nb_vertex()).parameter_on_line() != wl2.nb_pnts() as f64
                {
                    true
                } else if is_need_skip_wl(wl2, box_s1, box_s2, periods) {
                    true
                } else {
                    false
                }
            };
            if skip {
                n2 += 1;
                continue;
            }

            // Split borrow: clone needed end points, then mutate both lines.
            let (pt_f1, pt_fp1, pt_l1, pt_lm1, pt_f2, pt_fp2, pt_l2, pt_lm2) = {
                let wl1 = slin[n1].as_wline().unwrap();
                let wl2 = slin[n2].as_wline().unwrap();
                let nb1 = wl1.nb_pnts();
                let nb2 = wl2.nb_pnts();
                (
                    *wl1.point(1),
                    *wl1.point(2),
                    *wl1.point(nb1),
                    *wl1.point(nb1 - 1),
                    *wl2.point(1),
                    *wl2.point(2),
                    *wl2.point(nb2),
                    *wl2.point(nb2 - 1),
                )
            };

            // Work on clones then write back to avoid double-mut borrow.
            let mut wl1 = slin[n1].as_wline().unwrap().clone();
            let mut wl2 = slin[n2].as_wline().unwrap().clone();
            let mut has_been_joined = false;

            if check_result & WT_DIS_FIRST_FIRST == 0 {
                // cxx:2055-2057
                let v1 = GpVec::from_pnts(&pt_f1.p, &pt_fp1.p);
                let v2 = GpVec::from_pnts(&pt_fp2.p, &pt_f2.p);
                let v3 = GpVec::from_pnts(&pt_f2.p, &pt_f1.p);
                extend_two_wl_first_first(
                    s1,
                    s2,
                    &mut wl1,
                    &mut wl2,
                    &pt_f1,
                    &pt_f2,
                    &v1,
                    &v2,
                    &v3,
                    box_s1,
                    box_s2,
                    toler3d,
                    periods,
                    &mut check_result,
                    &mut has_been_joined,
                );
            }
            if check_result & WT_DIS_FIRST_LAST == 0 {
                // cxx:2078-2080
                let v1 = GpVec::from_pnts(&pt_f1.p, &pt_fp1.p);
                let v2 = GpVec::from_pnts(&pt_lm2.p, &pt_l2.p);
                let v3 = GpVec::from_pnts(&pt_l2.p, &pt_f1.p);
                extend_two_wl_first_last(
                    s1,
                    s2,
                    &mut wl1,
                    &mut wl2,
                    &pt_f1,
                    &pt_l2,
                    &v1,
                    &v2,
                    &v3,
                    box_s1,
                    box_s2,
                    toler3d,
                    periods,
                    &mut check_result,
                    &mut has_been_joined,
                );
            }
            if check_result & WT_DIS_LAST_FIRST == 0 {
                // cxx:2101-2103
                let v1 = GpVec::from_pnts(&pt_lm1.p, &pt_l1.p);
                let v2 = GpVec::from_pnts(&pt_f2.p, &pt_fp2.p);
                let v3 = GpVec::from_pnts(&pt_l1.p, &pt_f2.p);
                extend_two_wl_last_first(
                    s1,
                    s2,
                    &mut wl1,
                    &mut wl2,
                    &pt_l1,
                    &pt_f2,
                    &v1,
                    &v2,
                    &v3,
                    box_s1,
                    box_s2,
                    toler3d,
                    periods,
                    &mut check_result,
                    &mut has_been_joined,
                );
            }
            if check_result & WT_DIS_LAST_LAST == 0 {
                // cxx:2124-2126
                let v1 = GpVec::from_pnts(&pt_lm1.p, &pt_l1.p);
                let v2 = GpVec::from_pnts(&pt_l2.p, &pt_lm2.p);
                let v3 = GpVec::from_pnts(&pt_l1.p, &pt_l2.p);
                extend_two_wl_last_last(
                    s1,
                    s2,
                    &mut wl1,
                    &mut wl2,
                    &pt_l1,
                    &pt_l2,
                    &v1,
                    &v2,
                    &v3,
                    box_s1,
                    box_s2,
                    toler3d,
                    periods,
                    &mut check_result,
                    &mut has_been_joined,
                );
            }

            *slin[n1].as_wline_mut().unwrap() = wl1;
            if has_been_joined {
                joined_counter += 1;
                slin.remove(n2);
            } else {
                *slin[n2].as_wline_mut().unwrap() = wl2;
                n2 += 1;
            }
        }

        if joined_counter > 0 {
            // OCCT: aNumOfLine1-- then for ++ keeps same line.
            continue;
        }
        n1 += 1;
    }
}
