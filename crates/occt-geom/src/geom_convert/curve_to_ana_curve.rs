//! `GeomConvert_CurveToAnaCurve` (`GeomConvert_CurveToAnaCurve.cxx`, ~884 lines).

use std::f64::consts::TAU;
use std::sync::Arc;

use occt_core::elib::clib;
use occt_core::gp::{GpAx2, GpAx3, GpCirc, GpDir, GpElips, GpLin, GpPnt, GpTrsf, GpVec, GpXyz};
use occt_core::kernel::geomabs::CurveType;
use occt_core::precision::{
    Precision, CONFUSION, INFINITE, PCONFUSION, RESOLUTION,
};
use occt_math::{MathGauss, MathMatrix, MathVector};

use crate::circle::GeomCircle;
use crate::curve::Curve;
use crate::ellipse::GeomEllipse;
use crate::gce_make_circ::gce_make_circ_3p;
use crate::line::GeomLine;
use crate::projlib::curve_type;

use super::ConvType;

/// `GeomConvert_CurveToAnaCurve` (`hxx:36-139`).
pub struct CurveToAnaCurve {
    curve: Option<Arc<dyn Curve>>,
    gap: f64,
    conv_type: ConvType,
    target: CurveType,
}

impl CurveToAnaCurve {
    /// Default ctor (`cxx:44-48`).
    pub fn new() -> Self {
        Self {
            curve: None,
            gap: INFINITE,
            conv_type: ConvType::MinGap,
            target: CurveType::Line,
        }
    }

    /// `GeomConvert_CurveToAnaCurve(C)` (`cxx:51-57`).
    pub fn with_curve(c: Arc<dyn Curve>) -> Self {
        let mut s = Self::new();
        s.init(c);
        s
    }

    /// `Init(C)` (`cxx:59-63`).
    pub fn init(&mut self, c: Arc<dyn Curve>) {
        self.curve = Some(c);
        self.gap = INFINITE;
    }

    /// `SetConvType` (`hxx:126`).
    pub fn set_conv_type(&mut self, t: ConvType) {
        self.conv_type = t;
    }

    /// `SetTarget` (`hxx:132`).
    pub fn set_target(&mut self, t: CurveType) {
        self.target = t;
    }

    /// `Gap()` (`hxx:120`).
    pub fn gap(&self) -> f64 {
        self.gap
    }

    /// `ConvertToAnalytical` (`cxx:67-95`).
    pub fn convert_to_analytical(
        &mut self,
        tol: f64,
        f: f64,
        l: f64,
        new_f: &mut f64,
        new_l: &mut f64,
    ) -> Option<Arc<dyn Curve>> {
        let Some(mut a_curve) = self.curve.clone() else {
            return None;
        };
        while let Some(basis) = a_curve.trim_basis() {
            a_curve = basis;
        }
        let c = compute_curve(
            a_curve.as_ref(),
            tol,
            f,
            l,
            new_f,
            new_l,
            &mut self.gap,
            self.conv_type,
            self.target,
        )?;
        Some(c)
    }
}

impl Default for CurveToAnaCurve {
    fn default() -> Self {
        Self::new()
    }
}

/// `IsLinear` (`cxx:99-153`).
pub fn is_linear(poles: &[GpPnt], tolerance: f64, deviation: &mut f64) -> bool {
    let nb = poles.len();
    if nb < 2 {
        return false;
    }
    let mut d_max = 0.0;
    let mut i_max1 = 0usize;
    let mut i_max2 = 0usize;
    for i in 0..nb - 1 {
        for j in (i + 1)..nb {
            let dist = poles[i].square_distance(&poles[j]);
            if dist > d_max {
                d_max = dist;
                i_max1 = i;
                i_max2 = j;
            }
        }
    }
    if d_max < CONFUSION * CONFUSION {
        return false;
    }
    let tol2 = tolerance * tolerance;
    let Ok(adir) = GpDir::from_vec(&GpVec::from_pnts(&poles[i_max1], &poles[i_max2])) else {
        return false;
    };
    let alin = GpLin::new(occt_core::gp::GpAx1::new(poles[i_max1], adir));
    let mut a_max = 0.0;
    for p in poles {
        let dist = alin.square_distance(p);
        if dist > tol2 {
            return false;
        }
        if dist > a_max {
            a_max = dist;
        }
    }
    *deviation = a_max.sqrt();
    true
}

/// `GetLine` (`cxx:157-168`).
pub fn get_line(p1: &GpPnt, p2: &GpPnt, cf: &mut f64, cl: &mut f64) -> Option<GpLin> {
    let Ok(adir) = GpDir::from_vec(&GpVec::from_pnts(p1, p2)) else {
        return None;
    };
    let alin = GpLin::new(occt_core::gp::GpAx1::new(*p1, adir));
    *cf = clib::line_parameter(&alin, p1);
    *cl = clib::line_parameter(&alin, p2);
    Some(alin)
}

/// `ComputeLine` (`cxx:172-241`).
pub fn compute_line(
    curve: &dyn Curve,
    tolerance: f64,
    c1: f64,
    c2: f64,
    cf: &mut f64,
    cl: &mut f64,
    deviation: &mut f64,
) -> Option<Arc<dyn Curve>> {
    if let Some(lin) = curve.gp_line() {
        *cf = c1;
        *cl = c2;
        *deviation = 0.0;
        return Some(Arc::new(GeomLine::new(lin)));
    }
    let p1 = curve.d0(c1);
    let p2 = curve.d0(c2);
    if p1.square_distance(&p2) < CONFUSION * CONFUSION {
        return None;
    }
    *cf = c1;
    *cl = c2;

    let poles: Vec<GpPnt> = if let Some(p) = curve.bspline_poles() {
        p.to_vec()
    } else if let Some(p) = curve.bezier_poles() {
        p.to_vec()
    } else {
        let nb = 23usize;
        let mut poles = vec![GpPnt::zero(); nb];
        let dt = (c2 - c1) / (nb as f64 - 1.0);
        poles[0] = p1;
        poles[nb - 1] = p2;
        for i in 1..nb - 1 {
            poles[i] = curve.d0(c1 + (i as f64) * dt);
        }
        poles
    };
    if !is_linear(&poles, tolerance, deviation) {
        return None;
    }
    let alin = get_line(&p1, &p2, cf, cl)?;
    Some(Arc::new(GeomLine::new(alin)))
}

/// `gp_Circ::SquareDistance` / `Distance` (`gp_Circ.lxx`).
fn circ_distance(crc: &GpCirc, p: &GpPnt) -> f64 {
    let v = GpVec::from_pnts(&crc.location(), p);
    let pos = crc.position();
    let x = v.dot(&GpVec::from_xyz(pos.x_direction().xyz()));
    let y = v.dot(&GpVec::from_xyz(pos.y_direction().xyz()));
    let z = v.dot(&GpVec::from_xyz(pos.direction().xyz()));
    let t = (x * x + y * y).sqrt() - crc.radius();
    (t * t + z * z).sqrt()
}

/// `GetCircle` (`cxx:245-283`).
pub fn get_circle(crc: &mut GpCirc, p0: &GpPnt, p1: &GpPnt, p2: &GpPnt) -> bool {
    let a_max_coord = INFINITE.sqrt();
    for p in [p0, p1, p2] {
        if p.x().abs() > a_max_coord || p.y().abs() > a_max_coord || p.z().abs() > a_max_coord {
            return false;
        }
    }
    let Ok(mut c) = gce_make_circ_3p(p0, p1, p2) else {
        return false;
    };
    if c.radius() < RESOLUTION {
        return false;
    }
    let pc = c.location();
    let mut axe = c.position();
    let vx = GpVec::from_pnts(&pc, p0);
    let Ok(xd) = GpDir::from_vec(&vx) else {
        return false;
    };
    axe.set_x_direction(xd);
    c.set_position(&axe);
    *crc = c;
    true
}

/// `ComputeCircle` (`cxx:287-360`).
pub fn compute_circle(
    c3d: &dyn Curve,
    tol: f64,
    c1: f64,
    c2: f64,
    cf: &mut f64,
    cl: &mut f64,
    deviation: &mut f64,
) -> Option<Arc<dyn Curve>> {
    if let Some(circ) = c3d.gp_circ() {
        *cf = c1;
        *cl = c2;
        *deviation = 0.0;
        return Some(Arc::new(GeomCircle::new(circ)));
    }
    let ca = (c1 + c1 + c2) / 3.0;
    let cb = (c1 + c2 + c2) / 3.0;
    let p0 = c3d.d0(c1);
    let p1 = c3d.d0(ca);
    let p2 = c3d.d0(cb);
    let mut crc = GpCirc::default();
    if !get_circle(&mut crc, &p0, &p1, &p2) {
        return None;
    }
    let du = (c2 - c1) / 20.0;
    let mut a_max = 0.0;
    for i in 0..=20 {
        let u = c1 + du * (i as f64);
        let pp = c3d.d0(u);
        let dist = circ_distance(&crc, &pp);
        if dist > tol {
            return None;
        }
        if dist > a_max {
            a_max = dist;
        }
    }
    *deviation = a_max;
    let pi2 = TAU;
    *cf = clib::circle_parameter(&crc.position(), &c3d.d0(c1));
    *cf = clib::in_period(*cf, 0.0, pi2);
    if (*cf).abs() < PCONFUSION || (pi2 - *cf).abs() < PCONFUSION {
        *cf = 0.0;
    }
    let mut cm = clib::circle_parameter(&crc.position(), &c3d.d0((c1 + c2) / 2.0));
    cm = clib::in_period(cm, *cf, *cf + pi2);
    *cl = clib::circle_parameter(&crc.position(), &c3d.d0(c2));
    *cl = clib::in_period(*cl, cm, cm + pi2);
    Some(Arc::new(GeomCircle::new(crc)))
}

fn is_normal_ang(a: &GpVec, b: &GpVec, tol: f64) -> bool {
    let ang = (std::f64::consts::FRAC_PI_2 - a.angle(b)).abs();
    ang <= tol
}

/// `IsArrayPntPlanar` (`cxx:364-423`).
fn is_array_pnt_planar(hap: &[GpPnt], norm: &mut GpDir, prec: f64) -> bool {
    if hap.len() < 3 {
        return false;
    }
    let p1 = hap[0];
    let p2 = hap[1];
    let p3 = hap[2];
    let dist1 = p1.distance(&p2);
    let dist2 = p1.distance(&p3);
    if dist1 < prec || dist2 < prec {
        return false;
    }
    let v1 = GpVec::from_pnts(&p1, &p2);
    let v2 = GpVec::from_pnts(&p1, &p3);
    if v1.is_parallel_ang(&v2, prec) {
        return false;
    }
    let nv = v1.crossed(&v2);
    for i in 0..3 {
        let c = match i {
            0 => nv.x(),
            1 => nv.y(),
            _ => nv.z(),
        };
        if Precision::is_infinite(c) {
            return false;
        }
    }
    if nv.magnitude() < RESOLUTION {
        return false;
    }
    if hap.len() > 3 {
        for pn in &hap[3..] {
            let d1 = p1.distance(pn);
            if d1 < prec || Precision::is_infinite(d1) {
                return false;
            }
            let vn = GpVec::from_pnts(&p1, pn);
            if !is_normal_ang(&nv, &vn, prec) {
                return false;
            }
        }
    }
    let Ok(d) = GpDir::from_vec(&nv) else {
        return false;
    };
    *norm = d;
    true
}

/// `ConicDefinition` (`cxx:427-544`) — ellipse/hyperbola branch used by ComputeEllipse.
fn conic_definition(
    a: f64,
    b1: f64,
    c: f64,
    d1: f64,
    e1: f64,
    _f: f64,
    is_parab: bool,
    is_ellip: bool,
    center: &mut GpPnt,
    main_axis: &mut GpDir,
    rmin: &mut f64,
    rmax: &mut f64,
) -> bool {
    let mut xcen = 0.0;
    let mut ycen = 0.0;
    let mut xax = 0.0;
    let mut yax = 0.0;
    let b = b1 / 2.0;
    let d = d1 / 2.0;
    let e = e1 / 2.0;
    let eps = 1.0e-8;
    if is_parab {
        // empty arm in cxx
    } else {
        let gdet = a * c * 1.0 + 2.0 * b * d * e - c * d * d - a * e * e - b * b * 1.0;
        let pdet = a * c - b * b;
        xcen = (b * e - c * d) / pdet;
        ycen = (b * d - a * e) / pdet;
        let term1 = a - c;
        let term2 = 2.0 * b;
        let (cos2t, auxil) = if term2.abs() <= eps && term1.abs() <= eps {
            (1.0, 0.0)
        } else {
            if term1.abs() < eps {
                return false;
            }
            let t2d = term2 / term1;
            let cos2t = 1.0 / (1.0 + t2d * t2d).sqrt();
            let auxil = (term1 * term1 + term2 * term2).sqrt();
            (cos2t, auxil)
        };
        let cost = ((1.0 + cos2t) / 2.0).sqrt();
        let sint = ((1.0 - cos2t) / 2.0).sqrt();
        let aprim = (a + c + auxil) / 2.0;
        let cprim = (a + c - auxil) / 2.0;
        if aprim.abs() < RESOLUTION || cprim.abs() < RESOLUTION {
            return false;
        }
        let t1 = -gdet / (aprim * pdet);
        let t2 = -gdet / (cprim * pdet);
        if is_ellip {
            if t1 <= eps || t2 <= eps {
                return false;
            }
            xax = cost;
            yax = sint;
            *rmin = t1.sqrt();
            *rmax = t2.sqrt();
            if *rmax < *rmin {
                *rmax = t1.sqrt();
                *rmin = t2.sqrt();
            }
        } else if t1 <= eps {
            if -t1 <= eps || t2 <= eps {
                return false;
            }
            xax = -sint;
            yax = cost;
            *rmin = (-t1).sqrt();
            *rmax = t2.sqrt();
        } else {
            if t1 <= eps || -t2 <= eps {
                return false;
            }
            xax = cost;
            yax = sint;
            *rmin = (-t2).sqrt();
            *rmax = t1.sqrt();
        }
    }
    *center = GpPnt::new(xcen, ycen, 0.0);
    let Ok(ax) = GpDir::new(xax, yax, 0.0) else {
        return false;
    };
    *main_axis = ax;
    true
}

/// `ComputeEllipse` (`cxx:548-737`).
pub fn compute_ellipse(
    c3d: &dyn Curve,
    tol: f64,
    c1: f64,
    c2: f64,
    cf: &mut f64,
    cl: &mut f64,
    deviation: &mut f64,
) -> Option<Arc<dyn Curve>> {
    if let Some(el) = c3d.gp_ellipse() {
        *cf = c1;
        *cl = c2;
        *deviation = 0.0;
        return Some(Arc::new(GeomEllipse::new(el)));
    }
    let prec = PCONFUSION;
    let p_start = c3d.d0(c1);
    let p_end = c3d.d0(c2);
    let is_clos = p_start.distance(&p_end) < prec;
    let c2n = if is_clos {
        c2 - (c2 - c1) / 5.0
    } else {
        c2
    };
    let mut a_bc = GpXyz::zero();
    let mut ap = vec![GpPnt::zero(); 5];
    ap[0] = p_start;
    a_bc = a_bc.added(&p_start.coord);
    let dc = (c2n - c1) / 4.0;
    for i in 1..5 {
        let a_p = c3d.d0(c1 + dc * (i as f64));
        ap[i] = a_p;
        a_bc = a_bc.added(&a_p.coord);
    }
    a_bc = a_bc.divided(5.0).multiplied(-1.0);
    let a_trans = GpVec::from_xyz(&a_bc);
    for p in &mut ap {
        p.translate_vec(&a_trans);
    }
    let mut ndir = GpDir::default();
    if !is_array_pnt_planar(&ap, &mut ndir, prec) {
        return None;
    }
    if ndir.x().abs() < RESOLUTION && ndir.y().abs() < RESOLUTION && ndir.z().abs() < RESOLUTION {
        return None;
    }
    let Ok(ax) = GpAx3::from_point_dir(GpPnt::new(0.0, 0.0, 0.0), ndir) else {
        return None;
    };
    let mut tr = GpTrsf::identity();
    tr.set_transformation(&ax);
    let Ok(tr2) = tr.inverted() else {
        return None;
    };
    let mut dt = MathMatrix::new(1, 5, 1, 5);
    let mut f = MathVector::new(1, 5);
    let mut sl = MathVector::new(1, 5);
    let mut zn = 0.0;
    for i in 1..=5 {
        let mut pt = ap[i - 1];
        pt.transform(&tr);
        let xn = pt.x();
        let yn = pt.y();
        zn = pt.z();
        dt.set_value(i, 1, xn * xn);
        dt.set_value(i, 2, xn * yn);
        dt.set_value(i, 3, yn * yn);
        dt.set_value(i, 4, xn);
        dt.set_value(i, 5, yn);
        f.set_value(i, -1.0);
    }
    let solver = MathGauss::new(&dt);
    if !solver.is_done() {
        return None;
    }
    if solver.solve(&f, &mut sl).is_err() {
        return None;
    }
    let af = sl.value(1);
    let bf = sl.value(2);
    let cf_c = sl.value(3);
    let df = sl.value(4);
    let ef = sl.value(5);
    let q1 = af * cf_c + bf * ef * df / 4.0 - cf_c * df * df / 4.0 - bf * bf / 4.0
        - af * ef * ef / 4.0;
    let q2 = af * cf_c - bf * bf / 4.0;
    let q3 = af + cf_c;
    let _ = q1;
    let mut rmax = 0.0;
    let mut rmin = 0.0;
    let mut center = GpPnt::zero();
    let mut main_axis = GpDir::default();
    let is_parab = false;
    let mut is_ellip = false;
    if q2 > 0.0 && q1 * q3 < 0.0 {
        is_ellip = true;
        if !conic_definition(
            af, bf, cf_c, df, ef, 1.0, is_parab, is_ellip, &mut center, &mut main_axis, &mut rmin,
            &mut rmax,
        ) {
            return None;
        }
        if rmax - rmin < CONFUSION {
            return None;
        }
        let a_trans_back = a_trans.multiplied_scalar(-1.0);
        center.set_z(zn);
        let mut new_center = center;
        new_center.transform(&tr2);
        let ptmp = GpPnt::new(
            center.x() + main_axis.x() * 10.0,
            center.y() + main_axis.y() * 10.0,
            center.z() + main_axis.z() * 10.0,
        );
        let mut new_ptmp = ptmp;
        new_ptmp.transform(&tr2);
        let Ok(new_main) = GpDir::new(
            new_ptmp.x() - new_center.x(),
            new_ptmp.y() - new_center.y(),
            new_ptmp.z() - new_center.z(),
        ) else {
            return None;
        };
        let Ok(ax2) = GpAx2::new(new_center, ndir, new_main) else {
            return None;
        };
        let mut an_ellipse = GpElips::new(ax2, rmax, rmin);
        an_ellipse.translate_vec(&a_trans_back);
        let gell = GeomEllipse::new(an_ellipse);
        let mut param2 = 0.0;
        let dc = (c2 - c1) / 20.0;
        for i in 1..=20 {
            let pp = c3d.d0(c1 + (i as f64) * dc);
            let a_par = clib::parameter_elips(&an_ellipse, &pp);
            let dist = gell.d0(a_par).distance(&pp);
            if dist > tol {
                return None;
            }
            if dist > param2 {
                param2 = dist;
            }
        }
        *deviation = param2;
        let pi2 = TAU;
        *cf = clib::parameter_elips(&an_ellipse, &c3d.d0(c1));
        *cf = clib::in_period(*cf, 0.0, pi2);
        if (*cf).abs() < PCONFUSION || (pi2 - *cf).abs() < PCONFUSION {
            *cf = 0.0;
        }
        let mut cm = clib::parameter_elips(&an_ellipse, &c3d.d0((c1 + c2) / 2.0));
        cm = clib::in_period(cm, *cf, *cf + pi2);
        *cl = clib::parameter_elips(&an_ellipse, &c3d.d0(c2));
        *cl = clib::in_period(*cl, cm, cm + pi2);
        return Some(Arc::new(gell));
    }
    let _ = curve_type(c3d);
    None
}

/// `ComputeCurve` (`cxx:741-884`).
pub fn compute_curve(
    the_c3d: &dyn Curve,
    tolerance: f64,
    c1: f64,
    c2: f64,
    cf: &mut f64,
    cl: &mut f64,
    the_gap: &mut f64,
    the_conv_type: ConvType,
    the_target: CurveType,
) -> Option<Arc<dyn Curve>> {
    *cf = c1;
    *cl = c2;
    let mut newc3d: [Option<Arc<dyn Curve>>; 3] = [None, None, None];
    if let Some(b) = the_c3d.trim_basis() {
        return compute_curve_inner(
            b.as_ref(),
            tolerance,
            c1,
            c2,
            cf,
            cl,
            the_gap,
            the_conv_type,
            the_target,
            &mut newc3d,
        );
    }
    compute_curve_inner(
        the_c3d,
        tolerance,
        c1,
        c2,
        cf,
        cl,
        the_gap,
        the_conv_type,
        the_target,
        &mut newc3d,
    )
}

fn compute_curve_inner(
    c3d: &dyn Curve,
    tolerance: f64,
    c1: f64,
    c2: f64,
    cf: &mut f64,
    cl: &mut f64,
    the_gap: &mut f64,
    the_conv_type: ConvType,
    the_target: CurveType,
    newc3d: &mut [Option<Arc<dyn Curve>>; 3],
) -> Option<Arc<dyn Curve>> {
    let p1 = c3d.d0(c1);
    let p2 = c3d.d0(c2);
    let p3 = c3d.d0(c1 + (c2 - c1) / 2.0);
    let mut d = [f64::MAX, f64::MAX, f64::MAX];
    let mut fp = [0.0; 3];
    let mut lp = [0.0; 3];

    if the_conv_type == ConvType::Target {
        *the_gap = f64::MAX;
        match the_target {
            CurveType::Line => {
                newc3d[0] = compute_line(c3d, tolerance, c1, c2, &mut fp[0], &mut lp[0], the_gap);
                *cf = fp[0];
                *cl = lp[0];
                return newc3d[0].clone();
            }
            CurveType::Circle => {
                newc3d[1] = compute_circle(c3d, tolerance, c1, c2, &mut fp[1], &mut lp[1], the_gap);
                *cf = fp[1];
                *cl = lp[1];
                return newc3d[1].clone();
            }
            CurveType::Ellipse => {
                newc3d[2] =
                    compute_ellipse(c3d, tolerance, c1, c2, &mut fp[2], &mut lp[2], the_gap);
                *cf = fp[2];
                *cl = lp[2];
                return newc3d[2].clone();
            }
            _ => {}
        }
    }

    if the_conv_type == ConvType::Simplest {
        *the_gap = f64::MAX;
        newc3d[0] = compute_line(c3d, tolerance, c1, c2, &mut fp[0], &mut lp[0], the_gap);
        if newc3d[0].is_some() {
            *cf = fp[0];
            *cl = lp[0];
            return newc3d[0].clone();
        }
        *the_gap = f64::MAX;
        newc3d[1] = compute_circle(c3d, tolerance, c1, c2, &mut fp[1], &mut lp[1], the_gap);
        if newc3d[1].is_some() {
            *cf = fp[1];
            *cl = lp[1];
            return newc3d[1].clone();
        }
        *the_gap = f64::MAX;
        newc3d[2] = compute_ellipse(c3d, tolerance, c1, c2, &mut fp[2], &mut lp[2], the_gap);
        if newc3d[2].is_some() {
            *cf = fp[2];
            *cl = lp[2];
            return newc3d[2].clone();
        }
        return newc3d[0].clone();
    }

    // MinGap
    let mut imin: isize = -1;
    if p1.distance(&p2) < 2.0 * tolerance && p1.distance(&p3) < 2.0 * tolerance {
        newc3d[1] = compute_circle(c3d, tolerance, c1, c2, &mut fp[1], &mut lp[1], &mut d[1]);
        newc3d[0] = compute_line(c3d, tolerance, c1, c2, &mut fp[0], &mut lp[0], &mut d[0]);
        imin = 1;
        if newc3d[1].is_none() || d[0] < d[1] {
            imin = 0;
        }
    } else {
        d[0] = f64::MAX;
        newc3d[0] = compute_line(c3d, tolerance, c1, c2, &mut fp[0], &mut lp[0], &mut d[0]);
        let mut tol = tolerance.min(d[0]);
        if !Precision::is_infinite(c1) && !Precision::is_infinite(c2) {
            d[1] = f64::MAX;
            newc3d[1] = compute_circle(c3d, tol, c1, c2, &mut fp[1], &mut lp[1], &mut d[1]);
            tol = tol.min(d[1]);
            d[2] = f64::MAX;
            newc3d[2] = compute_ellipse(c3d, tol, c1, c2, &mut fp[2], &mut lp[2], &mut d[2]);
        }
        let mut dd = f64::MAX;
        for i in 0..3 {
            if newc3d[i].is_none() {
                continue;
            }
            if d[i] < dd {
                dd = d[i];
                imin = i as isize;
            }
        }
    }

    if imin >= 0 {
        let i = imin as usize;
        *cf = fp[i];
        *cl = lp[i];
        *the_gap = d[i];
        newc3d[i].clone()
    } else {
        *cf = c1;
        *cl = c2;
        *the_gap = -1.0;
        newc3d[0].clone()
    }
}
