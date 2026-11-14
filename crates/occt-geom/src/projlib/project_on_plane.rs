//! `ProjLib_ProjectOnPlane` — project a 3D curve onto a plane along a direction.
//!
//! Source: `ModelingData/TKGeomBase/ProjLib/ProjLib_ProjectOnPlane.cxx`
//! (OCCT 8.0.0).
//!
//! Ported: `PerformApprox` (`cxx:297-412`), `Load` (`cxx:513-968`) for
//! Line / Bezier / BSpline / default, and the Parabola / Hyperbola /
//! Circle / Ellipse arms with the KeepParam / orthogonal shortcuts;
//! `GetTrimmedResult` (`cxx:1365-1428`), `BuildByApprox` (`cxx:1546-1567`).
//!
//! UNPORTED: `BuildParabolaByApex` / `BuildHyperbolaByApex`
//! (`cxx:1432-1542`) and the non-KeepParam Jacobi ellipse canonicalisation
//! (`cxx:688-738`) — those branches set `myIsApprox` and call
//! `BuildByApprox` / `PerformApprox`, matching OCCT's failure fall-through.

use std::sync::Arc;

use occt_core::bspl::knots::reparametrize;
use occt_core::convert::{increase_degree_bezier, ParameterisationType};
use occt_core::gp::{
    GpAx1, GpAx2, GpAx3, GpCirc, GpDir, GpElips, GpHypr, GpLin, GpParab, GpPnt, GpTrsf, GpVec,
};
use occt_core::kernel::geomabs::CurveType;
use occt_core::precision::{self, ANGULAR, APPROXIMATION, CONFUSION, PAPPROXIMATION};

use crate::app_cont::function::Function;
use crate::app_par_curves::constraint::Constraint;
use crate::approx::fit_and_divide::FitAndDivide2d;
use crate::bspline_curve::GeomBSplineCurve;
use crate::circle::GeomCircle;
use crate::convert_bspl::curve_to_bspline_curve;
use crate::curve::Curve;
use crate::ellipse::GeomEllipse;
use crate::hyperbola::GeomHyperbola;
use crate::line::GeomLine;
use crate::parabola::GeomParabola;
use crate::projlib::projected_curve::curve_type;
use crate::trimmed::GeomTrimmedCurve;
use crate::GeomBezierCurve;

const PARABOLA_LIMIT: f64 = 20000.0;
const HYPERBOLA_LIMIT: f64 = 10.0;

/// `ProjLib_ProjectOnPlane::ProjectPnt` (`cxx:486-497`).
pub fn project_pnt(plane: &GpAx3, dir: &GpDir, point: &GpPnt) -> GpPnt {
    let po = GpVec::from_pnts(point, &plane.location());
    let alpha =
        po.dot(&GpVec::from_xyz(plane.direction().xyz())) / dir.dot(&plane.direction());
    let d = GpVec::from_xyz(dir.xyz());
    GpPnt::new(
        point.x() + alpha * d.x(),
        point.y() + alpha * d.y(),
        point.z() + alpha * d.z(),
    )
}

/// `ProjLib_ProjectOnPlane::ProjectVec` (`cxx:501-509`).
pub fn project_vec(plane: &GpAx3, dir: &GpDir, vec: &GpVec) -> GpVec {
    let z = GpVec::from_xyz(plane.direction().xyz());
    let d = GpVec::from_xyz(dir.xyz());
    let k = vec.dot(&z) / dir.dot(&plane.direction());
    GpVec::new(vec.x() - k * d.x(), vec.y() - k * d.y(), vec.z() - k * d.z())
}

fn on_plane_value(u: f64, curve: &dyn Curve, pl: &GpAx3, d: &GpDir) -> GpPnt {
    project_pnt(pl, d, &curve.d0(u))
}

fn on_plane_d1(u: f64, curve: &dyn Curve, pl: &GpAx3, d: &GpDir) -> (GpPnt, GpVec) {
    let (point, vector) = curve.d1(u);
    let z = pl.direction();
    let po = GpVec::from_pnts(&point, &pl.location());
    let alpha_p = po.dot(&GpVec::from_xyz(z.xyz())) / d.dot(&z);
    let dv = GpVec::from_xyz(d.xyz());
    let p = GpPnt::new(
        point.x() + alpha_p * dv.x(),
        point.y() + alpha_p * dv.y(),
        point.z() + alpha_p * dv.z(),
    );
    let alpha_v = vector.dot(&GpVec::from_xyz(z.xyz())) / d.dot(&z);
    let v = GpVec::new(
        vector.x() - alpha_v * dv.x(),
        vector.y() - alpha_v * dv.y(),
        vector.z() - alpha_v * dv.z(),
    );
    (p, v)
}

fn on_plane_d2(u: f64, curve: &dyn Curve, pl: &GpAx3, d: &GpDir) -> (GpPnt, GpVec, GpVec) {
    let (point, v1, v2) = curve.d2(u);
    let z = pl.direction();
    let po = GpVec::from_pnts(&point, &pl.location());
    let alpha_p = po.dot(&GpVec::from_xyz(z.xyz())) / d.dot(&z);
    let dv = GpVec::from_xyz(d.xyz());
    let p = GpPnt::new(
        point.x() + alpha_p * dv.x(),
        point.y() + alpha_p * dv.y(),
        point.z() + alpha_p * dv.z(),
    );
    let a1 = v1.dot(&GpVec::from_xyz(z.xyz())) / d.dot(&z);
    let a2 = v2.dot(&GpVec::from_xyz(z.xyz())) / d.dot(&z);
    (
        p,
        GpVec::new(v1.x() - a1 * dv.x(), v1.y() - a1 * dv.y(), v1.z() - a1 * dv.z()),
        GpVec::new(v2.x() - a2 * dv.x(), v2.y() - a2 * dv.y(), v2.z() - a2 * dv.z()),
    )
}

struct OnPlaneFn<'a> {
    curve: &'a dyn Curve,
    plane: GpAx3,
    direction: GpDir,
}

impl Function for OnPlaneFn<'_> {
    fn get_number_of_points(&self) -> (i32, i32) {
        (1, 0)
    }
    fn first_parameter(&self) -> f64 {
        self.curve.first_parameter()
    }
    fn last_parameter(&self) -> f64 {
        self.curve.last_parameter()
    }
    fn value(
        &self,
        the_u: f64,
        _the_pnt2d: &mut [occt_core::gp::GpPnt2d],
        the_pnt: &mut [GpPnt],
    ) -> bool {
        if let Some(slot) = the_pnt.first_mut() {
            *slot = on_plane_value(the_u, self.curve, &self.plane, &self.direction);
        }
        true
    }
    fn d1(
        &self,
        the_u: f64,
        _the_vec2d: &mut [occt_core::gp::GpVec2d],
        the_vec: &mut [GpVec],
    ) -> bool {
        let (_p, v) = on_plane_d1(the_u, self.curve, &self.plane, &self.direction);
        if let Some(slot) = the_vec.first_mut() {
            *slot = v;
        }
        true
    }
}

/// `PerformApprox` (`cxx:297-412`).
fn perform_approx(c: &dyn Curve, pl: &GpAx3, d: &GpDir) -> Option<GeomBSplineCurve> {
    let f = OnPlaneFn {
        curve: c,
        plane: *pl,
        direction: *d,
    };
    let (mut deg1, mut deg2, mut nb_segm) = (8, 8, 100);
    match curve_type(c) {
        CurveType::Parabola => {
            deg1 = 2;
            deg2 = 2;
        }
        CurveType::Hyperbola => {
            deg1 = 14;
            deg2 = 14;
            nb_segm = 1000;
        }
        _ => {}
    }
    let mut fit = FitAndDivide2d::from_settings(
        deg1,
        deg2,
        APPROXIMATION,
        PAPPROXIMATION,
        true,
        Constraint::TangencyPoint,
        Constraint::TangencyPoint,
    );
    fit.set_max_segments(nb_segm);
    fit.perform(&f);
    if !fit.is_all_approximated() {
        return None;
    }
    let nb_curves = fit.nb_multi_curves() as i32;
    let mut max_deg = 0usize;
    for i in 1..=nb_curves {
        max_deg = max_deg.max(fit.value(i).degree());
    }
    let nb_poles = max_deg * nb_curves as usize + 1;
    let mut poles = vec![GpPnt::zero(); nb_poles];
    let mut knots = vec![0.0f64; nb_curves as usize + 1];
    let mut compt = 0usize;
    let mut an_err_max = 0.0f64;
    for i in 1..=nb_curves {
        let (k0, k1) = fit.parameters(i);
        knots[(i - 1) as usize] = k0;
        knots[i as usize] = k1;
        let (err3d, _) = fit.error(i);
        an_err_max = an_err_max.max(err3d);
        let local = fit.value(i).curve3d(1);
        let elevated = if max_deg > fit.value(i).degree() {
            increase_degree_bezier(max_deg as i32, &local)
        } else {
            local
        };
        for j in 0..=max_deg {
            poles[compt] = elevated[j];
            compt += 1;
        }
        compt -= 1;
    }
    let nb_knots = nb_curves as usize + 1;
    let mut mults = vec![max_deg as i32; nb_knots];
    mults[0] = max_deg as i32 + 1;
    mults[nb_knots - 1] = max_deg as i32 + 1;
    for i in 1..nb_curves as usize {
        mults[i] = max_deg as i32;
    }
    let mut bsp =
        GeomBSplineCurve::from_poles_knots_mults(poles, knots, mults, max_deg).ok()?;
    let m1 = max_deg as i32 - 1;
    let mut i = 2i32;
    while i < nb_knots as i32 {
        if bsp.multiplicities()[(i - 1) as usize] == max_deg as i32 {
            let _ = bsp.remove_knot(i, m1, an_err_max);
        }
        i += 1;
    }
    Some(bsp)
}

fn dir_z() -> GpDir {
    GpDir::from_axis(occt_core::gp::dir::DirAxis::Z)
}

/// `class ProjLib_ProjectOnPlane`.
pub struct ProjectOnPlane {
    plane: GpAx3,
    direction: GpDir,
    curve: Option<Arc<dyn Curve>>,
    keep_param: bool,
    first_par: f64,
    last_par: f64,
    tolerance: f64,
    curve_type: CurveType,
    is_approx: bool,
    result: Option<Arc<dyn Curve>>,
}

impl ProjectOnPlane {
    pub fn new() -> Self {
        let z = dir_z();
        Self {
            plane: GpAx3::from_ax1(&GpAx1::new(GpPnt::zero(), z)),
            direction: z,
            curve: None,
            keep_param: false,
            first_par: 0.0,
            last_par: 0.0,
            tolerance: 0.0,
            curve_type: CurveType::OtherCurve,
            is_approx: false,
            result: None,
        }
    }

    pub fn from_plane(pl: GpAx3) -> Self {
        let direction = pl.direction();
        Self {
            plane: pl,
            direction,
            ..Self::new()
        }
    }

    pub fn from_plane_dir(pl: GpAx3, d: GpDir) -> Self {
        Self {
            plane: pl,
            direction: d,
            ..Self::new()
        }
    }

    pub fn get_plane(&self) -> &GpAx3 {
        &self.plane
    }
    pub fn get_direction(&self) -> &GpDir {
        &self.direction
    }
    pub fn get_result(&self) -> Option<&Arc<dyn Curve>> {
        self.result.as_ref()
    }
    pub fn get_type(&self) -> CurveType {
        self.curve_type
    }
    pub fn first_parameter(&self) -> f64 {
        if self.keep_param || self.is_approx {
            self.curve
                .as_ref()
                .map(|c| c.first_parameter())
                .unwrap_or(self.first_par)
        } else {
            self.first_par
        }
    }
    pub fn last_parameter(&self) -> f64 {
        if self.keep_param || self.is_approx {
            self.curve
                .as_ref()
                .map(|c| c.last_parameter())
                .unwrap_or(self.last_par)
        } else {
            self.last_par
        }
    }

    /// `GetTrimmedResult` (`cxx:1365-1428`).
    fn get_trimmed_result(&mut self, proj: Arc<dyn Curve>) {
        self.first_par = proj.first_parameter();
        self.last_par = proj.last_parameter();
        let Some(curve) = self.curve.clone() else {
            self.result = Some(proj);
            return;
        };
        if !precision::Precision::is_infinite(curve.first_parameter()) {
            let a_p = project_pnt(
                &self.plane,
                &self.direction,
                &curve.d0(curve.first_parameter()),
            );
            self.first_par = param_on_result(proj.as_ref(), &a_p).unwrap_or(self.first_par);
        }
        if !precision::Precision::is_infinite(curve.last_parameter()) {
            let a_p = project_pnt(
                &self.plane,
                &self.direction,
                &curve.d0(curve.last_parameter()),
            );
            self.last_par = param_on_result(proj.as_ref(), &a_p).unwrap_or(self.last_par);
        }
        self.result = Some(Arc::new(GeomTrimmedCurve::new(
            proj,
            self.first_par,
            self.last_par,
        )));
    }

    /// `BuildByApprox` (`cxx:1546-1567`).
    fn build_by_approx(&mut self, limit: f64) {
        self.curve_type = CurveType::BSplineCurve;
        let Some(curve) = self.curve.clone() else {
            return;
        };
        let approx = if precision::Precision::is_infinite(curve.first_parameter())
            || precision::Precision::is_infinite(curve.last_parameter())
        {
            let f = (-limit).max(curve.first_parameter());
            let l = limit.min(curve.last_parameter());
            let trimmed: Arc<dyn Curve> = Arc::new(GeomTrimmedCurve::new(curve, f, l));
            perform_approx(trimmed.as_ref(), &self.plane, &self.direction)
        } else {
            perform_approx(curve.as_ref(), &self.plane, &self.direction)
        };
        if let Some(bsp) = approx {
            self.first_par = bsp.first_parameter();
            self.last_par = bsp.last_parameter();
            self.result = Some(Arc::new(bsp));
        }
    }

    /// `Load(C, Tolerance, KeepParametrization)` (`cxx:513-968`).
    pub fn load(&mut self, c: Arc<dyn Curve>, tolerance: f64, keep_param: bool) {
        self.curve = Some(Arc::clone(&c));
        self.curve_type = CurveType::OtherCurve;
        self.is_approx = false;
        self.tolerance = tolerance;
        self.keep_param = keep_param;
        self.result = None;

        match curve_type(c.as_ref()) {
            CurveType::Line => self.load_line(c.as_ref()),
            CurveType::Circle | CurveType::Ellipse => self.load_conic(c.as_ref()),
            CurveType::Parabola => self.load_parabola(c.as_ref()),
            CurveType::Hyperbola => self.load_hyperbola(c.as_ref()),
            CurveType::BezierCurve => self.load_bezier(c.as_ref()),
            CurveType::BSplineCurve => self.load_bspline(c.as_ref()),
            _ => {
                self.keep_param = true;
                self.is_approx = true;
                self.curve_type = CurveType::BSplineCurve;
                if let Some(bsp) = perform_approx(c.as_ref(), &self.plane, &self.direction) {
                    self.result = Some(Arc::new(bsp));
                }
            }
        }
    }

    fn load_line(&mut self, c: &dyn Curve) {
        let Some(l) = c.gp_line() else {
            return;
        };
        let xc = project_vec(
            &self.plane,
            &self.direction,
            &GpVec::from_xyz(l.direction().xyz()),
        );
        if xc.magnitude() < CONFUSION {
            self.curve_type = CurveType::BSplineCurve;
            let p = project_pnt(&self.plane, &self.direction, &l.location());
            let poles = vec![p, p];
            let knots = vec![c.first_parameter(), c.last_parameter()];
            let mults = vec![2, 2];
            if let Ok(bsp) = GeomBSplineCurve::from_poles_knots_mults(poles, knots, mults, 1) {
                self.result = Some(Arc::new(bsp));
            }
        } else if (xc.magnitude() - 1.0).abs() < CONFUSION {
            self.curve_type = CurveType::Line;
            let p = project_pnt(&self.plane, &self.direction, &l.location());
            self.first_par = c.first_parameter();
            self.last_par = c.last_parameter();
            let dir = GpDir::from_vec(&xc).expect("non-null Xc");
            let a_line = GpLin::from_pnt_dir(p, dir);
            let geom: Arc<dyn Curve> = Arc::new(GeomLine::new(a_line));
            self.result = Some(Arc::new(GeomTrimmedCurve::new(
                geom,
                c.first_parameter(),
                c.last_parameter(),
            )));
        } else {
            self.curve_type = CurveType::Line;
            let p = project_pnt(&self.plane, &self.direction, &l.location());
            let dir = GpDir::from_vec(&xc).expect("non-null Xc");
            let a_line = GpLin::from_pnt_dir(p, dir);
            let p1 = project_pnt(&self.plane, &self.direction, &c.d0(c.first_parameter()));
            let p2 = project_pnt(&self.plane, &self.direction, &c.d0(c.last_parameter()));
            self.first_par =
                GpVec::from_xyz(a_line.direction().xyz()).dot(&GpVec::from_pnts(&p, &p1));
            self.last_par =
                GpVec::from_xyz(a_line.direction().xyz()).dot(&GpVec::from_pnts(&p, &p2));
            let geom_line: Arc<dyn Curve> = Arc::new(GeomLine::new(a_line));
            if !self.keep_param {
                self.result = Some(Arc::new(GeomTrimmedCurve::new(
                    geom_line,
                    self.first_par,
                    self.last_par,
                )));
            } else {
                self.curve_type = CurveType::BSplineCurve;
                let trimmed = GeomTrimmedCurve::new(geom_line, self.first_par, self.last_par);
                if let Ok(bsp) =
                    curve_to_bspline_curve(&trimmed, ParameterisationType::TgtThetaOver2)
                {
                    let mut knots = bsp.knot_sequence_or_knots();
                    reparametrize(c.first_parameter(), c.last_parameter(), &mut knots);
                    if let Ok(new_bsp) = GeomBSplineCurve::from_poles_knots_mults(
                        bsp.poles_vec(),
                        knots,
                        bsp.multiplicities().to_vec(),
                        bsp.degree(),
                    ) {
                        self.result = Some(Arc::new(new_bsp));
                    } else {
                        self.result = Some(Arc::new(bsp));
                    }
                }
            }
        }
    }

    /// Circle / Ellipse (`cxx:636-803`): orthogonal KeepParam arm, else approx.
    fn load_conic(&mut self, c: &dyn Curve) {
        let (axis, r1, r2, is_circle) = if let Some(circ) = c.gp_circ() {
            (circ.position().clone(), circ.radius(), circ.radius(), true)
        } else if let Some(e) = c.gp_ellipse() {
            (e.position().clone(), e.major_radius(), e.minor_radius(), false)
        } else {
            return;
        };
        let _ = is_circle;
        let vdx = project_vec(
            &self.plane,
            &self.direction,
            &GpVec::from_xyz(axis.x_direction().xyz()),
        );
        let vdy = project_vec(
            &self.plane,
            &self.direction,
            &GpVec::from_xyz(axis.y_direction().xyz()),
        );
        let tol2 = self.tolerance * self.tolerance;
        if vdx.square_magnitude() < tol2
            || vdy.square_magnitude() < tol2
            || vdx.cross_square_magnitude(&vdy) < tol2
        {
            self.is_approx = true;
        }
        if !self.is_approx {
            if let (Ok(dx), Ok(dy)) = (GpDir::from_vec(&vdx), GpDir::from_vec(&vdy)) {
                if self.keep_param && !dx.is_normal_tol(&dy, ANGULAR) {
                    self.is_approx = true;
                } else if !self.keep_param {
                    // UNPORTED Jacobi canonicalisation (`cxx:688-738`).
                    self.is_approx = true;
                } else {
                    let o = axis.location();
                    let p = project_pnt(&self.plane, &self.direction, &o);
                    let px = project_pnt(
                        &self.plane,
                        &self.direction,
                        &o.translated_vec(
                            &GpVec::from_xyz(axis.x_direction().xyz()).multiplied_scalar(r1),
                        ),
                    );
                    let py = project_pnt(
                        &self.plane,
                        &self.direction,
                        &o.translated_vec(
                            &GpVec::from_xyz(axis.y_direction().xyz()).multiplied_scalar(r2),
                        ),
                    );
                    let major = p.distance(&px);
                    let minor = p.distance(&py);
                    if let Ok(n) = dx.crossed(&dy) {
                        if let Ok(axe) = GpAx2::new(p, n, dx) {
                            if (major - minor).abs() < CONFUSION {
                                self.curve_type = CurveType::Circle;
                                self.result =
                                    Some(Arc::new(GeomCircle::new(GpCirc::new(axe, major))));
                            } else if major > minor {
                                self.curve_type = CurveType::Ellipse;
                                self.result = Some(Arc::new(GeomEllipse::new(GpElips::new(
                                    axe, major, minor,
                                ))));
                            } else {
                                self.is_approx = true;
                            }
                        } else {
                            self.is_approx = true;
                        }
                    } else {
                        self.is_approx = true;
                    }
                }
            } else {
                self.is_approx = true;
            }
        }
        if self.is_approx {
            self.curve_type = CurveType::BSplineCurve;
            if let Some(bsp) = perform_approx(c, &self.plane, &self.direction) {
                self.result = Some(Arc::new(bsp));
            }
        } else if let Some(result_curve) = self.result.clone() {
            let a_pnt_first =
                project_pnt(&self.plane, &self.direction, &c.d0(c.first_parameter()));
            let a_pnt_last =
                project_pnt(&self.plane, &self.direction, &c.d0(c.last_parameter()));
            self.first_par =
                param_on_result(result_curve.as_ref(), &a_pnt_first).unwrap_or(c.first_parameter());
            self.last_par =
                param_on_result(result_curve.as_ref(), &a_pnt_last).unwrap_or(c.last_parameter());
            while self.last_par <= self.first_par {
                self.last_par += std::f64::consts::TAU;
            }
        }
    }

    fn load_parabola(&mut self, c: &dyn Curve) {
        let Some(parab) = c.gp_parabola() else {
            return;
        };
        let axe_ref = parab.position();
        let xc = project_vec(
            &self.plane,
            &self.direction,
            &GpVec::from_xyz(axe_ref.x_direction().xyz()),
        );
        let yc = project_vec(
            &self.plane,
            &self.direction,
            &GpVec::from_xyz(axe_ref.y_direction().xyz()),
        );
        let p = project_pnt(&self.plane, &self.direction, &axe_ref.location());
        self.is_approx = false;
        let mut geom: Option<Arc<dyn Curve>> = None;
        if (yc.magnitude() - 1.0).abs() < CONFUSION && xc.magnitude() < CONFUSION {
            self.curve_type = CurveType::Line;
            if let Ok(dir) = GpDir::from_vec(&yc) {
                geom = Some(Arc::new(GeomLine::new(GpLin::from_pnt_dir(p, dir))));
            }
        } else if let (Ok(dx), Ok(dy)) = (GpDir::from_vec(&xc), GpDir::from_vec(&yc)) {
            if dx.is_normal_tol(&dy, ANGULAR) {
                self.curve_type = CurveType::Parabola;
                let f = parab.focal / xc.magnitude();
                if let Ok(n) = dx.crossed(&dy) {
                    if let Ok(ax2) = GpAx2::new(p, n, dx) {
                        geom = Some(Arc::new(GeomParabola::new(GpParab::new(ax2, f))));
                    }
                }
            } else if yc.magnitude() < CONFUSION || yc.is_parallel_ang(&xc, ANGULAR) {
                self.is_approx = true;
            } else {
                // UNPORTED BuildParabolaByApex / KeepParam force approx.
                self.is_approx = true;
            }
        } else {
            self.is_approx = true;
        }
        if !self.is_approx {
            if let Some(g) = geom {
                self.get_trimmed_result(g);
            }
        } else {
            self.build_by_approx(PARABOLA_LIMIT);
        }
    }

    fn load_hyperbola(&mut self, c: &dyn Curve) {
        let Some(hypr) = c.gp_hyperbola() else {
            return;
        };
        let axe_ref = hypr.pos;
        let xc = project_vec(
            &self.plane,
            &self.direction,
            &GpVec::from_xyz(axe_ref.x_direction().xyz()),
        );
        let yc = project_vec(
            &self.plane,
            &self.direction,
            &GpVec::from_xyz(axe_ref.y_direction().xyz()),
        );
        let p = project_pnt(&self.plane, &self.direction, &axe_ref.location());
        let a_r1 = hypr.major_radius;
        let a_r2 = hypr.minor_radius;
        let z = self.plane.direction();
        self.is_approx = false;
        let mut geom: Option<Arc<dyn Curve>> = None;
        if xc.magnitude() < CONFUSION {
            self.curve_type = CurveType::Hyperbola;
            let x = GpDir::from_vec(&yc.crossed(&GpVec::from_xyz(z.xyz())))
                .unwrap_or_else(|_| *self.plane.x_direction());
            if let Ok(ax2) = GpAx2::new(p, z, x) {
                geom = Some(Arc::new(GeomHyperbola::new(GpHypr::new(
                    ax2,
                    0.0,
                    a_r2 * yc.magnitude(),
                ))));
            }
        } else if yc.magnitude() < CONFUSION {
            self.curve_type = CurveType::Hyperbola;
            if let Ok(dx) = GpDir::from_vec(&xc) {
                if let Ok(ax2) = GpAx2::new(p, z, dx) {
                    geom = Some(Arc::new(GeomHyperbola::new(GpHypr::new(
                        ax2,
                        a_r1 * xc.magnitude(),
                        0.0,
                    ))));
                }
            }
        } else if let (Ok(dx), Ok(dy)) = (GpDir::from_vec(&xc), GpDir::from_vec(&yc)) {
            if dx.is_normal_tol(&dy, ANGULAR) {
                self.curve_type = CurveType::Hyperbola;
                if let Ok(n) = dx.crossed(&dy) {
                    if let Ok(ax2) = GpAx2::new(p, n, dx) {
                        geom = Some(Arc::new(GeomHyperbola::new(GpHypr::new(
                            ax2,
                            a_r1 * xc.magnitude(),
                            a_r2 * yc.magnitude(),
                        ))));
                    }
                }
            } else {
                self.is_approx = true;
            }
        } else {
            self.is_approx = true;
        }
        if !self.is_approx {
            if let Some(g) = geom {
                self.get_trimmed_result(g);
            }
        } else {
            self.build_by_approx(HYPERBOLA_LIMIT);
        }
    }

    fn load_bezier(&mut self, c: &dyn Curve) {
        let Some(poles) = c.bezier_poles() else {
            return;
        };
        self.keep_param = true;
        self.is_approx = false;
        self.curve_type = CurveType::BezierCurve;
        let uv: Vec<GpPnt> = poles
            .iter()
            .map(|p| project_pnt(&self.plane, &self.direction, p))
            .collect();
        if let Ok(b) = GeomBezierCurve::new(uv) {
            self.result = Some(Arc::new(b));
        }
    }

    fn load_bspline(&mut self, c: &dyn Curve) {
        let (Some(poles), Some(knots), Some(degree)) =
            (c.bspline_poles(), c.bspline_knots(), c.nurbs_degree())
        else {
            return;
        };
        self.keep_param = true;
        self.is_approx = false;
        self.curve_type = CurveType::BSplineCurve;
        let proj_poles: Vec<GpPnt> = poles
            .iter()
            .map(|p| project_pnt(&self.plane, &self.direction, p))
            .collect();
        let mut mults = vec![1i32; knots.len()];
        if !mults.is_empty() {
            mults[0] = degree as i32 + 1;
            let last = mults.len() - 1;
            mults[last] = degree as i32 + 1;
        }
        if let Ok(mut bs) =
            GeomBSplineCurve::from_poles_knots_mults(proj_poles, knots.to_vec(), mults, degree)
        {
            if c.is_periodic() {
                bs.set_periodic();
            }
            self.result = Some(Arc::new(bs));
        }
    }
}

impl Default for ProjectOnPlane {
    fn default() -> Self {
        Self::new()
    }
}

fn param_on_result(c: &dyn Curve, p: &GpPnt) -> Option<f64> {
    if let Some(l) = c.gp_line() {
        return Some(occt_core::elib::clib::line_parameter(&l, p));
    }
    if let Some(circ) = c.gp_circ() {
        return Some(occt_core::elib::clib::circle_parameter(
            &circ.position(),
            p,
        ));
    }
    if let Some(e) = c.gp_ellipse() {
        return Some(occt_core::elib::clib::parameter_elips(&e, p));
    }
    if let Some(pr) = c.gp_parabola() {
        return Some(occt_core::elib::clib::parameter_parab(&pr, p));
    }
    if let Some(h) = c.gp_hyperbola() {
        return Some(occt_core::elib::clib::parameter_hypr(&h, p));
    }
    None
}

trait BsplineAccess {
    fn poles_vec(&self) -> Vec<GpPnt>;
    fn knot_sequence_or_knots(&self) -> Vec<f64>;
}

impl BsplineAccess for GeomBSplineCurve {
    fn poles_vec(&self) -> Vec<GpPnt> {
        self.poles.clone()
    }
    fn knot_sequence_or_knots(&self) -> Vec<f64> {
        self.knots.clone()
    }
}

impl Curve for ProjectOnPlane {
    fn d0(&self, u: f64) -> GpPnt {
        if let Some(r) = &self.result {
            if !self.keep_param && !self.is_approx {
                return r.d0(u);
            }
        }
        let c = self.curve.as_ref().expect("Load before eval");
        on_plane_value(u, c.as_ref(), &self.plane, &self.direction)
    }
    fn d1(&self, u: f64) -> (GpPnt, GpVec) {
        if let Some(r) = &self.result {
            if !self.keep_param && !self.is_approx {
                return r.d1(u);
            }
        }
        let c = self.curve.as_ref().expect("Load before eval");
        on_plane_d1(u, c.as_ref(), &self.plane, &self.direction)
    }
    fn d2(&self, u: f64) -> (GpPnt, GpVec, GpVec) {
        if let Some(r) = &self.result {
            if !self.keep_param && !self.is_approx {
                return r.d2(u);
            }
        }
        let c = self.curve.as_ref().expect("Load before eval");
        on_plane_d2(u, c.as_ref(), &self.plane, &self.direction)
    }
    fn first_parameter(&self) -> f64 {
        ProjectOnPlane::first_parameter(self)
    }
    fn last_parameter(&self) -> f64 {
        ProjectOnPlane::last_parameter(self)
    }
    fn continuity(&self) -> u8 {
        self.curve.as_ref().map(|c| c.continuity()).unwrap_or(0)
    }
    fn transform(&mut self, t: &GpTrsf) {
        if let Some(c) = &self.curve {
            let mut nc = c.clone_dyn();
            nc.transform(t);
            self.curve = Some(Arc::from(nc));
        }
        self.plane.transform(t);
        self.direction.transform(t);
    }
    fn reverse(&mut self) {
        if let Some(c) = &self.curve {
            let mut nc = c.clone_dyn();
            nc.reverse();
            self.curve = Some(Arc::from(nc));
        }
    }
    fn clone_dyn(&self) -> Box<dyn Curve> {
        Box::new(Self {
            plane: self.plane,
            direction: self.direction,
            curve: self.curve.clone(),
            keep_param: self.keep_param,
            first_par: self.first_par,
            last_par: self.last_par,
            tolerance: self.tolerance,
            curve_type: self.curve_type,
            is_approx: self.is_approx,
            result: self.result.clone(),
        })
    }
    fn gp_line(&self) -> Option<GpLin> {
        self.result.as_ref().and_then(|r| r.gp_line())
    }
    fn gp_circ(&self) -> Option<GpCirc> {
        self.result.as_ref().and_then(|r| r.gp_circ())
    }
    fn gp_ellipse(&self) -> Option<GpElips> {
        self.result.as_ref().and_then(|r| r.gp_ellipse())
    }
    fn gp_parabola(&self) -> Option<GpParab> {
        self.result.as_ref().and_then(|r| r.gp_parabola())
    }
    fn gp_hyperbola(&self) -> Option<GpHypr> {
        self.result.as_ref().and_then(|r| r.gp_hyperbola())
    }
}

/// `ProjLib::MakePCurveOfType` (`ProjLib.cxx:183-213`).
pub fn make_pcurve_of_type(
    pc: &crate::projlib::ProjectedCurve,
) -> Option<Arc<dyn occt_geom2d::Curve2d>> {
    use occt_geom2d::{
        Geom2dCircle, Geom2dEllipse, Geom2dHyperbola, Geom2dLine, Geom2dParabola,
    };
    match pc.get_type() {
        CurveType::Line => pc
            .line()
            .ok()
            .map(|l| Arc::new(Geom2dLine::new(*l.position())) as _),
        CurveType::Circle => pc
            .circle()
            .ok()
            .map(|c| Arc::new(Geom2dCircle::new(c)) as _),
        CurveType::Ellipse => pc
            .ellipse()
            .ok()
            .map(|e| Arc::new(Geom2dEllipse::new(e)) as _),
        CurveType::Parabola => pc
            .parabola()
            .ok()
            .map(|p| Arc::new(Geom2dParabola::new(p)) as _),
        CurveType::Hyperbola => pc
            .hyperbola()
            .ok()
            .map(|h| Arc::new(Geom2dHyperbola::new(h)) as _),
        CurveType::BSplineCurve => pc.bspline().map(|b| b as _),
        _ => None,
    }
}
