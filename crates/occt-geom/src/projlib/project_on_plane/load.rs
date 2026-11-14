//! `ProjLib_ProjectOnPlane` Load arms (`cxx:513-968` elementary / spline).
use std::sync::Arc;
use occt_core::bspl::knots::reparametrize;
use occt_core::convert::ParameterisationType;
use occt_core::gp::{
    GpAx1, GpAx2, GpCirc, GpDir, GpElips, GpHypr, GpLin, GpParab, GpPnt, GpTrsf, GpTrsf2d, GpVec,
};
use occt_core::kernel::geomabs::CurveType;
use occt_core::precision::{self, ANGULAR, CONFUSION, PCONFUSION};
use occt_math::{BrentMinimum, Jacobi, MathMatrix};
use crate::bspline_curve::GeomBSplineCurve;
use crate::circle::GeomCircle;
use crate::convert_bspl::curve_to_bspline_curve;
use crate::curve::Curve;
use crate::ellipse::GeomEllipse;
use crate::geom_lprop::ClProps;
use crate::hyperbola::GeomHyperbola;
use crate::line::GeomLine;
use crate::parabola::GeomParabola;
use crate::trimmed::GeomTrimmedCurve;
use crate::GeomBezierCurve;
use super::{
    param_on_result, perform_approx, project_pnt, project_vec, ProjectOnPlane, BsplineAccess,
    HYPERBOLA_LIMIT, PARABOLA_LIMIT,
};

impl ProjectOnPlane {
    pub(super) fn load_line(&mut self, c: &dyn Curve) {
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

    /// Circle / Ellipse (`cxx:636-803`): KeepParam orthogonal arm or Jacobi.
    pub(super) fn load_conic(&mut self, c: &dyn Curve) {
        let (axis, r1, r2) = if let Some(circ) = c.gp_circ() {
            (circ.position().clone(), circ.radius(), circ.radius())
        } else if let Some(e) = c.gp_ellipse() {
            (e.position().clone(), e.major_radius(), e.minor_radius())
        } else {
            return;
        };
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
            if let (Ok(mut dx), Ok(mut dy)) = (GpDir::from_vec(&vdx), GpDir::from_vec(&vdy)) {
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
                let mut major = p.distance(&px);
                let mut minor = p.distance(&py);
                if self.keep_param {
                    self.is_approx = !dx.is_normal_tol(&dy, ANGULAR);
                } else {
                    // Jacobi canonicalisation (`cxx:688-738`).
                    let mut matr_a = MathMatrix::new(1, 2, 1, 2);
                    matr_a.set_value(1, 1, self.plane.x_direction().xyz().dot(&vdx.xyz()));
                    matr_a.set_value(1, 2, self.plane.x_direction().xyz().dot(&vdy.xyz()));
                    matr_a.set_value(2, 1, self.plane.y_direction().xyz().dot(&vdx.xyz()));
                    matr_a.set_value(2, 2, self.plane.y_direction().xyz().dot(&vdy.xyz()));
                    let mut matr_delta2 = MathMatrix::with_init(1, 2, 1, 2, 0.0);
                    matr_delta2.set_value(1, 1, 1.0 / (r1 * r1));
                    matr_delta2.set_value(2, 2, 1.0 / (r2 * r2));
                    match matr_a.inverted() {
                        Ok(a_inv) => {
                            let matr_m = a_inv
                                .transposed()
                                .multiplied_mat(&matr_delta2)
                                .multiplied_mat(&a_inv);
                            let eigen = Jacobi::new(&matr_m);
                            if eigen.is_done {
                                minor = 1.0 / eigen.values.value(1).sqrt();
                                major = 1.0 / eigen.values.value(2).sqrt();
                                let ev = &eigen.vectors;
                                let mut trsf_in_plane = GpTrsf2d::identity();
                                if trsf_in_plane
                                    .set_values(
                                        ev.value(1, 2),
                                        ev.value(1, 1),
                                        0.0,
                                        ev.value(2, 2),
                                        ev.value(2, 1),
                                        0.0,
                                    )
                                    .is_ok()
                                {
                                    let mut rot = GpTrsf::identity();
                                    if rot
                                        .set_rotation_ax1(
                                            &GpAx1::new(p, self.plane.direction()),
                                            trsf_in_plane.rotation_part(),
                                        )
                                        .is_ok()
                                    {
                                        let mut nx = *self.plane.x_direction();
                                        let mut ny = *self.plane.y_direction();
                                        nx.transform(&rot);
                                        ny.transform(&rot);
                                        dx = nx;
                                        dy = ny;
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
                        Err(_) => {
                            self.is_approx = true;
                        }
                    }
                }
                if !self.is_approx {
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

    pub(super) fn load_parabola(&mut self, c: &dyn Curve) {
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
            } else if !self.keep_param {
                // `BuildParabolaByApex` (`cxx:835-838`).
                match self.build_parabola_by_apex() {
                    Some(g) => geom = Some(g),
                    None => self.is_approx = true,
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
            self.build_by_approx(PARABOLA_LIMIT);
        }
    }

    pub(super) fn load_hyperbola(&mut self, c: &dyn Curve) {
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
            } else if yc.magnitude() < CONFUSION || yc.is_parallel_ang(&xc, ANGULAR) {
                self.is_approx = true;
            } else if !self.keep_param {
                // `BuildHyperbolaByApex` (`cxx:895-898`).
                match self.build_hyperbola_by_apex() {
                    Some(g) => geom = Some(g),
                    None => self.is_approx = true,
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

    /// `BuildParabolaByApex` (`cxx:1432-1487`).
    pub(super) fn build_parabola_by_apex(&mut self) -> Option<Arc<dyn Curve>> {
        let a_f = self.curve.as_ref()?.gp_parabola()?.focal;
        let saved = self.curve_type;
        self.curve_type = CurveType::OtherCurve;
        let proj = self.clone_for_props();
        self.curve_type = saved;
        let mut props = ClProps::new(&proj, 0.0, 2, CONFUSION).ok()?;
        let mut solver = BrentMinimum::with_tolerance(PCONFUSION);
        let done = solver.perform_fallible(
            &mut |x| {
                props.set_parameter(x);
                props.curvature().ok().map(|c| -c)
            },
            -10.0 * a_f,
            0.0,
            10.0 * a_f,
        );
        if !done {
            return None;
        }
        let a_t = solver.location()?;
        props.set_parameter(a_t);
        let a_p0 = props.value();
        let a_dy = props.d1();
        let an_y_dir = GpDir::from_vec(&a_dy).ok()?;
        let a_curv = props.curvature().ok()?;
        if precision::Precision::is_infinite(a_curv) || a_curv < CONFUSION {
            return None;
        }
        let an_x_dir = props.normal().ok()?;
        let an_x_line = GpLin::from_pnt_dir(a_p0, an_x_dir);
        let a_p1 = proj.d0(a_t + 10.0 * a_f);
        let an_x = occt_core::elib::clib::line_parameter(&an_x_line, &a_p1);
        let an_y = an_x_line.distance(&a_p1);
        let a_new_f = an_y * an_y / 4.0 / an_x;
        let an_n = an_x_dir.crossed(&an_y_dir).ok()?;
        let an_a2 = GpAx2::new(a_p0, an_n, an_x_dir).ok()?;
        if a_new_f <= 0.0 {
            return None;
        }
        self.curve_type = CurveType::Parabola;
        Some(Arc::new(GeomParabola::new(GpParab::new(an_a2, a_new_f))))
    }

    /// `BuildHyperbolaByApex` (`cxx:1491-1542`).
    pub(super) fn build_hyperbola_by_apex(&mut self) -> Option<Arc<dyn Curve>> {
        let hypr = self.curve.as_ref()?.gp_hyperbola()?;
        let saved = self.curve_type;
        self.curve_type = CurveType::OtherCurve;
        let proj = self.clone_for_props();
        self.curve_type = saved;
        let mut props = ClProps::new(&proj, 0.0, 2, CONFUSION).ok()?;
        let mut solver = BrentMinimum::with_tolerance(PCONFUSION);
        let done = solver.perform_fallible(
            &mut |x| {
                props.set_parameter(x);
                props.curvature().ok().map(|c| -c)
            },
            -5.0,
            0.0,
            5.0,
        );
        if !done {
            return None;
        }
        let a_t = solver.location()?;
        props.set_parameter(a_t);
        let a_curv = props.curvature().ok()?;
        if precision::Precision::is_infinite(a_curv) || a_curv < CONFUSION {
            return None;
        }
        let axe_ref = hypr.pos;
        let p = project_pnt(&self.plane, &self.direction, &axe_ref.location());
        let z = self.plane.direction();
        let a_p0 = props.value();
        let an_x_dir = GpDir::from_vec(&GpVec::from_pnts(&p, &a_p0)).ok()?;
        let an_y_dir = GpDir::from_vec(&props.d1()).ok()?;
        let a_maj_rad = p.distance(&a_p0);
        let a_p1 = proj.d0(a_t + 1.0);
        let a_v = GpVec::from_pnts(&p, &a_p1);
        let an_x = a_v.dot(&GpVec::from_xyz(an_x_dir.xyz()));
        let an_y = a_v.dot(&GpVec::from_xyz(an_y_dir.xyz()));
        let a_min_rad = an_y / (an_x * an_x / a_maj_rad / a_maj_rad - 1.0).sqrt();
        let an_a2 = GpAx2::new(p, z, an_x_dir).ok()?;
        self.curve_type = CurveType::Hyperbola;
        Some(Arc::new(GeomHyperbola::new(GpHypr::new(
            an_a2, a_maj_rad, a_min_rad,
        ))))
    }

    /// Shallow copy used by apex builders while `myType == OtherCurve`.
    pub(super) fn clone_for_props(&self) -> ProjectOnPlane {
        ProjectOnPlane {
            plane: self.plane,
            direction: self.direction,
            curve: self.curve.clone(),
            keep_param: self.keep_param,
            first_par: self.first_par,
            last_par: self.last_par,
            tolerance: self.tolerance,
            curve_type: CurveType::OtherCurve,
            is_approx: self.is_approx,
            result: self.result.clone(),
        }
    }

    pub(super) fn load_bezier(&mut self, c: &dyn Curve) {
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

    pub(super) fn load_bspline(&mut self, c: &dyn Curve) {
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

