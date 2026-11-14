//! `GeomAPI_PointsToBSplineSurface` — approximate a 2d point grid by a
//! B-spline surface.
//!
//! Source: `ModelingAlgorithms/TKGeomAlgo/GeomAPI/GeomAPI_PointsToBSplineSurface.cxx`
//! (`:311-481` `Init` with `thePeriodic`), declaration
//! `GeomAPI_PointsToBSplineSurface.hxx`.
//!
//! **Ported (faithful)**: `Init(Points, ParType, DegMin, DegMax, Continuity,
//! Tol3D, thePeriodic)` including the periodic second-pass tangency prep
//! (`BuildParameters` / `BuildPeriodicTangent`, `cxx:44-208` / `:414-460`).
//! Gordon Approx uses the non-periodic arm (`GeomFill_Gordon.cxx:148-158`).
//!
//! **Ported**: Z-grid `Init` (`cxx:679-900`) via 2d `AppDef_BSplineCompute`
//! plus `BSplCLib::IncreaseDegree` / `InsertKnots` on the X/Y pole lines.
//!
//! **Ported**: variational `Weight1/2/3` `Init` (`cxx:486-660`) via
//! [`Variational`](crate::app_def::variational::Variational).

use occt_core::approx::ApproxParametrizationType;
use occt_core::bspl::increase_degree::{increase_degree_count_knots, increase_degree_dim};
use occt_core::bspl::insert_knots::{insert_knots_dim, prepare_insert_knots};
use occt_core::gp::{GpPnt, GpPnt2d, GpVec};
use occt_core::kernel::geomabs::Shape;
use occt_core::precision::{epsilon, RESOLUTION};
use occt_math::vector::MathVector;

use crate::app_def::multi_line::MultiLine;
use crate::app_def::multi_point_constraint::MultiPointConstraint;
use crate::app_def::variational::Variational;
use crate::app_par_curves::constraint::{Constraint, ConstraintCouple};
use crate::app_par_curves::least_square::LeastSquare;
use crate::app_par_curves::multi_bspline_curve::MultiBSpCurve;
use crate::approx::bspl_compute_line::BsplComputeLine;
use crate::bspline_surface::GeomBSplineSurface;

/// `GeomAPI_PointsToBSplineSurface` (`hxx`): `mySurface` / `myIsDone`.
#[derive(Clone, Default)]
pub struct PointsToBSplineSurface {
    surface: Option<GeomBSplineSurface>,
    is_done: bool,
}

impl PointsToBSplineSurface {
    /// `GeomAPI_PointsToBSplineSurface()` (`cxx:214`).
    pub fn new() -> Self {
        Self {
            surface: None,
            is_done: false,
        }
    }

    /// `Init(Points, ParType, DegMin, DegMax, Continuity, Tol3D)` with
    /// `thePeriodic = false` (`cxx:311-481`).
    ///
    /// `points` is row-major: `points[i][j]` == OCCT `Points(i+1, j+1)`.
    pub fn init(
        &mut self,
        points: &[Vec<GpPnt>],
        par_type: ApproxParametrizationType,
        deg_min: i32,
        deg_max: i32,
        continuity: Shape,
        tol3d: f64,
    ) {
        self.init_with_periodic(points, par_type, deg_min, deg_max, continuity, tol3d, false);
    }

    /// `Init(..., thePeriodic)` (`cxx:311-481`).
    #[allow(clippy::too_many_arguments)]
    pub fn init_with_periodic(
        &mut self,
        points: &[Vec<GpPnt>],
        par_type: ApproxParametrizationType,
        deg_min: i32,
        deg_max: i32,
        continuity: Shape,
        tol3d: f64,
        the_periodic: bool,
    ) {
        self.is_done = false;
        self.surface = None;
        let Some(first_row) = points.first() else {
            return;
        };
        let ni = points.len();
        let nj = first_row.len();
        if ni == 0 || nj == 0 || points.iter().any(|row| row.len() != nj) {
            return;
        }

        // `int add = 1; if (thePeriodic) { add = 2; }` (`cxx:329-332`).
        let add: usize = if the_periodic { 2 } else { 1 };

        // `AppDef_MultiLine Line(Jmax - Jmin + 1);` (`cxx:333-348`).
        let mut line = MultiLine::with_size(nj);
        for j in 0..nj {
            let mut mp = MultiPointConstraint::with_size(ni + add - 1, 0);
            for i in 0..ni {
                mp.set_point((i + 1) as i32, &points[i][j]);
            }
            if the_periodic {
                // `MP.SetPoint(Imax + 1, Points(1, j));` (`cxx:343-346`).
                mp.set_point((ni + 1) as i32, &points[0][j]);
            }
            line.set_value((j + 1) as i32, &mp);
        }

        let tol2d = tol3d;
        let nbit = 2;
        let use_squares = tol3d <= 1.0e-3;
        let mut computer = BsplComputeLine::with_settings(
            deg_min, deg_max, tol3d, tol2d, nbit, true, par_type, use_squares,
        );
        computer.set_continuity(continuity_index(continuity));
        if tol3d <= 0.0 {
            computer.interpol(&line);
        } else {
            computer.perform(&line);
        }

        let the_curve = computer.value();
        let v_degree = the_curve.degree();
        let v_knots = the_curve.knots().to_vec();
        let v_mults = the_curve.multiplicities().to_vec();
        let nb_v_poles = the_curve.base().nb_poles();
        // `nbisosu = Imax - Imin + add` (`cxx:395`).
        let nbisosu = ni + add - 1;

        // `AppDef_MultiLine Line2(nbisosu);` (`cxx:395-407`).
        let mut line2 = MultiLine::with_size(nbisosu);
        for i in 1..=nbisosu as i32 {
            let poles = the_curve.base().curve3d(i);
            let mut mp = MultiPointConstraint::with_size(poles.len(), 0);
            for (j, pole) in poles.iter().enumerate() {
                mp.set_point((j + 1) as i32, pole);
            }
            line2.set_value(i, &mp);
        }

        let mut computer2 = BsplComputeLine::with_settings(
            deg_min, deg_max, tol3d, tol2d, nbit, true, par_type, use_squares,
        );
        computer2.set_continuity(continuity_index(continuity));
        if tol3d <= 0.0 {
            // `cxx:414-418`.
            if the_periodic {
                computer2.set_periodic(the_periodic);
            }
            computer2.interpol(&line2);
        } else {
            // `cxx:422-460`.
            if the_periodic && line2.nb_multi_points() > 2 {
                computer2.set_periodic(the_periodic);
                let a_pars = build_parameters(&line2, par_type);
                let a_tang = build_periodic_tangent(&line2, &a_pars);
                let poles_upper = the_curve.base().nb_poles() as i32;

                let ind = 1i32;
                let poles = the_curve.base().curve3d(ind);
                let mut mp1 = MultiPointConstraint::with_size(poles.len(), 0);
                for (j, pole) in poles.iter().enumerate() {
                    let jj = (j + 1) as i32;
                    mp1.set_point(jj, pole);
                    let k = 3 * j;
                    let a_t = GpVec::new(
                        a_tang.value(k + 1),
                        a_tang.value(k + 2),
                        a_tang.value(k + 3),
                    );
                    mp1.set_tang(jj, &a_t);
                }
                line2.set_value(ind, &mp1);

                let ind = line2.nb_multi_points() as i32;
                let poles = the_curve.base().curve3d(ind);
                let mut mp2 = MultiPointConstraint::with_size(poles.len(), 0);
                for (j, pole) in poles.iter().enumerate() {
                    let jj = (j + 1) as i32;
                    mp2.set_point(jj, pole);
                    let k = 3 * j;
                    let a_t = GpVec::new(
                        a_tang.value(k + 1),
                        a_tang.value(k + 2),
                        a_tang.value(k + 3),
                    );
                    mp2.set_tang(jj, &a_t);
                }
                let _ = poles_upper;
                line2.set_value(ind, &mp2);
            }
            computer2.perform(&line2);
        }

        let the_curve2 = computer2.value();
        let u_degree = the_curve2.degree();
        let u_knots = the_curve2.knots().to_vec();
        let u_mults = the_curve2.multiplicities().to_vec();
        let nb_u_poles = the_curve2.base().nb_poles();

        // `ThePoles(i, j) = Poles2(i)` after `TheCurve2.Curve(j, Poles2)`
        // (`cxx:465-473`).
        let mut the_poles = vec![vec![GpPnt::zero(); nb_v_poles]; nb_u_poles];
        for j in 1..=nb_v_poles as i32 {
            let poles2 = the_curve2.base().curve3d(j);
            for (i, pole) in poles2.iter().enumerate() {
                the_poles[i][(j - 1) as usize] = *pole;
            }
        }

        let mut surface = GeomBSplineSurface::from_poles_knots_mults(
            the_poles,
            u_knots,
            v_knots,
            u_mults,
            v_mults,
            u_degree as usize,
            v_degree as usize,
        )
        .ok();
        // `if (thePeriodic && Line2.NbMultiPoints() > 2) mySurface->SetUPeriodic();`
        // (`cxx:476-479`).
        if the_periodic && line2.nb_multi_points() > 2 {
            if let Some(ref mut s) = surface {
                s.set_u_periodic();
            }
        }
        self.surface = surface;
        // `myIsDone = true;` (`cxx:481`) is unconditional in OCCT.
        self.is_done = true;
    }

    /// `Init(ZPoints, X0, dX, Y0, dY, DegMin, DegMax, Continuity, Tol3D)`
    /// (`cxx:679-900`).
    ///
    /// `z_points` is row-major: `z_points[i][j]` == OCCT `ZPoints(i+1, j+1)`.
    #[allow(clippy::too_many_arguments)]
    pub fn init_z_points(
        &mut self,
        z_points: &[Vec<f64>],
        x0: f64,
        dx: f64,
        y0: f64,
        dy: f64,
        deg_min: i32,
        deg_max: i32,
        continuity: Shape,
        tol3d: f64,
    ) {
        self.is_done = false;
        self.surface = None;
        let Some(first_row) = z_points.first() else {
            return;
        };
        let ni = z_points.len();
        let nj = first_row.len();
        if ni == 0 || nj == 0 || z_points.iter().any(|row| row.len() != nj) {
            return;
        }

        let tol2d = tol3d;
        let a_v_span = (nj as i32 - 1).max(0);
        let mut length = dy * (nj as i32 - 1).max(0) as f64;

        // first approximate the U isos (`cxx:700-719`).
        let mut line = MultiLine::with_size(nj);
        let mut param = MathVector::new(1, nj);
        for j in 0..nj {
            let mut mp = MultiPointConstraint::with_size(0, ni);
            for i in 0..ni {
                mp.set_point2d((i + 1) as i32, &GpPnt2d::new(0.0, z_points[i][j]));
            }
            param.set_value(
                j + 1,
                if a_v_span > 0 {
                    j as f64 / a_v_span as f64
                } else {
                    0.0
                },
            );
            line.set_value((j + 1) as i32, &mp);
        }

        // `AppDef_BSplineCompute TheComputer(Param, ..., 0, true, true)`
        // (`cxx:721`).
        let mut computer = BsplComputeLine::from_parameters(
            &param, deg_min, deg_max, tol3d, tol2d, 0, true, true,
        );
        computer.set_continuity(continuity_index(continuity));
        if tol3d <= 0.0 {
            computer.interpol(&line);
        } else {
            computer.perform(&line);
        }

        let the_curve = computer.value();
        let v_degree = the_curve.degree();
        let nk = the_curve.knots().len();
        let nb_v_poles = the_curve.base().nb_poles();

        let (y_poles, mut v_knots, v_mults) =
            match lift_coord_poles(y0, length, v_degree, &the_curve) {
                Some(v) => v,
                None => return,
            };
        for i in 0..nk {
            v_knots[i] = y0 + length * v_knots[i];
        }

        let nbisosu = ni;
        let mut line2 = MultiLine::with_size(nbisosu);
        let mut param2 = MathVector::new(1, nbisosu);
        let a_u_span = (nbisosu as i32 - 1).max(0);
        length = dx * (ni as i32 - 1).max(0) as f64;

        for i in 1..=nbisosu as i32 {
            let poles = the_curve.base().curve2d(i);
            let mut mp = MultiPointConstraint::with_size(0, poles.len());
            for (j, pole) in poles.iter().enumerate() {
                mp.set_point2d((j + 1) as i32, &GpPnt2d::new(0.0, pole.y()));
            }
            param2.set_value(
                i as usize,
                if a_u_span > 0 {
                    (i - 1) as f64 / a_u_span as f64
                } else {
                    0.0
                },
            );
            line2.set_value(i, &mp);
        }

        let mut computer2 = BsplComputeLine::from_parameters(
            &param2, deg_min, deg_max, tol3d, tol2d, 0, true, true,
        );
        if tol3d <= 0.0 {
            computer2.interpol(&line2);
        } else {
            computer2.perform(&line2);
        }

        let the_curve2 = computer2.value();
        let u_degree = the_curve2.degree();
        let nk2 = the_curve2.knots().len();
        let nb_u_poles = the_curve2.base().nb_poles();

        let (x_poles, mut u_knots, u_mults) =
            match lift_coord_poles(x0, length, u_degree, &the_curve2) {
                Some(v) => v,
                None => return,
            };
        for i in 0..nk2 {
            u_knots[i] = x0 + length * u_knots[i];
        }

        // `ThePoles(i, j).SetCoord(XPoles(i), YPoles(j), Poles2(i).Y())`
        // (`cxx:886-894`).
        let mut the_poles = vec![vec![GpPnt::zero(); nb_v_poles]; nb_u_poles];
        for j in 1..=nb_v_poles as i32 {
            let poles2 = the_curve2.base().curve2d(j);
            for (i, pole) in poles2.iter().enumerate() {
                the_poles[i][(j - 1) as usize] =
                    GpPnt::new(x_poles[i], y_poles[(j - 1) as usize], pole.y());
            }
        }

        self.surface = GeomBSplineSurface::from_poles_knots_mults(
            the_poles,
            u_knots,
            v_knots,
            u_mults,
            v_mults,
            u_degree as usize,
            v_degree as usize,
        )
        .ok();
        self.is_done = true;
    }

    /// `GeomAPI_PointsToBSplineSurface(Points, W1, W2, W3, DegMax, Continuity,
    /// Tol3D)` (`cxx:247-258`).
    #[allow(clippy::too_many_arguments)]
    pub fn with_weights(
        points: &[Vec<GpPnt>],
        weight1: f64,
        weight2: f64,
        weight3: f64,
        deg_max: i32,
        continuity: Shape,
        tol3d: f64,
    ) -> Self {
        let mut this = Self::new();
        this.init_with_weights(points, weight1, weight2, weight3, deg_max, continuity, tol3d);
        this
    }

    /// `Init(Points, Weight1, Weight2, Weight3, DegMax, Continuity, Tol3D)`
    /// (`cxx:486-660`).
    #[allow(clippy::too_many_arguments)]
    pub fn init_with_weights(
        &mut self,
        points: &[Vec<GpPnt>],
        weight1: f64,
        weight2: f64,
        weight3: f64,
        deg_max: i32,
        continuity: Shape,
        tol3d: f64,
    ) {
        self.is_done = false;
        self.surface = None;
        let Some(first_row) = points.first() else {
            return;
        };
        let ni = points.len();
        let nj = first_row.len();
        if ni == 0 || nj == 0 || points.iter().any(|row| row.len() != nj) {
            return;
        }

        // `int nbit = 2; if (Tol3D <= 1.e-3) nbit = 0;` (`cxx:500-504`).
        let nbit = if tol3d <= 1.0e-3 { 0 } else { 2 };
        let the_max_segments = 1000;
        let the_with_min_max = false;

        // first approximate the U isos (`cxx:506-521`).
        let mut line = MultiLine::with_size(nj);
        for j in 0..nj {
            let mut mp = MultiPointConstraint::with_size(ni, 0);
            for i in 0..ni {
                mp.set_point((i + 1) as i32, &points[i][j]);
            }
            line.set_value((j + 1) as i32, &mp);
        }

        let tab_of_cc: Vec<ConstraintCouple> = (1..=nj as i32)
            .map(|i| ConstraintCouple::from_parts(i, Constraint::NoConstraint))
            .collect();

        let mut variation = match Variational::with_defaults(&line, 1, nj as i32, &tab_of_cc) {
            Ok(v) => v,
            Err(()) => return,
        };

        // `cxx:540-548`.
        let _ = variation.set_max_degree(deg_max);
        let _ = variation.set_continuity(continuity);
        let _ = variation.set_max_segment(the_max_segments);
        let _ = variation.set_tolerance(tol3d);
        let _ = variation.set_with_min_max(the_with_min_max);
        variation.set_nb_iterations(nbit);
        if variation
            .set_criterium_weight3(weight1, weight2, weight3)
            .is_err()
        {
            return;
        }

        if !variation.is_created() {
            return;
        }
        if variation.is_over_constrained() {
            return;
        }
        if variation.approximate().is_err() {
            return;
        }
        if !variation.is_done() {
            return;
        }

        let the_curve = match variation.value() {
            Ok(c) => c,
            Err(()) => return,
        };
        let v_degree = the_curve.degree();
        let v_knots = the_curve.knots().to_vec();
        let v_mults = the_curve.multiplicities().to_vec();
        let nb_v_poles = the_curve.base().nb_poles();

        // `AppDef_MultiLine Line2(NbPointI);` (`cxx:581-592`).
        let mut line2 = MultiLine::with_size(ni);
        for i in 1..=ni as i32 {
            let poles = the_curve.base().curve3d(i);
            let mut mp = MultiPointConstraint::with_size(poles.len(), 0);
            for (j, pole) in poles.iter().enumerate() {
                mp.set_point((j + 1) as i32, pole);
            }
            line2.set_value(i, &mp);
        }

        let tab_of_cc2: Vec<ConstraintCouple> = (1..=ni as i32)
            .map(|i| ConstraintCouple::from_parts(i, Constraint::NoConstraint))
            .collect();

        let mut variation2 = match Variational::with_defaults(&line2, 1, ni as i32, &tab_of_cc2) {
            Ok(v) => v,
            Err(()) => return,
        };

        // `cxx:605-613`.
        let _ = variation2.set_max_degree(deg_max);
        let _ = variation2.set_continuity(continuity);
        let _ = variation2.set_max_segment(the_max_segments);
        let _ = variation2.set_tolerance(tol3d);
        let _ = variation2.set_with_min_max(the_with_min_max);
        variation2.set_nb_iterations(nbit);
        if variation2
            .set_criterium_weight3(weight1, weight2, weight3)
            .is_err()
        {
            return;
        }

        if !variation2.is_created() {
            return;
        }
        if variation2.is_over_constrained() {
            return;
        }
        if variation2.approximate().is_err() {
            return;
        }
        if !variation2.is_done() {
            return;
        }

        let the_curve2 = match variation2.value() {
            Ok(c) => c,
            Err(()) => return,
        };
        let u_degree = the_curve2.degree();
        let u_knots = the_curve2.knots().to_vec();
        let u_mults = the_curve2.multiplicities().to_vec();
        let nb_u_poles = the_curve2.base().nb_poles();

        // `ThePoles(i, j) = Poles2(i)` (`cxx:647-655`).
        let mut the_poles = vec![vec![GpPnt::zero(); nb_v_poles]; nb_u_poles];
        for j in 1..=nb_v_poles as i32 {
            let poles2 = the_curve2.base().curve3d(j);
            for (i, pole) in poles2.iter().enumerate() {
                the_poles[i][(j - 1) as usize] = *pole;
            }
        }

        self.surface = GeomBSplineSurface::from_poles_knots_mults(
            the_poles,
            u_knots,
            v_knots,
            u_mults,
            v_mults,
            u_degree as usize,
            v_degree as usize,
        )
        .ok();
        self.is_done = true;
    }

    /// Convenience: build and run non-periodic `Init` in one step.
    pub fn approximate(
        points: &[Vec<GpPnt>],
        par_type: ApproxParametrizationType,
        deg_min: i32,
        deg_max: i32,
        continuity: Shape,
        tol3d: f64,
    ) -> Self {
        let mut this = Self::new();
        this.init(points, par_type, deg_min, deg_max, continuity, tol3d);
        this
    }

    /// Convenience: build and run `Init(..., thePeriodic)`.
    #[allow(clippy::too_many_arguments)]
    pub fn approximate_periodic(
        points: &[Vec<GpPnt>],
        par_type: ApproxParametrizationType,
        deg_min: i32,
        deg_max: i32,
        continuity: Shape,
        tol3d: f64,
        the_periodic: bool,
    ) -> Self {
        let mut this = Self::new();
        this.init_with_periodic(
            points,
            par_type,
            deg_min,
            deg_max,
            continuity,
            tol3d,
            the_periodic,
        );
        this
    }

    /// `Surface()` (`cxx:905-912`).
    pub fn surface(&self) -> Option<&GeomBSplineSurface> {
        if self.is_done {
            self.surface.as_ref()
        } else {
            None
        }
    }

    /// `IsDone()` (`cxx:923-926`).
    pub fn is_done(&self) -> bool {
        self.is_done
    }
}

fn continuity_index(continuity: Shape) -> i32 {
    if continuity == Shape::C0 {
        0
    } else if continuity == Shape::C1 || continuity == Shape::G1 {
        1
    } else if continuity == Shape::C2 || continuity == Shape::G2 {
        2
    } else {
        3
    }
}

/// Lift a linear `X0..X0+length` (or Y) pole line to `degree` and insert the
/// approximation curve's knots — `cxx:741-779` / `:846-883`.
fn lift_coord_poles(
    x0: f64,
    length: f64,
    degree: i32,
    the_curve: &MultiBSpCurve,
) -> Option<(Vec<f64>, Vec<f64>, Vec<i32>)> {
    // start with a degree-1 line (`cxx:747-756`).
    let temp_poles = [x0, x0 + length];
    let temp_knots = [0.0, 1.0];
    let temp_mults = [2i32, 2];

    let n_new_poles = (degree + 1).max(0) as usize;
    let n_new_knots = increase_degree_count_knots(1, degree, false, &temp_mults).max(0) as usize;
    let mut new_temp_poles = vec![0.0f64; n_new_poles];
    let mut new_temp_knots = vec![0.0f64; n_new_knots];
    let mut new_temp_mults = vec![0i32; n_new_knots];
    increase_degree_dim(
        1,
        degree,
        false,
        1,
        &temp_poles,
        &temp_knots,
        &temp_mults,
        &mut new_temp_poles,
        &mut new_temp_knots,
        &mut new_temp_mults,
    );

    let add_knots = the_curve.knots();
    let add_mults = the_curve.multiplicities();
    let (nb_poles, nb_knots) = prepare_insert_knots(
        degree,
        false,
        &new_temp_knots,
        &new_temp_mults,
        add_knots,
        Some(add_mults),
        epsilon(1.0),
        true,
    )?;
    let mut out_poles = vec![0.0f64; nb_poles.max(0) as usize];
    let mut out_knots = vec![0.0f64; nb_knots.max(0) as usize];
    let mut out_mults = vec![0i32; nb_knots.max(0) as usize];
    insert_knots_dim(
        degree,
        false,
        1,
        &new_temp_poles,
        &new_temp_knots,
        &new_temp_mults,
        add_knots,
        Some(add_mults),
        &mut out_poles,
        &mut out_knots,
        &mut out_mults,
        epsilon(1.0),
        true,
    );
    Some((out_poles, out_knots, out_mults))
}

/// `hasMeaningfulSpan` (`cxx:37-41`).
fn has_meaningful_span(the_span: f64) -> bool {
    the_span * the_span > RESOLUTION * RESOLUTION
}

/// `BuildParameters` (`cxx:44-108`).
fn build_parameters(the_line: &MultiLine, the_par_t: ApproxParametrizationType) -> Vec<f64> {
    let first_p = 1usize;
    let last_p = the_line.nb_multi_points();
    let a_nbp = last_p - first_p + 1;
    let nb_p3d = the_line.nb_points();
    let mut the_pars = vec![0.0f64; last_p + 1];

    if a_nbp == 2 {
        the_pars[first_p] = 0.0;
        the_pars[last_p] = 1.0;
        return the_pars;
    }

    if the_par_t == ApproxParametrizationType::ChordLength
        || the_par_t == ApproxParametrizationType::Centripetal
    {
        the_pars[first_p] = 0.0;
        for i in (first_p + 1)..=last_p {
            let a_mpc = the_line.value(i as i32 - 1);
            let a_mpc1 = the_line.value(i as i32);
            let mut dist = 0.0;
            for j in 1..=nb_p3d as i32 {
                let a_p1 = a_mpc.point(j);
                let a_p2 = a_mpc1.point(j);
                dist += a_p2.square_distance(a_p1);
            }
            dist = dist.sqrt();
            if the_par_t == ApproxParametrizationType::ChordLength {
                the_pars[i] = the_pars[i - 1] + dist;
            } else {
                the_pars[i] = the_pars[i - 1] + dist.sqrt();
            }
        }
        if has_meaningful_span(the_pars[last_p]) {
            for i in first_p..=last_p {
                the_pars[i] /= the_pars[last_p];
            }
        } else {
            for i in first_p..=last_p {
                the_pars[i] = (i - first_p) as f64 / (last_p - first_p) as f64;
            }
        }
    } else {
        for i in first_p..=last_p {
            the_pars[i] = (i - first_p) as f64 / (last_p - first_p) as f64;
        }
    }
    the_pars
}

/// `BuildPeriodicTangent` (`cxx:111-208`).
fn build_periodic_tangent(the_line: &MultiLine, the_pars: &[f64]) -> MathVector {
    let firstpt = 1i32;
    let lastpt = the_line.nb_multi_points() as i32;
    let nbpoints = lastpt - firstpt + 1;
    let nb_p = 3 * the_line.nb_points() as i32;
    let the_tang = MathVector::new(1, nb_p.max(1) as usize);
    if nbpoints <= 2 {
        return the_tang;
    }

    let nnp = nbpoints.min(9);
    let nnpol = nnp;
    let lastp = lastpt.min(firstpt + nnp - 1);
    let mut cons = Constraint::TangencyPoint;
    if nnp <= 4 {
        cons = Constraint::PassPoint;
    }

    let mut p1 = MathVector::new(firstpt as usize, lastp as usize);
    for i in firstpt..=lastp {
        p1.set_value(i as usize, the_pars[i as usize]);
    }

    let mut sq1 = LeastSquare::new(the_line, firstpt, lastp, cons, cons, nnpol);
    sq1.perform_parameters(&p1);
    let c1 = sq1.bezier_value();
    let mut v1 = MathVector::new(1, nb_p as usize);
    let mut j = 1usize;
    let nb_p3d = the_line.nb_points() as i32;
    for i in 1..=nb_p3d {
        let (_a_p, a_v) = c1.d1_3d(i, 0.0);
        v1.set_value(j, a_v.x());
        v1.set_value(j + 1, a_v.y());
        v1.set_value(j + 2, a_v.z());
        j += 3;
    }

    let firstp = firstpt.max(lastpt - nnp + 1);
    let mut v2 = MathVector::new(1, nb_p as usize);
    if firstp == firstpt && lastp == lastpt {
        j = 1;
        for i in 1..=nb_p3d {
            let (_a_p, a_v) = c1.d1_3d(i, 1.0);
            v2.set_value(j, a_v.x());
            v2.set_value(j + 1, a_v.y());
            v2.set_value(j + 2, a_v.z());
            j += 3;
        }
    } else {
        let mut sq2 = LeastSquare::new(the_line, firstp, lastpt, cons, cons, nnpol);
        let mut p2 = MathVector::new(firstp as usize, lastpt as usize);
        for i in firstp..=lastpt {
            p2.set_value(i as usize, the_pars[i as usize]);
        }
        sq2.perform_parameters(&p2);
        let c2 = sq2.bezier_value();
        j = 1;
        for i in 1..=nb_p3d {
            let (_a_p, a_v) = c2.d1_3d(i, 1.0);
            v2.set_value(j, a_v.x());
            v2.set_value(j + 1, a_v.y());
            v2.set_value(j + 2, a_v.z());
            j += 3;
        }
    }

    // `theTang = 0.5 * (V1 + V2);` (`cxx:207`).
    let sum = &v1 + &v2;
    &sum * 0.5
}
