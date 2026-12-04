//! `FairCurve_MinimalVariation` (`FairCurve_MinimalVariation.hxx:37-128`,
//! `.cxx:39-528`, `.lxx:23-53`): batten with curvature constraints, minimising
//! a mix of jerk and sagging energy via [`super::energy_of_mvc::EnergyOfMvc`].
//!
//! Rust note: OCCT inherits from `FairCurve_Batten`; the port embeds a
//! [`Batten`] and exposes it as [`Self::batten`] / [`Deref`].

use std::cell::RefCell;
use std::ops::{Deref, DerefMut};
use std::rc::Rc;

use occt_core::bspl::banded_interp::knot_sequence;
use occt_core::bspl::plib::coefficients_poles_2d;
use occt_core::gp::{GpPnt2d, GpVec2d, GpXY};
use occt_core::precision;
use occt_math::{hermite_coefficients, MathMultipleVarFunction, MathVector};

use crate::bspline_curve::Geom2dBSplineCurve;

use super::analysis_code::FairCurveAnalysisCode;
use super::batten::Batten;
use super::batten_law::BattenLaw;
use super::energy_of_mvc::EnergyOfMvc;
use super::newton::FairCurveNewton;

/// `FairCurve_MinimalVariation` (`FairCurve_MinimalVariation.hxx:37-128`).
#[derive(Debug, Clone)]
pub struct MinimalVariation {
    /// Embedded `FairCurve_Batten` base.
    pub batten: Batten,
    /// `OldCurvature1`.
    old_curvature1: f64,
    /// `OldCurvature2`.
    old_curvature2: f64,
    /// `OldPhysicalRatio`.
    old_physical_ratio: f64,
    /// `NewCurvature1`.
    new_curvature1: f64,
    /// `NewCurvature2`.
    new_curvature2: f64,
    /// `NewPhysicalRatio`.
    new_physical_ratio: f64,
}

impl Deref for MinimalVariation {
    type Target = Batten;
    fn deref(&self) -> &Batten {
        &self.batten
    }
}

impl DerefMut for MinimalVariation {
    fn deref_mut(&mut self) -> &mut Batten {
        &mut self.batten
    }
}

impl MinimalVariation {
    /// `FairCurve_MinimalVariation(P1, P2, Heigth, Slope = 0, PhysicalRatio = 0)`
    /// (`.cxx:39-53`).
    pub fn new(
        p1: GpPnt2d,
        p2: GpPnt2d,
        height: f64,
        slope: f64,
        physical_ratio: f64,
    ) -> Result<Self, &'static str> {
        Ok(Self {
            batten: Batten::new(p1, p2, height, slope)?,
            old_curvature1: 0.0,
            old_curvature2: 0.0,
            old_physical_ratio: physical_ratio,
            new_curvature1: 0.0,
            new_curvature2: 0.0,
            new_physical_ratio: physical_ratio,
        })
    }

    /// `SetCurvature1(Curvature)` (`.lxx:23-26`).
    pub fn set_curvature1(&mut self, curvature: f64) {
        self.new_curvature1 = curvature;
    }

    /// `SetCurvature2(Curvature)` (`.lxx:28-31`).
    pub fn set_curvature2(&mut self, curvature: f64) {
        self.new_curvature2 = curvature;
    }

    /// `SetPhysicalRatio(Ratio)` (`.lxx:33-38`).
    pub fn set_physical_ratio(&mut self, ratio: f64) -> Result<(), &'static str> {
        if !(0.0..=1.0).contains(&ratio) {
            return Err("FairCurve_MinimalVariation::SetPhysicalRatio");
        }
        self.new_physical_ratio = ratio;
        Ok(())
    }

    /// `GetCurvature1()` (`.lxx:40-43`).
    pub fn get_curvature1(&self) -> f64 {
        self.old_curvature1
    }

    /// `GetCurvature2()` (`.lxx:45-48`).
    pub fn get_curvature2(&self) -> f64 {
        self.old_curvature2
    }

    /// `GetPhysicalRatio()` (`.lxx:50-53`).
    pub fn get_physical_ratio(&self) -> f64 {
        self.old_physical_ratio
    }

    /// `Compute(Code, NbIterations = 50, Tolerance = 1.0e-3)` (`.cxx:56-171`).
    pub fn compute(
        &mut self,
        nb_iterations: i32,
        tolerance: f64,
    ) -> (bool, FairCurveAnalysisCode) {
        let mut ok = true;
        let mut end = false;
        let angle_max = 0.7;
        let angle_min = 2.0 * std::f64::consts::PI / 100.0;
        let mut acode = FairCurveAnalysisCode::Ok;

        while ok && !end {
            let mut d_angle1 = self.batten.new_angle1 - self.batten.old_angle1;
            let mut d_angle2 = self.batten.new_angle2 - self.batten.old_angle2;
            let mut d_rho1 = self.new_curvature1 - self.old_curvature1;
            let mut d_rho2 = self.new_curvature2 - self.old_curvature2;
            let mut ratio = 1.0f64;

            if self.batten.new_constraint_order1 > 0 {
                let fraction = d_angle1.abs()
                    / (angle_max * (-self.batten.old_angle1.abs() / angle_max).exp() + angle_min);
                if fraction > 1.0 {
                    ratio = 1.0 / fraction;
                }
            }
            if self.batten.new_constraint_order2 > 0 {
                let fraction = d_angle2.abs()
                    / (angle_max * (-self.batten.old_angle2.abs() / angle_max).exp() + angle_min);
                if fraction > 1.0 {
                    ratio = if ratio < 1.0 / fraction {
                        ratio
                    } else {
                        1.0 / fraction
                    };
                }
            }

            let old_dist = self.batten.old_p1.distance(&self.batten.old_p2);
            let new_dist = self.batten.new_p1.distance(&self.batten.new_p2);
            let fraction = (old_dist - new_dist).abs() / (old_dist / 3.0);
            if fraction > 1.0 {
                ratio = if ratio < 1.0 / fraction {
                    ratio
                } else {
                    1.0 / fraction
                };
            }

            if self.batten.new_constraint_order1 > 1 {
                let fraction = d_rho1.abs() * old_dist
                    / (2.0 + self.batten.old_angle1.abs() + self.batten.old_angle2.abs());
                if fraction > 1.0 {
                    ratio = if ratio < 1.0 / fraction {
                        ratio
                    } else {
                        1.0 / fraction
                    };
                }
            }
            if self.batten.new_constraint_order2 > 1 {
                let fraction = d_rho2.abs() * old_dist
                    / (2.0 + self.batten.old_angle1.abs() + self.batten.old_angle2.abs());
                if fraction > 1.0 {
                    ratio = if ratio < 1.0 / fraction {
                        ratio
                    } else {
                        1.0 / fraction
                    };
                }
            }

            let mut delta_p1 =
                GpVec2d::from_xy(self.batten.new_p1.coord.subtracted(&self.batten.old_p1.coord));
            let mut delta_p2 =
                GpVec2d::from_xy(self.batten.new_p2.coord.subtracted(&self.batten.old_p2.coord));
            let toler;
            if ratio == 1.0 {
                end = true;
                toler = tolerance;
            } else {
                delta_p1.multiply_scalar(ratio);
                delta_p2.multiply_scalar(ratio);
                d_angle1 *= ratio;
                d_angle2 *= ratio;
                d_rho1 *= ratio;
                d_rho2 *= ratio;
                toler = 10.0 * tolerance;
            }

            ok = self.compute_delta(
                &delta_p1,
                &delta_p2,
                d_angle1,
                d_angle2,
                d_rho1,
                d_rho2,
                &mut acode,
                nb_iterations,
                toler,
            );

            if acode != FairCurveAnalysisCode::Ok {
                end = true;
            }
            if self.batten.new_free_sliding {
                self.batten.new_sliding_factor = self.batten.old_sliding_factor;
            }
            if self.batten.new_constraint_order1 == 0 {
                self.batten.new_angle1 = self.batten.old_angle1;
            }
            if self.batten.new_constraint_order1 < 2 {
                self.new_curvature1 = self.old_curvature1;
            }
            if self.batten.new_constraint_order2 == 0 {
                self.batten.new_angle2 = self.batten.old_angle2;
            }
            if self.batten.new_constraint_order2 < 2 {
                self.new_curvature2 = self.old_curvature2;
            }
        }
        self.batten.my_code = acode;
        (ok, acode)
    }

    /// `Compute(DeltaP1, ..., Tolerance)` (`.cxx:174-528`).
    #[allow(clippy::too_many_arguments)]
    fn compute_delta(
        &mut self,
        delta_p1: &GpVec2d,
        delta_p2: &GpVec2d,
        delta_angle1: f64,
        delta_angle2: f64,
        delta_curvature1: f64,
        delta_curvature2: f64,
        acode: &mut FairCurveAnalysisCode,
        nb_iterations: i32,
        tolerance: f64,
    ) -> bool {
        let mut ok_compute = true;
        *acode = FairCurveAnalysisCode::Ok;

        let l = 2
            + self.batten.new_constraint_order1
            + self.batten.new_constraint_order2;
        let l_usize = l as usize;

        let hermite = match hermite_coefficients(
            0.0,
            1.0,
            self.batten.new_constraint_order1,
            self.batten.new_constraint_order2,
        ) {
            Some(matrix) => matrix,
            None => return false,
        };

        let old_v = GpVec2d::from_xy(self.batten.old_p2.coord.subtracted(&self.batten.old_p1.coord));
        let new_v = GpVec2d::from_xy(
            self.batten
                .old_p2
                .coord
                .added(&delta_p2.coord)
                .subtracted(&self.batten.old_p1.coord.added(&delta_p1.coord)),
        );
        let d_angle_ref = new_v.angle(&old_v);
        let d_angle1 = delta_angle1 - d_angle_ref;
        let d_angle2 = d_angle_ref - delta_angle2;

        let mut a_delta = vec![GpXY::zero(); l_usize];
        a_delta[0] = delta_p1.coord;
        let mut kk = 1usize;
        if self.batten.new_constraint_order1 > 0 {
            let mut old_derive =
                GpVec2d::from_xy(self.batten.poles[1].coord.subtracted(&self.batten.poles[0].coord));
            let knot_gap1 = self.batten.knots[1] - self.batten.knots[0];
            if knot_gap1.abs() > precision::COMPUTATIONAL {
                old_derive.multiply_scalar(self.batten.degree as f64 / knot_gap1);
            }
            a_delta[kk] = old_derive
                .rotated(d_angle1)
                .subtracted(&old_derive)
                .coord;
            kk += 1;

            if self.batten.new_constraint_order1 > 1 {
                // `.cxx:238-251`.
                let mut old_seconde = GpVec2d::from_xy(
                    self.batten.poles[0]
                        .coord
                        .added(&self.batten.poles[2].coord)
                        .subtracted(
                            &self.batten.poles[1]
                                .coord
                                .multiplied_scalar(2.0),
                        ),
                );
                let knot_gap1_sq = knot_gap1 * knot_gap1;
                if knot_gap1_sq.abs() > precision::SQUARE_COMPUTATIONAL {
                    old_seconde.multiply_scalar(
                        (self.batten.degree * (self.batten.degree - 1)) as f64 / knot_gap1_sq,
                    );
                }
                let c_prim = old_derive.magnitude();
                a_delta[kk] = old_seconde
                    .rotated(d_angle1)
                    .subtracted(&old_seconde)
                    .added(
                        &old_derive
                            .rotated(std::f64::consts::FRAC_PI_2 + d_angle1)
                            .multiplied_scalar(delta_curvature1 * c_prim),
                    )
                    .coord;
                kk += 1;
            }
        }
        a_delta[kk] = delta_p2.coord;
        kk += 1;
        if self.batten.new_constraint_order2 > 0 {
            let n = self.batten.poles.len();
            let mut old_derive = GpVec2d::from_xy(
                self.batten.poles[n - 1]
                    .coord
                    .subtracted(&self.batten.poles[n - 2].coord),
            );
            let nk = self.batten.knots.len();
            let knot_gap2 = self.batten.knots[nk - 1] - self.batten.knots[nk - 2];
            if knot_gap2.abs() > precision::COMPUTATIONAL {
                old_derive.multiply_scalar(self.batten.degree as f64 / knot_gap2);
            }
            a_delta[kk] = old_derive
                .rotated(d_angle2)
                .subtracted(&old_derive)
                .coord;
            kk += 1;
            if self.batten.new_constraint_order2 > 1 {
                // `.cxx:268-281`.
                let mut old_seconde = GpVec2d::from_xy(
                    self.batten.poles[n - 1]
                        .coord
                        .added(&self.batten.poles[n - 3].coord)
                        .subtracted(
                            &self.batten.poles[n - 2]
                                .coord
                                .multiplied_scalar(2.0),
                        ),
                );
                let knot_gap2_sq = knot_gap2 * knot_gap2;
                if knot_gap2_sq.abs() > precision::SQUARE_COMPUTATIONAL {
                    old_seconde.multiply_scalar(
                        (self.batten.degree * (self.batten.degree - 1)) as f64 / knot_gap2_sq,
                    );
                }
                let c_prim = old_derive.magnitude();
                a_delta[kk] = old_seconde
                    .rotated(d_angle2)
                    .subtracted(&old_seconde)
                    .added(
                        &old_derive
                            .rotated(std::f64::consts::FRAC_PI_2 + d_angle2)
                            .multiplied_scalar(delta_curvature2 * c_prim),
                    )
                    .coord;
            }
        }

        let mut interpolation = Vec::with_capacity(l_usize);
        for ii in 0..l_usize {
            let mut aux_xy = GpXY::zero();
            for (kk, delta) in a_delta.iter().enumerate() {
                aux_xy.add(&delta.multiplied_scalar(hermite[kk][ii]));
            }
            interpolation.push(GpPnt2d::from_xy(aux_xy));
        }
        let hermite_poles = coefficients_poles_2d(&interpolation);

        let mut delta_curve = match Geom2dBSplineCurve::new(
            hermite_poles.iter().map(|p| p.x()).collect(),
            hermite_poles.iter().map(|p| p.y()).collect(),
            vec![0.0; l_usize]
                .into_iter()
                .chain(vec![1.0; l_usize])
                .collect(),
            l_usize - 1,
        ) {
            Ok(curve) => curve,
            Err(_) => return false,
        };

        if delta_curve.increase_degree(self.batten.degree).is_err() {
            return false;
        }
        if self.batten.mults.len() > 2
            && delta_curve
                .insert_knots(&self.batten.knots, Some(&self.batten.mults), 1.0e-10, false)
                .is_err()
        {
            return false;
        }

        let mut npoles: Vec<GpPnt2d> = delta_curve
            .xs
            .iter()
            .zip(delta_curve.ys.iter())
            .map(|(&x, &y)| GpPnt2d::new(x, y))
            .collect();
        if npoles.len() != self.batten.poles.len() {
            return false;
        }
        for (kk, pole) in npoles.iter_mut().enumerate() {
            pole.coord.add(&self.batten.poles[kk].coord);
        }

        let alph1 = self.batten.old_angle1 + delta_angle1;
        let alph2 = self.batten.old_angle2 + delta_angle2;
        let rho1 = self.old_curvature1 + delta_curvature1;
        let rho2 = self.old_curvature2 + delta_curvature2;
        let last = npoles.len() - 1;
        let dist = npoles[last].distance(&npoles[0]);
        let l_reference = self.batten.sliding_of_reference(dist, alph1, alph2);
        let ox = GpVec2d::new(1.0, 0.0);
        let p1p2 = GpVec2d::from_xy(npoles[last].coord.subtracted(&npoles[0].coord));
        let angle1 = ox.angle(&p1p2) + alph1;
        let angle2 = -ox.angle(&p1p2) + alph2;

        let sliding_length = if !self.batten.new_free_sliding {
            self.batten.new_sliding_factor * l_reference
        } else if self.batten.old_free_sliding {
            self.batten.old_sliding_factor * l_reference
        } else {
            self.batten.sliding_of_reference(dist, alph1, alph2)
        };

        let law = BattenLaw::new(
            self.batten.new_height,
            self.batten.new_slope,
            sliding_length,
        );
        let poles_handle: Rc<RefCell<Vec<GpPnt2d>>> = Rc::new(RefCell::new(npoles));
        let emvc = match EnergyOfMvc::new(
            (self.batten.degree + 1) as i32,
            self.batten.flatknots.clone(),
            Rc::clone(&poles_handle),
            self.batten.new_constraint_order1,
            self.batten.new_constraint_order2,
            &law,
            self.new_physical_ratio,
            sliding_length,
            self.batten.new_free_sliding,
            angle1,
            angle2,
            rho1,
            rho2,
        ) {
            Ok(e) => e,
            Err(_) => return false,
        };

        let mut v_init = MathVector::new(1, emvc.nb_variables());
        let mut v_convex = 0.01 * (self.batten.new_height / sliding_length).powi(3);
        if v_convex < 1.0e-12 {
            v_convex = 1.0e-12;
        }
        let _ok = emvc.variable(&mut v_init);

        let mut newton = FairCurveNewton::new(
            emvc.nb_variables(),
            tolerance * p1p2.magnitude() / 10.0,
            tolerance,
            nb_iterations.max(0) as usize,
            v_convex,
            true,
        );
        newton.perform(&emvc, &v_init);
        let ok = newton.is_done();

        if ok {
            self.batten.poles = poles_handle.borrow().clone();
            let location = newton.location().clone();
            if self.batten.new_free_sliding {
                self.batten.old_sliding_factor = location.value(location.upper()) / l_reference;
            } else {
                self.batten.old_sliding_factor = self.batten.new_sliding_factor;
            }

            if self.batten.new_constraint_order1 < 2 {
                let tangente = GpVec2d::from_xy(
                    self.batten.poles[1]
                        .coord
                        .subtracted(&self.batten.poles[0].coord),
                );
                if self.batten.new_constraint_order1 == 0 {
                    self.batten.old_angle1 = p1p2.angle(&tangente);
                } else {
                    self.batten.old_angle1 = alph1;
                }
                let pseudo_normale = GpVec2d::from_xy(
                    self.batten.poles[0]
                        .coord
                        .subtracted(&self.batten.poles[1].coord.multiplied_scalar(2.0))
                        .added(&self.batten.poles[2].coord),
                );
                // `.cxx:416-417`.
                let tang_n = match tangente.normalized() {
                    Ok(t) => t,
                    Err(_) => return false,
                };
                self.old_curvature1 = ((self.batten.degree as f64 - 1.0) / self.batten.degree as f64)
                    * tang_n.crossed(&pseudo_normale)
                    / tangente.square_magnitude();
            } else {
                self.old_curvature1 = rho1;
                self.batten.old_angle1 = alph1;
            }

            if self.batten.new_constraint_order2 < 2 {
                let n = self.batten.poles.len();
                let tangente = GpVec2d::from_xy(
                    self.batten.poles[n - 1]
                        .coord
                        .subtracted(&self.batten.poles[n - 2].coord),
                );
                if self.batten.new_constraint_order2 == 0 {
                    self.batten.old_angle2 =
                        tangente.reversed().angle(&p1p2.reversed());
                } else {
                    self.batten.old_angle2 = alph2;
                }
                let pseudo_normale = GpVec2d::from_xy(
                    self.batten.poles[n - 1]
                        .coord
                        .subtracted(&self.batten.poles[n - 2].coord.multiplied_scalar(2.0))
                        .added(&self.batten.poles[n - 3].coord),
                );
                let tang_n = match tangente.normalized() {
                    Ok(t) => t,
                    Err(_) => return false,
                };
                self.old_curvature2 = ((self.batten.degree as f64 - 1.0) / self.batten.degree as f64)
                    * tang_n.crossed(&pseudo_normale)
                    / tangente.square_magnitude();
            } else {
                self.batten.old_angle2 = alph2;
                self.old_curvature2 = rho2;
            }

            self.batten.old_p1 = self.batten.poles[0];
            self.batten.old_p2 = self.batten.poles[last];
            self.batten.old_constraint_order1 = self.batten.new_constraint_order1;
            self.batten.old_constraint_order2 = self.batten.new_constraint_order2;
            self.batten.old_free_sliding = self.batten.new_free_sliding;
            self.batten.old_slope = self.batten.new_slope;
            self.batten.old_height = self.batten.new_height;
            self.old_physical_ratio = self.new_physical_ratio;
        } else {
            *acode = emvc.status();
            if law.value(0.0).is_none() || law.value(1.0).is_none() {
                *acode = FairCurveAnalysisCode::NullHeight;
            } else {
                ok_compute = false;
            }
            return ok_compute;
        }

        let _ok = emvc.variable(&mut v_init);

        if !newton.is_converged() {
            *acode = FairCurveAnalysisCode::NotConverged;
        }
        if self.batten.new_free_sliding && v_init.value(v_init.upper()) > 2.0 * l_reference {
            *acode = FairCurveAnalysisCode::InfiniteSliding;
        }

        let mut new_knots = false;
        let mut nb_knots = self.batten.knots.len() as i32;
        let val_angles = self.batten.old_angle1.abs()
            + self.batten.old_angle2.abs()
            + 2.0 * (self.batten.old_angle2 - self.batten.old_angle1).abs();
        while val_angles > ((2 * (nb_knots - 2) + 1) * (1 + 2 * nb_knots)) as f64 {
            new_knots = true;
            nb_knots += nb_knots - 1;
        }

        if new_knots {
            let flat = knot_sequence(
                &self.batten.knots,
                &self.batten.mults,
                self.batten.degree as i32,
            );
            let mut new_bs = match Geom2dBSplineCurve::new(
                self.batten.poles.iter().map(|p| p.x()).collect(),
                self.batten.poles.iter().map(|p| p.y()).collect(),
                flat,
                self.batten.degree,
            ) {
                Ok(curve) => curve,
                Err(_) => return false,
            };
            let n_mults = vec![(self.batten.degree as i32) - 3; nb_knots as usize];
            let n_knots: Vec<f64> = (1..=nb_knots as usize)
                .map(|ii| (ii - 1) as f64 / (nb_knots - 1) as f64)
                .collect();
            if new_bs
                .insert_knots(&n_knots, Some(&n_mults), 1.0e-10, false)
                .is_err()
            {
                return false;
            }
            let (knots, mults) = new_bs.distinct_knots_and_mults();
            self.batten.poles = new_bs
                .xs
                .iter()
                .zip(new_bs.ys.iter())
                .map(|(&x, &y)| GpPnt2d::new(x, y))
                .collect();
            self.batten.mults = mults;
            self.batten.knots = knots;
            self.batten.flatknots = new_bs.flat_knots().to_vec();
        }

        ok_compute
    }
}
