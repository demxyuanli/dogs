//! `FairCurve_EnergyOfMVC` (`FairCurve_EnergyOfMVC.hxx:30-68`, `.cxx:27-186`):
//! tension + weighted jerk/sagging energy used by
//! [`super::minimal_variation::MinimalVariation`].

use std::cell::{Cell, RefCell};

use occt_math::{
    GaussSetIntegration, MathMatrix, MathMultipleVarFunction,
    MathMultipleVarFunctionWithGradient, MathMultipleVarFunctionWithHessian, MathVector,
};

use super::analysis_code::FairCurveAnalysisCode;
use super::batten_law::BattenLaw;
use super::distribution_of_energy::SharedPoles;
use super::distribution_of_jerk::DistributionOfJerk;
use super::distribution_of_sagging::DistributionOfSagging;
use super::distribution_of_tension::DistributionOfTension;
use super::energy::Energy;

/// `FairCurve_EnergyOfMVC` (`FairCurve_EnergyOfMVC.hxx:30-68`).
pub struct EnergyOfMvc {
    /// The `FairCurve_Energy` base sub-object.
    energy: RefCell<Energy>,
    /// `MyLengthSliding`.
    my_length_sliding: Cell<f64>,
    /// `OriginalSliding`.
    original_sliding: f64,
    /// `MyBattenLaw`.
    my_batten_law: BattenLaw,
    /// `MyPhysicalRatio`.
    my_physical_ratio: f64,
    /// `MyTension` (Uniform = true, `.cxx:55`).
    my_tension: RefCell<DistributionOfTension>,
    /// `MySagging`.
    my_sagging: RefCell<DistributionOfSagging>,
    /// `MyJerk`.
    my_jerk: RefCell<DistributionOfJerk>,
    /// `MyStatus`.
    my_status: Cell<FairCurveAnalysisCode>,
    /// The shared pole array.
    poles: SharedPoles,
}

impl EnergyOfMvc {
    /// `FairCurve_EnergyOfMVC(BSplOrder, FlatKnots, Poles, ContrOrder1,
    /// ContrOrder2, Law, PhysicalRatio, LengthSliding, FreeSliding, Angle1,
    /// Angle2, Curvature1, Curvature2)` (`.cxx:27-62`).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        bspl_order: i32,
        flat_knots: Vec<f64>,
        poles: SharedPoles,
        contr_order1: i32,
        contr_order2: i32,
        law: &BattenLaw,
        physical_ratio: f64,
        length_sliding: f64,
        free_sliding: bool,
        angle1: f64,
        angle2: f64,
        curvature1: f64,
        curvature2: f64,
    ) -> Result<Self, &'static str> {
        // `.cxx:60-61`.
        if !(0.0..=1.0).contains(&physical_ratio) {
            return Err("FairCurve_EnergyOfMVC: PhysicalRatio error");
        }
        let nb_val_aux = if free_sliding { 1 } else { 0 };
        Ok(Self {
            energy: RefCell::new(Energy::new(
                poles.clone(),
                contr_order1,
                contr_order2,
                free_sliding,
                angle1,
                angle2,
                bspl_order - 1,
                curvature1,
                curvature2,
            )),
            my_length_sliding: Cell::new(length_sliding),
            original_sliding: length_sliding,
            my_batten_law: law.clone(),
            my_physical_ratio: physical_ratio,
            my_tension: RefCell::new(DistributionOfTension::new(
                bspl_order,
                flat_knots.clone(),
                poles.clone(),
                1,
                length_sliding,
                law,
                nb_val_aux,
                true,
            )),
            my_sagging: RefCell::new(DistributionOfSagging::new(
                bspl_order,
                flat_knots.clone(),
                poles.clone(),
                1,
                law,
                nb_val_aux,
            )),
            my_jerk: RefCell::new(DistributionOfJerk::new(
                bspl_order,
                flat_knots,
                poles.clone(),
                1,
                law,
                nb_val_aux,
            )),
            my_status: Cell::new(FairCurveAnalysisCode::Ok),
            poles,
        })
    }

    /// `Variable(X)` (`.cxx:76-86`).
    pub fn variable(&self, x: &mut MathVector) -> bool {
        let ok = self.energy.borrow().variable(x);
        if self.energy.borrow().with_aux_value() {
            let upper = x.upper();
            x.set_value(upper, self.my_length_sliding.get());
        }
        ok
    }

    /// `ComputePoles(X)` (`.cxx:65-73`).
    pub fn compute_poles(&self, x: &MathVector) {
        self.energy.borrow_mut().compute_poles(x);
        if self.energy.borrow().with_aux_value() {
            self.my_length_sliding.set(x.value(x.upper()));
        }
    }

    /// `Status()` (`.hxx`).
    pub fn status(&self) -> FairCurveAnalysisCode {
        self.my_status.get()
    }

    /// `Compute(DerivativeOrder, Result)` (`.cxx:89-186`).
    fn compute(&self, derivative_order: i32, result: &mut MathVector) -> bool {
        let mut debut = MathVector::with_init(1, 1, 0.0);
        let mut fin = MathVector::with_init(1, 1, 1.0);
        let my_order = 24usize;
        let mut ok = false;

        // Blindage (`.cxx:96-106`).
        self.my_status.set(FairCurveAnalysisCode::Ok);
        if self.my_length_sliding.get() > 10.0 * self.original_sliding {
            self.my_status.set(FairCurveAnalysisCode::InfiniteSliding);
            return false;
        }
        if self.my_length_sliding.get() < self.original_sliding / 100.0 {
            self.my_length_sliding.set(self.original_sliding / 100.0);
        }

        // Mise a jour (`.cxx:108-113`).
        let mut tension = self.my_tension.borrow_mut();
        let mut sagging = self.my_sagging.borrow_mut();
        let mut jerk = self.my_jerk.borrow_mut();
        tension.set_derivative_order(derivative_order);
        tension.set_length_sliding(self.my_length_sliding.get());
        sagging.set_derivative_order(derivative_order);
        jerk.set_derivative_order(derivative_order);
        self.my_batten_law.set_sliding(self.my_length_sliding.get());

        let n_poles = self.poles.borrow().len() as i32;
        let nb_interv = (n_poles - 1) / 12 + 1;
        let delta = 1.0 / nb_interv as f64;
        result.init(0.0);

        if self.my_physical_ratio <= 1.0e-12 {
            // Cas purement non physique (`.cxx:124-149`).
            for ii in 1..=nb_interv {
                debut.set_value(1, ((ii - 1) as f64) * delta);
                fin.set_value(1, (ii as f64) * delta);

                let sum_tension = GaussSetIntegration::new(&mut *tension, &debut, &fin, my_order);
                ok = sum_tension.is_done();
                if !ok {
                    return ok;
                }

                let sum_jerk = GaussSetIntegration::new(&mut *jerk, &debut, &fin, my_order);
                ok = sum_jerk.is_done();
                if !ok {
                    return ok;
                }

                let total = sum_jerk.value().added(sum_tension.value());
                result.add(&total);
            }
        } else {
            // Cas mixte (`.cxx:151-182`).
            for ii in 1..=nb_interv {
                debut.set_value(1, ((ii - 1) as f64) * delta);
                fin.set_value(1, (ii as f64) * delta);

                let sum_tension = GaussSetIntegration::new(&mut *tension, &debut, &fin, my_order);
                ok = sum_tension.is_done();
                if !ok {
                    return ok;
                }

                let sum_sagging = GaussSetIntegration::new(&mut *sagging, &debut, &fin, my_order);
                ok = sum_sagging.is_done();
                if !ok {
                    return ok;
                }

                let sum_jerk = GaussSetIntegration::new(&mut *jerk, &debut, &fin, my_order);
                ok = sum_jerk.is_done();
                if !ok {
                    return ok;
                }

                let mut total = sum_jerk
                    .value()
                    .multiplied_scalar(1.0 - self.my_physical_ratio);
                total.add(
                    &sum_sagging
                        .value()
                        .multiplied_scalar(self.my_physical_ratio),
                );
                total.add(sum_tension.value());
                result.add(&total);
            }
        }

        ok
    }
}

impl MathMultipleVarFunction for EnergyOfMvc {
    fn nb_variables(&self) -> usize {
        self.energy.borrow().nb_variables() as usize
    }

    fn value(&self, x: &MathVector, f: &mut f64) -> bool {
        self.compute_poles(x);
        let mut energy = self.energy.borrow_mut();
        let mut compute = |order: i32, result: &mut MathVector| self.compute(order, result);
        energy.value_computed(f, &mut compute)
    }

    fn as_hessian(&self) -> Option<&dyn MathMultipleVarFunctionWithHessian> {
        Some(self)
    }
}

impl MathMultipleVarFunctionWithGradient for EnergyOfMvc {
    fn gradient(&self, x: &MathVector, g: &mut MathVector) -> bool {
        let mut e = 0.0;
        self.values(x, &mut e, g)
    }

    fn values(&self, x: &MathVector, f: &mut f64, g: &mut MathVector) -> bool {
        self.compute_poles(x);
        let mut energy = self.energy.borrow_mut();
        let mut compute = |order: i32, result: &mut MathVector| self.compute(order, result);
        energy.values_computed(f, g, &mut compute)
    }
}

impl MathMultipleVarFunctionWithHessian for EnergyOfMvc {
    fn values_hessian(
        &self,
        x: &MathVector,
        f: &mut f64,
        g: &mut MathVector,
        h: &mut MathMatrix,
    ) -> bool {
        self.compute_poles(x);
        let mut energy = self.energy.borrow_mut();
        let mut compute = |order: i32, result: &mut MathVector| self.compute(order, result);
        energy.values_hessian_computed(f, g, h, &mut compute)
    }
}
