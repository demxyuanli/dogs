//! `FairCurve_DistributionOfJerk`
//! (`FairCurve_DistributionOfJerk.hxx:33-56`, `.cxx:31-345`): the local jerk
//! term `(Height^3/12) * W^2` with
//! `W = ((C' x C''') - 3 (C' x C'') (|C'|)' ) / |C'|^2.5`, plus its gradient
//! (`.cxx:102-170`) and Hessian (`.cxx:172-339`).

use occt_core::bspl::eval_basis::eval_bspline_basis;
use occt_core::gp::xy::GpXY;
use occt_math::{MathFunctionSet, MathVector};

use super::batten_law::BattenLaw;
use super::distribution_of_energy::{pole, DistributionOfEnergy, SharedPoles};

/// `FairCurve_DistributionOfJerk`
/// (`FairCurve_DistributionOfJerk.hxx:33-56`).
#[derive(Debug, Clone)]
pub struct DistributionOfJerk {
    /// `FairCurve_DistributionOfEnergy` base state.
    pub(crate) base: DistributionOfEnergy,
    /// `MyLaw`.
    my_law: BattenLaw,
}

impl DistributionOfJerk {
    /// `FairCurve_DistributionOfJerk(BSplOrder, FlatKnots, Poles,
    /// DerivativeOrder, Law, NbValAux = 0)` (`.cxx:31-41`).
    pub fn new(
        bspl_order: i32,
        flat_knots: Vec<f64>,
        poles: SharedPoles,
        derivative_order: i32,
        law: &BattenLaw,
        nb_val_aux: i32,
    ) -> Self {
        Self {
            base: DistributionOfEnergy::new(
                bspl_order,
                flat_knots,
                poles,
                derivative_order,
                nb_val_aux,
            ),
            my_law: law.clone(),
        }
    }

    /// `SetDerivativeOrder(DerivativeOrder)` (`.hxx:43` of the base).
    pub fn set_derivative_order(&mut self, derivative_order: i32) {
        self.base.set_derivative_order(derivative_order);
    }
}

impl MathFunctionSet for DistributionOfJerk {
    fn nb_variables(&self) -> usize {
        self.base.nb_variables()
    }

    fn nb_equations(&self) -> usize {
        self.base.nb_equations()
    }

    /// `Value(TParam, Jerk)` (`.cxx:43-345`).
    fn value(&mut self, t_param: &MathVector, jerk: &mut MathVector) -> bool {
        let ok = true;
        let bspl_order = self.base.bspl_order;
        let nb_val_aux = self.base.nb_val_aux;
        let derivative_order = self.base.derivative_order;

        // `(0.0) initialisations generales` (`.cxx:50-51`).
        jerk.init(0.0);

        // `BSplCLib::EvalBsplineBasis(3, ...)` (`.cxx:59-68`).
        let (first_non_zero0, base) = match eval_bspline_basis(
            3,
            bspl_order,
            &self.base.flat_knots,
            t_param.value(t_param.lower()),
            false,
        ) {
            Ok(value) => value,
            Err(_) => return false,
        };
        let last_zero = first_non_zero0 - 1;
        let first_non_zero = 2 * last_zero + 1;

        // `(0.1) evaluation de CPrim / CSecn / CTroi` (`.cxx:72-78`).
        let mut c_prim = GpXY::zero();
        let mut c_secn = GpXY::zero();
        let mut c_troi = GpXY::zero();
        {
            let poles = self.base.poles.borrow();
            for ii in 1..=bspl_order {
                let coord = pole(&poles, ii + last_zero).coord;
                c_prim.add(&coord.multiplied_scalar(base[1][(ii - 1) as usize]));
                c_secn.add(&coord.multiplied_scalar(base[2][(ii - 1) as usize]));
                c_troi.add(&coord.multiplied_scalar(base[3][(ii - 1) as usize]));
            }
        }

        // `(1) Evaluation de la secousse locale = W*W` (`.cxx:80-100`).
        let norme_c_prim = c_prim.modulus();
        let inv_norme_c_prim = 1.0 / norme_c_prim;
        let inv_norme_c_prim2 = inv_norme_c_prim * inv_norme_c_prim;
        let produit_c1_c2 = c_prim.dot(&c_secn);
        let derive_norme_c_prim = produit_c1_c2 * inv_norme_c_prim2;

        let hauteur = match self.my_law.value(t_param.value(t_param.lower())) {
            Some(value) => value,
            None => return false,
        };
        let num_rho = c_prim.crossed(&c_secn);
        let numerateur = c_prim.crossed(&c_troi) - 3.0 * num_rho * derive_norme_c_prim;
        let denominateur = norme_c_prim.powf(2.5);

        let mesure = hauteur * hauteur * hauteur / 12.0;
        let w_val = numerateur / denominateur;
        jerk.set_value(jerk.lower(), mesure * w_val * w_val);

        if derivative_order < 1 {
            return ok;
        }

        // `(2) Evaluation du gradient` (`.cxx:102-170`).
        let n_poles = self.base.poles.borrow().len() as i32;
        let n_w = (2 * bspl_order + nb_val_aux) as usize;
        let n_g = (2 * bspl_order) as usize;
        let mut w_grad = MathVector::new(1, n_w);
        let mut num_grad = MathVector::new(1, n_g);
        let mut n_grad1 = MathVector::new(1, n_g);
        let mut n_grad2 = MathVector::new(1, n_g);
        let mut grad_norme_c_prim = MathVector::new(1, n_g);
        let mut ngdnc_prim = MathVector::new(1, n_g);
        let mut grad_derive_norme_c_prim = MathVector::new(1, n_g);
        let mut grad_num_rho = MathVector::new(1, n_g);
        let mut numdu_grad = MathVector::new(1, n_g);

        let x_prim = c_prim.x;
        let y_prim = c_prim.y;
        let x_secn = c_secn.x;
        let y_secn = c_secn.y;
        let x_troi = c_troi.x;
        let y_troi = c_troi.y;
        let inv_denominateur = 1.0 / denominateur;
        let mut facteur = 2.0 * mesure * w_val;
        let mut aux = 2.5 * numerateur * inv_norme_c_prim;
        let aux_bis = 2.0 * produit_c1_c2 * inv_norme_c_prim;
        let mut kk = jerk.lower() as i32 + first_non_zero;

        let mut jj = 1i32;
        for ii in 1..=bspl_order {
            let b1 = base[1][(ii - 1) as usize];
            let b2 = base[2][(ii - 1) as usize];
            let b3 = base[3][(ii - 1) as usize];

            // `(2.1) Derivation en X` (`.cxx:129-139`).
            grad_norme_c_prim.set_value(jj as usize, x_prim * b1 * inv_norme_c_prim);
            ngdnc_prim.set_value(
                jj as usize,
                (x_prim * b2 + x_secn * b1) - aux_bis * grad_norme_c_prim.value(jj as usize),
            );
            grad_derive_norme_c_prim
                .set_value(jj as usize, ngdnc_prim.value(jj as usize) * inv_norme_c_prim2);
            grad_num_rho.set_value(jj as usize, y_secn * b1 - y_prim * b2);
            n_grad1.set_value(jj as usize, y_troi * b1 - y_prim * b3);
            n_grad2.set_value(
                jj as usize,
                -3.0 * (num_rho * grad_derive_norme_c_prim.value(jj as usize)
                    + grad_num_rho.value(jj as usize) * derive_norme_c_prim),
            );
            num_grad.set_value(
                jj as usize,
                n_grad1.value(jj as usize) + n_grad2.value(jj as usize),
            );
            numdu_grad.set_value(
                jj as usize,
                num_grad.value(jj as usize) - aux * grad_norme_c_prim.value(jj as usize),
            );
            w_grad.set_value(jj as usize, inv_denominateur * numdu_grad.value(jj as usize));
            jerk.set_value(kk as usize, facteur * w_grad.value(jj as usize));
            jj += 1;

            // `(2.2) Derivation en Y` (`.cxx:143-154`).
            grad_norme_c_prim.set_value(jj as usize, y_prim * b1 * inv_norme_c_prim);
            ngdnc_prim.set_value(
                jj as usize,
                (y_prim * b2 + y_secn * b1) - aux_bis * grad_norme_c_prim.value(jj as usize),
            );
            grad_derive_norme_c_prim
                .set_value(jj as usize, ngdnc_prim.value(jj as usize) * inv_norme_c_prim2);
            grad_num_rho.set_value(jj as usize, -x_secn * b1 + x_prim * b2);
            n_grad1.set_value(jj as usize, -x_troi * b1 + x_prim * b3);
            n_grad2.set_value(
                jj as usize,
                -3.0 * (num_rho * grad_derive_norme_c_prim.value(jj as usize)
                    + grad_num_rho.value(jj as usize) * derive_norme_c_prim),
            );
            num_grad.set_value(
                jj as usize,
                n_grad1.value(jj as usize) + n_grad2.value(jj as usize),
            );
            numdu_grad.set_value(
                jj as usize,
                num_grad.value(jj as usize) - aux * grad_norme_c_prim.value(jj as usize),
            );
            w_grad.set_value(jj as usize, inv_denominateur * numdu_grad.value(jj as usize));
            jerk.set_value((kk + 1) as usize, facteur * w_grad.value(jj as usize));
            jj += 1;
            kk += 2;
        }

        let last_gradient_index;
        if nb_val_aux == 1 {
            // `(2.3)` (`.cxx:159-164`).
            last_gradient_index = jerk.lower() as i32 + 2 * n_poles + 1;
            let upper = w_grad.upper();
            w_grad.set_value(upper, 0.0);
            jerk.set_value(last_gradient_index as usize, 0.0);
        } else {
            last_gradient_index = jerk.lower() as i32 + 2 * n_poles;
        }

        if derivative_order < 2 {
            return ok;
        }

        // `(3) Evaluation du Hessien` (`.cxx:172-339`).
        let facteur_x = (1.0 - (x_prim * inv_norme_c_prim).powi(2)) * inv_norme_c_prim;
        let facteur_y = (1.0 - (y_prim * inv_norme_c_prim).powi(2)) * inv_norme_c_prim;
        let facteur_xy =
            -(x_prim * inv_norme_c_prim) * (y_prim * inv_norme_c_prim) * inv_norme_c_prim;
        let facteur_w = w_val * inv_norme_c_prim;

        facteur = 2.0 * mesure;

        let mut kk = first_non_zero;
        let mut k2 = last_gradient_index + (kk - 1) * kk / 2;

        let mut ii = 2i32;
        while ii <= 2 * bspl_order {
            let ii2 = ii / 2;
            let mut k1 = k2 + first_non_zero;
            k2 = k1 + kk;
            kk += 2;

            let b1_ii = base[1][(ii2 - 1) as usize];
            let b2_ii = base[2][(ii2 - 1) as usize];
            let b3_ii = base[3][(ii2 - 1) as usize];

            let mut jj = 2i32;
            while jj < ii {
                let jj2 = jj / 2;
                let b1_jj = base[1][(jj2 - 1) as usize];
                let b2_jj = base[2][(jj2 - 1) as usize];
                let b3_jj = base[3][(jj2 - 1) as usize];
                let produit = b1_ii * b1_jj;
                let produit2 = b1_ii * b2_jj + b2_ii * b1_jj;
                let produit_v = b1_ii * b3_jj - b3_ii * b1_jj;
                let h_num_rho = b1_ii * b2_jj - b2_ii * b1_jj;

                // derivation en XiXj (`.cxx:206-225`).
                let mut aux1 = inv_norme_c_prim2 * grad_norme_c_prim.value((jj - 1) as usize);
                let mut derive_aux_bis = 2.0
                    * ((x_prim * b2_jj + x_secn * b1_jj) * inv_norme_c_prim
                        - produit_c1_c2 * aux1);
                let mut h_derive_norme_c_prim = (produit2
                    - derive_aux_bis * grad_norme_c_prim.value((ii - 1) as usize)
                    - aux_bis
                        * (produit * inv_norme_c_prim
                            - x_prim * b1_ii * aux1))
                    * inv_norme_c_prim2
                    - 2.0 * ngdnc_prim.value((ii - 1) as usize) * aux1 * inv_norme_c_prim;
                let mut n_seconde = -3.0
                    * (grad_num_rho.value((ii - 1) as usize)
                        * grad_derive_norme_c_prim.value((jj - 1) as usize)
                        + num_rho * h_derive_norme_c_prim
                        + grad_num_rho.value((jj - 1) as usize)
                            * grad_derive_norme_c_prim.value((ii - 1) as usize));
                let mut d_seconde = facteur_x * produit;
                aux = norme_c_prim * n_seconde
                    + num_grad.value((ii - 1) as usize)
                        * grad_norme_c_prim.value((jj - 1) as usize)
                    - 2.5
                        * (num_grad.value((jj - 1) as usize)
                            * grad_norme_c_prim.value((ii - 1) as usize)
                            + d_seconde * numerateur);
                let mut v_intermed = inv_denominateur
                    * (aux
                        - 3.5
                            * grad_norme_c_prim.value((jj - 1) as usize)
                            * numdu_grad.value((ii - 1) as usize));
                jerk.set_value(
                    k1 as usize,
                    facteur
                        * (w_grad.value((ii - 1) as usize) * w_grad.value((jj - 1) as usize)
                            + facteur_w * v_intermed),
                );
                k1 += 1;

                // derivation en XiYj (`.cxx:227-245`).
                aux1 = inv_norme_c_prim2 * grad_norme_c_prim.value(jj as usize);
                derive_aux_bis = 2.0
                    * ((y_prim * b2_jj + y_secn * b1_jj) * inv_norme_c_prim
                        - produit_c1_c2 * aux1);
                h_derive_norme_c_prim = (-derive_aux_bis
                    * grad_norme_c_prim.value((ii - 1) as usize)
                    + aux_bis * x_prim * b1_ii * aux1)
                    * inv_norme_c_prim2
                    - 2.0 * ngdnc_prim.value((ii - 1) as usize) * aux1 * inv_norme_c_prim;
                n_seconde = produit_v
                    - 3.0
                        * (grad_num_rho.value((ii - 1) as usize)
                            * grad_derive_norme_c_prim.value(jj as usize)
                            + num_rho * h_derive_norme_c_prim
                            + grad_num_rho.value(jj as usize)
                                * grad_derive_norme_c_prim.value((ii - 1) as usize)
                            + h_num_rho * derive_norme_c_prim);
                d_seconde = facteur_xy * produit;
                aux = norme_c_prim * n_seconde
                    + num_grad.value((ii - 1) as usize) * grad_norme_c_prim.value(jj as usize)
                    - 2.5
                        * (num_grad.value(jj as usize)
                            * grad_norme_c_prim.value((ii - 1) as usize)
                            + d_seconde * numerateur);
                v_intermed = inv_denominateur
                    * (aux
                        - 3.5
                            * grad_norme_c_prim.value(jj as usize)
                            * numdu_grad.value((ii - 1) as usize));
                jerk.set_value(
                    k1 as usize,
                    facteur
                        * (w_grad.value((ii - 1) as usize) * w_grad.value(jj as usize)
                            + facteur_w * v_intermed),
                );
                k1 += 1;

                // derivation en YiXj (`.cxx:247-266`).
                aux1 = inv_norme_c_prim2 * grad_norme_c_prim.value((jj - 1) as usize);
                derive_aux_bis = 2.0
                    * ((x_prim * b2_jj + x_secn * b1_jj) * inv_norme_c_prim
                        - produit_c1_c2 * aux1);
                h_derive_norme_c_prim = (-derive_aux_bis * grad_norme_c_prim.value(ii as usize)
                    + aux_bis * y_prim * b1_ii * aux1)
                    * inv_norme_c_prim2
                    - 2.0 * ngdnc_prim.value(ii as usize) * aux1 * inv_norme_c_prim;
                n_seconde = -produit_v
                    - 3.0
                        * (grad_num_rho.value(ii as usize)
                            * grad_derive_norme_c_prim.value((jj - 1) as usize)
                            + num_rho * h_derive_norme_c_prim
                            + grad_num_rho.value((jj - 1) as usize)
                                * grad_derive_norme_c_prim.value(ii as usize)
                            - h_num_rho * derive_norme_c_prim);
                aux = norme_c_prim * n_seconde
                    + num_grad.value(ii as usize) * grad_norme_c_prim.value((jj - 1) as usize)
                    - 2.5
                        * (num_grad.value((jj - 1) as usize) * grad_norme_c_prim.value(ii as usize)
                            + d_seconde * numerateur);
                v_intermed = inv_denominateur
                    * (aux
                        - 3.5
                            * grad_norme_c_prim.value((jj - 1) as usize)
                            * numdu_grad.value(ii as usize));
                jerk.set_value(
                    k2 as usize,
                    facteur
                        * (w_grad.value(ii as usize) * w_grad.value((jj - 1) as usize)
                            + facteur_w * v_intermed),
                );
                k2 += 1;

                // derivation en YiYj (`.cxx:268-285`).
                aux1 = inv_norme_c_prim2 * grad_norme_c_prim.value(jj as usize);
                derive_aux_bis = 2.0
                    * ((y_prim * b2_jj + y_secn * b1_jj) * inv_norme_c_prim
                        - produit_c1_c2 * aux1);
                h_derive_norme_c_prim = (produit2
                    - derive_aux_bis * grad_norme_c_prim.value(ii as usize)
                    - aux_bis * (produit * inv_norme_c_prim - y_prim * b1_ii * aux1))
                    * inv_norme_c_prim2
                    - 2.0 * ngdnc_prim.value(ii as usize) * aux1 * inv_norme_c_prim;
                n_seconde = -3.0
                    * (grad_num_rho.value(ii as usize)
                        * grad_derive_norme_c_prim.value(jj as usize)
                        + num_rho * h_derive_norme_c_prim
                        + grad_num_rho.value(jj as usize)
                            * grad_derive_norme_c_prim.value(ii as usize));
                d_seconde = facteur_y * produit;
                aux = n_seconde * norme_c_prim
                    + num_grad.value(ii as usize) * grad_norme_c_prim.value(jj as usize)
                    - 2.5
                        * (num_grad.value(jj as usize) * grad_norme_c_prim.value(ii as usize)
                            + d_seconde * numerateur);
                v_intermed = inv_denominateur
                    * (aux
                        - 3.5
                            * grad_norme_c_prim.value(jj as usize)
                            * numdu_grad.value(ii as usize));
                jerk.set_value(
                    k2 as usize,
                    facteur
                        * (w_grad.value(ii as usize) * w_grad.value(jj as usize)
                            + facteur_w * v_intermed),
                );
                k2 += 1;

                jj += 2;
            }

            // case where jj = ii (`.cxx:288-338`).
            let produit = b1_ii * b1_ii;
            let produit2 = 2.0 * b1_ii * b2_ii;

            // derivation en XiXi.
            let mut aux1 = inv_norme_c_prim2 * grad_norme_c_prim.value((ii - 1) as usize);
            let mut derive_aux_bis = 2.0
                * ((x_prim * b2_ii + x_secn * b1_ii) * inv_norme_c_prim - produit_c1_c2 * aux1);
            let mut h_derive_norme_c_prim = (produit2
                - derive_aux_bis * grad_norme_c_prim.value((ii - 1) as usize)
                - aux_bis * (produit * inv_norme_c_prim - x_prim * b1_ii * aux1))
                * inv_norme_c_prim2
                - 2.0 * ngdnc_prim.value((ii - 1) as usize) * aux1 * inv_norme_c_prim;
            let mut n_seconde = -3.0
                * (2.0
                    * grad_num_rho.value((ii - 1) as usize)
                    * grad_derive_norme_c_prim.value((ii - 1) as usize)
                    + num_rho * h_derive_norme_c_prim);
            let mut d_seconde = facteur_x * produit;
            aux = n_seconde * norme_c_prim
                - 1.5
                    * num_grad.value((ii - 1) as usize)
                    * grad_norme_c_prim.value((ii - 1) as usize)
                - 2.5 * d_seconde * numerateur;
            let mut v_intermed = inv_denominateur
                * (aux
                    - 3.5
                        * grad_norme_c_prim.value((ii - 1) as usize)
                        * numdu_grad.value((ii - 1) as usize));
            jerk.set_value(
                k1 as usize,
                facteur
                    * (w_grad.value((ii - 1) as usize) * w_grad.value((ii - 1) as usize)
                        + facteur_w * v_intermed),
            );

            // derivation en XiYi.
            aux1 = inv_norme_c_prim2 * grad_norme_c_prim.value(ii as usize);
            derive_aux_bis = 2.0
                * ((y_prim * b2_ii + y_secn * b1_ii) * inv_norme_c_prim - produit_c1_c2 * aux1);
            h_derive_norme_c_prim = (-derive_aux_bis
                * grad_norme_c_prim.value((ii - 1) as usize)
                + aux_bis * x_prim * b1_ii * aux1)
                * inv_norme_c_prim2
                - 2.0 * ngdnc_prim.value((ii - 1) as usize) * aux1 * inv_norme_c_prim;
            n_seconde = -3.0
                * (grad_num_rho.value((ii - 1) as usize)
                    * grad_derive_norme_c_prim.value(ii as usize)
                    + num_rho * h_derive_norme_c_prim
                    + grad_num_rho.value(ii as usize)
                        * grad_derive_norme_c_prim.value((ii - 1) as usize));
            d_seconde = facteur_xy * produit;
            aux = n_seconde * norme_c_prim
                + num_grad.value(ii as usize) * grad_norme_c_prim.value((ii - 1) as usize)
                - 2.5
                    * (num_grad.value((ii - 1) as usize) * grad_norme_c_prim.value(ii as usize)
                        + d_seconde * numerateur);
            v_intermed = inv_denominateur
                * (aux
                    - 3.5
                        * grad_norme_c_prim.value((ii - 1) as usize)
                        * numdu_grad.value(ii as usize));
            jerk.set_value(
                k2 as usize,
                facteur
                    * (w_grad.value(ii as usize) * w_grad.value((ii - 1) as usize)
                        + facteur_w * v_intermed),
            );
            k2 += 1;

            // derivation en YiYi (Aux1 / DeriveAuxBis from previous step).
            h_derive_norme_c_prim = (produit2
                - derive_aux_bis * grad_norme_c_prim.value(ii as usize)
                - aux_bis * (produit * inv_norme_c_prim - y_prim * b1_ii * aux1))
                * inv_norme_c_prim2
                - 2.0 * ngdnc_prim.value(ii as usize) * aux1 * inv_norme_c_prim;
            n_seconde = -3.0
                * (2.0
                    * grad_num_rho.value(ii as usize)
                    * grad_derive_norme_c_prim.value(ii as usize)
                    + num_rho * h_derive_norme_c_prim);
            d_seconde = facteur_y * produit;
            aux = n_seconde * norme_c_prim
                - 1.5 * num_grad.value(ii as usize) * grad_norme_c_prim.value(ii as usize)
                - 2.5 * d_seconde * numerateur;
            v_intermed = inv_denominateur
                * (aux
                    - 3.5 * grad_norme_c_prim.value(ii as usize) * numdu_grad.value(ii as usize));
            jerk.set_value(
                k2 as usize,
                facteur
                    * (w_grad.value(ii as usize) * w_grad.value(ii as usize)
                        + facteur_w * v_intermed),
            );

            ii += 2;
        }

        ok
    }
}
