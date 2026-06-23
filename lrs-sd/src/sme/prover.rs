use crate::kzg::PowersOfTau;
use crate::rng::FiatShamirRng;
use crate::utils::kzg_commit;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::{batch_inversion, One, Zero};
use ark_poly::univariate::DensePolynomial;
use ark_poly::{
    DenseUVPolynomial, EvaluationDomain, Evaluations, GeneralEvaluationDomain, Polynomial,
    Radix2EvaluationDomain,
};
use ark_std::UniformRand;
use rand::RngCore;

use super::{precompute::SMEProverAux, FSAbsorbQ, FSAbsorbVals, FSAbsorbZ, FSInit1, SMEProof};

#[allow(non_snake_case)]
pub struct SMEProver<E: Pairing, FS: FiatShamirRng> {
    _e: core::marker::PhantomData<E>,
    _fs: core::marker::PhantomData<FS>,
}

#[allow(non_snake_case)]
impl<E: Pairing, FS: FiatShamirRng> SMEProver<E, FS> {
    pub fn prove_sme<R: RngCore>(
        srs: &PowersOfTau<E>,
        rng: &mut R,
        N: usize,
        aux_P: &SMEProverAux<E>,
        cm_t: &E::G1Affine,
        cm_t1: &E::G1Affine,
        cm_f: &E::G2Affine,
        t: &Vec<E::ScalarField>,
        f: &Vec<E::ScalarField>,
        t_poly: &DensePolynomial<E::ScalarField>,
        f_poly: &DensePolynomial<E::ScalarField>,
        t_blinders: (E::ScalarField, E::ScalarField),
    ) -> SMEProof<E> {
        let domain = Radix2EvaluationDomain::<E::ScalarField>::new(N).unwrap();

        let init: FSInit1<E> = FSInit1 {
            cm_t: *cm_t,
            cm_t1: *cm_t1,
            cm_f: *cm_f,
        };
        let mut fs = FS::initialize(&init);
        let beta = E::ScalarField::rand(&mut fs);

        let ZH = aux_P.Z_H.clone();

        let mut Z_evals = vec![E::ScalarField::zero(); N];
        Z_evals[0] = E::ScalarField::one();
        let mut f_plus_beta_evals: Vec<E::ScalarField> = f.iter().map(|fi| *fi + beta).collect();
        assert!(
            !f_plus_beta_evals.iter().any(|x| x.is_zero()),
            "f(i) + beta must be non-zero over H"
        );
        batch_inversion(&mut f_plus_beta_evals);
        for i in 0..N - 1 {
            Z_evals[i + 1] = Z_evals[i] * (t[i] + beta) * f_plus_beta_evals[i];
        }
        assert_eq!(Z_evals[0], E::ScalarField::one(), "Z(1) must equal 1");
        let Z_poly = Evaluations::from_vec_and_domain(Z_evals, domain).interpolate();

        let rho1 = E::ScalarField::rand(rng);
        let rho2 = E::ScalarField::rand(rng);
        let mut XZH = ZH.clone();
        XZH.coeffs.insert(0, E::ScalarField::zero());

        let tilde_Z = &Z_poly + &(ZH.clone() * rho1) + &(XZH.clone() * rho2);
        let cm_tilde_Z = kzg_commit::<E>(&srs.powers_of_g, &tilde_Z);

        let fs_z: FSAbsorbZ<E> = FSAbsorbZ { cm_tilde_Z };
        fs.absorb(&fs_z);
        let gamma = E::ScalarField::rand(&mut fs);

        let omega = domain.group_gen;
        let tilde_Z_wX = Self::scale_X(&tilde_Z, omega);
        let mut f_plus_beta = f_poly.clone();
        f_plus_beta.coeffs[0] += beta;
        let mut t_plus_beta = t_poly.clone();
        t_plus_beta.coeffs[0] += beta;

        let mut tilde_Z_minus_1 = tilde_Z.clone();
        tilde_Z_minus_1.coeffs[0] -= E::ScalarField::one();

        let C = Self::constraint_polynomial(
            &tilde_Z_wX,
            &f_plus_beta,
            &tilde_Z,
            &t_plus_beta,
            &aux_P.lagrange_polys[0],
            gamma,
            &tilde_Z_minus_1,
        );
        let (q, _r) = C.divide_by_vanishing_poly(domain);
        let cm_q = kzg_commit::<E>(&srs.powers_of_g, &q);

        let fs_q: FSAbsorbQ<E> = FSAbsorbQ { cm_q };
        fs.absorb(&fs_q);
        let zeta = E::ScalarField::rand(&mut fs);

        let v_t = t_poly.evaluate(&zeta);
        let v_f = f_poly.evaluate(&zeta);
        let v_Z = tilde_Z.evaluate(&zeta);
        let v_Zp = tilde_Z_wX.evaluate(&zeta);
        let v_q = q.evaluate(&zeta);

        let fs_vals: FSAbsorbVals<E> = FSAbsorbVals { v_t, v_f, v_Z, v_q };
        fs.absorb(&fs_vals);
        let mu = E::ScalarField::rand(&mut fs);

        let mu_sq = mu * mu;
        let mu_cu = mu_sq * mu;
        let v_P = v_t + mu * v_f + mu_sq * v_Z + mu_cu * v_q;
        let P_poly = t_poly + &(f_poly * mu) + &(&tilde_Z * mu_sq) + &(&q * mu_cu);

        let pi_qt =
            (srs.powers_of_g[0] * t_blinders.0 + srs.powers_of_g[1] * t_blinders.1).into_affine();

        let mut f_minus_t1 = f_poly.clone();
        f_minus_t1.coeffs[0] -= t[0];
        let qf = Self::divide_by_linear(&f_minus_t1, E::ScalarField::one());
        let pi_qf = kzg_commit::<E>(&srs.powers_of_g, &qf);

        let zeta_w = zeta * omega;
        let mut Z_minus_vZp = tilde_Z.clone();
        Z_minus_vZp.coeffs[0] -= v_Zp;
        let q_Zp = Self::divide_by_linear(&Z_minus_vZp, zeta_w);
        let pi_Zp = kzg_commit::<E>(&srs.powers_of_g, &q_Zp);

        let mut P_minus_vP = P_poly.clone();
        P_minus_vP.coeffs[0] -= v_P;
        let q_P = Self::divide_by_linear(&P_minus_vP, zeta);
        let pi_P = kzg_commit::<E>(&srs.powers_of_g, &q_P);

        SMEProof {
            cm_tilde_Z,
            cm_q,
            v_t,
            v_f,
            v_Z,
            v_Zp,
            v_q,
            pi_qt,
            pi_qf,
            pi_Zp,
            pi_P,
        }
    }

    fn scale_X(
        p: &DensePolynomial<E::ScalarField>,
        w: E::ScalarField,
    ) -> DensePolynomial<E::ScalarField> {
        let mut wpow = E::ScalarField::one();
        let coeffs = p
            .coeffs
            .iter()
            .map(|c| {
                let r = *c * wpow;
                wpow *= w;
                r
            })
            .collect::<Vec<_>>();
        DensePolynomial::from_coefficients_vec(coeffs)
    }

    fn divide_by_linear(
        p: &DensePolynomial<E::ScalarField>,
        point: E::ScalarField,
    ) -> DensePolynomial<E::ScalarField> {
        let len = p.coeffs.len();
        if len <= 1 {
            return DensePolynomial::zero();
        }

        let mut quotient = vec![E::ScalarField::zero(); len - 1];
        quotient[len - 2] = p.coeffs[len - 1];
        for i in (0..len - 2).rev() {
            quotient[i] = p.coeffs[i + 1] + point * quotient[i + 1];
        }

        DensePolynomial::from_coefficients_vec(quotient)
    }

    fn constraint_polynomial(
        z_wx: &DensePolynomial<E::ScalarField>,
        f_plus_beta: &DensePolynomial<E::ScalarField>,
        z: &DensePolynomial<E::ScalarField>,
        t_plus_beta: &DensePolynomial<E::ScalarField>,
        l1: &DensePolynomial<E::ScalarField>,
        gamma: E::ScalarField,
        z_minus_1: &DensePolynomial<E::ScalarField>,
    ) -> DensePolynomial<E::ScalarField> {
        let product_len = [
            z_wx.coeffs.len() + f_plus_beta.coeffs.len() - 1,
            z.coeffs.len() + t_plus_beta.coeffs.len() - 1,
            l1.coeffs.len() + z_minus_1.coeffs.len() - 1,
        ]
        .into_iter()
        .max()
        .unwrap();
        let domain = GeneralEvaluationDomain::<E::ScalarField>::new(product_len)
            .expect("field is not smooth enough to construct multiplication domain");

        let mut c_evals = z_wx.evaluate_over_domain_by_ref(domain);
        let f_evals = f_plus_beta.evaluate_over_domain_by_ref(domain);
        c_evals *= &f_evals;

        let mut second_evals = z.evaluate_over_domain_by_ref(domain);
        let t_evals = t_plus_beta.evaluate_over_domain_by_ref(domain);
        second_evals *= &t_evals;
        c_evals -= &second_evals;

        let mut l1_evals = l1.evaluate_over_domain_by_ref(domain);
        let z_minus_1_evals = z_minus_1.evaluate_over_domain_by_ref(domain);
        l1_evals *= &z_minus_1_evals;
        l1_evals.evals.iter_mut().for_each(|eval| *eval *= gamma);
        c_evals += &l1_evals;

        c_evals.interpolate()
    }
}
