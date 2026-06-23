use crate::kzg::PowersOfTau;
use crate::utils::{
    batch_mul_g1_affine, compute_all_lagrange_polynomials, compute_tau_domain_evals, kzg_commit,
    kzg_commit_g2,
};
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::One;
use ark_poly::univariate::DensePolynomial;
use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use rayon::prelude::*;

#[allow(non_snake_case)]
#[derive(Clone, Debug, CanonicalSerialize, CanonicalDeserialize)]
pub struct SMEProverAux<E: Pairing> {
    pub lagrange_polys: Vec<DensePolynomial<E::ScalarField>>,
    pub Z_H: DensePolynomial<E::ScalarField>,
}

#[allow(non_snake_case)]
#[derive(Clone, Debug, CanonicalSerialize, CanonicalDeserialize)]
pub struct SMEVerifierAux<E: Pairing> {
    pub domain_gen: E::ScalarField,
    pub L1: DensePolynomial<E::ScalarField>,
    pub cm_Li: Vec<E::G1Affine>,
    pub Z_H: DensePolynomial<E::ScalarField>,
    pub cm_ZH_2: E::G2Affine,
    pub cm_L1_2: E::G2Affine,
    pub cm_tau_minus_1: E::G2Affine,
}

#[allow(non_snake_case)]
pub fn precompute<E: Pairing>(
    srs: &PowersOfTau<E>,
    N: usize,
) -> (SMEProverAux<E>, SMEVerifierAux<E>) {
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(N).unwrap();
    let lagrange_polys = compute_all_lagrange_polynomials(domain);
    let z_h = DensePolynomial::from(domain.vanishing_polynomial());
    precompute_with_lagrange_polys(srs, &lagrange_polys, &z_h)
}

#[allow(non_snake_case)]
pub fn precompute_serial<E: Pairing>(
    srs: &PowersOfTau<E>,
    N: usize,
) -> (SMEProverAux<E>, SMEVerifierAux<E>) {
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(N).unwrap();
    let lagrange_polys = compute_all_lagrange_polynomials(domain);
    let z_h = DensePolynomial::from(domain.vanishing_polynomial());
    precompute_with_lagrange_polys_serial(srs, &lagrange_polys, &z_h)
}

#[allow(non_snake_case)]
pub fn precompute_with_tau<E: Pairing>(
    N: usize,
    srs: &PowersOfTau<E>,
    tau: &E::ScalarField,
    lagrange_polys: &Vec<DensePolynomial<E::ScalarField>>,
) -> (SMEProverAux<E>, SMEVerifierAux<E>) {
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(N).unwrap();
    let z_h = DensePolynomial::from(domain.vanishing_polynomial());
    precompute_with_tau_from_lagrange_polys(srs, tau, lagrange_polys, &z_h)
}

#[allow(non_snake_case)]
pub fn precompute_with_lagrange_polys<E: Pairing>(
    srs: &PowersOfTau<E>,
    lagrange_polys: &[DensePolynomial<E::ScalarField>],
    z_h: &DensePolynomial<E::ScalarField>,
) -> (SMEProverAux<E>, SMEVerifierAux<E>) {
    let n = lagrange_polys.len();
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(n).unwrap();
    let cm_Li: Vec<E::G1Affine> = (1..n)
        .into_par_iter()
        .map(|i| kzg_commit::<E>(&srs.powers_of_g, &lagrange_polys[i]))
        .collect();
    let cm_ZH_2 = kzg_commit_g2::<E>(&srs.powers_of_h, z_h);
    let cm_L1_2 = kzg_commit_g2::<E>(&srs.powers_of_h, &lagrange_polys[0]);
    let cm_tau_minus_1 =
        (srs.powers_of_h[1] + (srs.powers_of_h[0] * (-E::ScalarField::one()))).into_affine();

    let aux_P = SMEProverAux {
        lagrange_polys: lagrange_polys.to_vec(),
        Z_H: z_h.clone(),
    };
    let aux_V = SMEVerifierAux {
        domain_gen: domain.group_gen,
        L1: lagrange_polys[0].clone(),
        cm_Li,
        Z_H: z_h.clone(),
        cm_ZH_2,
        cm_L1_2,
        cm_tau_minus_1,
    };

    (aux_P, aux_V)
}

#[allow(non_snake_case)]
pub fn precompute_with_lagrange_polys_serial<E: Pairing>(
    srs: &PowersOfTau<E>,
    lagrange_polys: &[DensePolynomial<E::ScalarField>],
    z_h: &DensePolynomial<E::ScalarField>,
) -> (SMEProverAux<E>, SMEVerifierAux<E>) {
    let n = lagrange_polys.len();
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(n).unwrap();
    let cm_Li: Vec<E::G1Affine> = (1..n)
        .map(|i| kzg_commit::<E>(&srs.powers_of_g, &lagrange_polys[i]))
        .collect();
    let cm_ZH_2 = kzg_commit_g2::<E>(&srs.powers_of_h, z_h);
    let cm_L1_2 = kzg_commit_g2::<E>(&srs.powers_of_h, &lagrange_polys[0]);
    let cm_tau_minus_1 =
        (srs.powers_of_h[1] + (srs.powers_of_h[0] * (-E::ScalarField::one()))).into_affine();

    let aux_P = SMEProverAux {
        lagrange_polys: lagrange_polys.to_vec(),
        Z_H: z_h.clone(),
    };
    let aux_V = SMEVerifierAux {
        domain_gen: domain.group_gen,
        L1: lagrange_polys[0].clone(),
        cm_Li,
        Z_H: z_h.clone(),
        cm_ZH_2,
        cm_L1_2,
        cm_tau_minus_1,
    };

    (aux_P, aux_V)
}

#[allow(non_snake_case)]
pub fn precompute_with_tau_from_lagrange_polys<E: Pairing>(
    srs: &PowersOfTau<E>,
    tau: &E::ScalarField,
    lagrange_polys: &[DensePolynomial<E::ScalarField>],
    z_h: &DensePolynomial<E::ScalarField>,
) -> (SMEProverAux<E>, SMEVerifierAux<E>) {
    let n = lagrange_polys.len();
    let domain = Radix2EvaluationDomain::<E::ScalarField>::new(n).unwrap();
    let tau_domain = compute_tau_domain_evals::<E::ScalarField>(n, tau);

    let cm_Li = batch_mul_g1_affine::<E>(srs.powers_of_g[0], &tau_domain.li_at_tau[1..]);
    let cm_ZH_2 = (srs.powers_of_h[0] * tau_domain.zh_at_tau).into_affine();
    let cm_L1_2 = (srs.powers_of_h[0] * tau_domain.li_at_tau[0]).into_affine();
    let cm_tau_minus_1 = (srs.powers_of_h[0] * (*tau - E::ScalarField::one())).into_affine();

    let aux_P = SMEProverAux {
        lagrange_polys: lagrange_polys.to_vec(),
        Z_H: z_h.clone(),
    };
    let aux_V = SMEVerifierAux {
        domain_gen: domain.group_gen,
        L1: lagrange_polys[0].clone(),
        cm_Li,
        Z_H: z_h.clone(),
        cm_ZH_2,
        cm_L1_2,
        cm_tau_minus_1,
    };

    let _ = z_h;
    (aux_P, aux_V)
}
