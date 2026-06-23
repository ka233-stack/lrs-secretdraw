use crate::bip::BIP;
use crate::draw::utils::hash_to_field_from_sk_commitment;
use crate::draw::*;
use crate::error::Error;
use crate::kzg::PowersOfTau;
use crate::rng::FiatShamirRng;
use crate::sigma::prover::SigmaProver;
use crate::sme::prover::SMEProver;
use crate::utils::*;
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, PrimeGroup, VariableBaseMSM};
use ark_ff::{Field, One, Zero};
use ark_poly::{
    univariate::DensePolynomial, DenseUVPolynomial, EvaluationDomain, Polynomial,
    Radix2EvaluationDomain,
};
use ark_std::{rand::RngCore, UniformRand};

#[allow(non_snake_case)]
impl<E: Pairing, FS: FiatShamirRng> DrawArgument<E, FS> {
    pub fn draw<R: RngCore>(
        rng: &mut R,
        srs: &PowersOfTau<E>,
        N: usize,
        prover_key: &DrawProverKey<E>,
        pk_list: &Vec<E::G1Affine>,
        selected_index: usize,
    ) -> Result<(E::G1Affine, DrawProof<E>), Error> {
        assert!(
            pk_list.len() == N - 1,
            "pk_list should have length N-1 for Draw"
        );
        assert!(selected_index < N - 1, "selected index out of range");

        let r = E::ScalarField::rand(rng);
        let cm_r = (E::G1::generator() * r).into_affine();
        let dpk = (pk_list[selected_index] * r).into_affine();

        let eta = E::ScalarField::rand(rng);
        let cm_l1_for_hash = prover_key.bip_prover_key.cm_L1;
        let cm_eta_l1_for_hash = (cm_l1_for_hash.into_group() * eta).into_affine();
        let t = hash_to_field_from_sk_commitment::<E>(
            &prover_key.bip_prover_key.cm_sk0,
            &dpk,
            &cm_r,
            &cm_eta_l1_for_hash,
        );
        let v = (dpk * t).into_affine();

        let alpha = E::ScalarField::rand(rng);
        let rho_t1 = E::ScalarField::rand(rng);
        let rho_t2 = E::ScalarField::rand(rng);

        let mut t_tilde = vec![alpha, t];
        t_tilde.extend(std::iter::repeat(E::ScalarField::zero()).take(N - 2));

        let domain_N = Radix2EvaluationDomain::new(N).unwrap();
        let zh_poly = DensePolynomial::from(domain_N.vanishing_polynomial());
        let t_poly_base = low_degree_encoding(&t_tilde, domain_N);
        let t_poly_with_blind = add_vanishing_blind(&t_poly_base, &zh_poly, rho_t1, rho_t2);
        let cm_alpha = (E::G1::generator() * alpha).into_affine();
        let cm_alpha_r = (cm_r.into_group() * alpha).into_affine();

        let mut f = vec![E::ScalarField::zero(); N];
        f[0] = alpha;
        f[selected_index + 1] = t;

        let r_inv = r.inverse().unwrap();
        let s = (cm_alpha.into_group() * eta + v.into_group() * r_inv).into_affine();

        let rho_f1 = E::ScalarField::rand(rng);
        let rho_f2 = E::ScalarField::rand(rng);

        let f_poly_base = low_degree_encoding(&f, domain_N);
        let f_poly_with_blind = add_vanishing_blind(&f_poly_base, &zh_poly, rho_f1, rho_f2);
        let (cm_t, cm_f) = commit_draw_values::<E>(
            srs,
            N,
            prover_key,
            selected_index,
            t,
            alpha,
            rho_t1,
            rho_t2,
            rho_f1,
            rho_f2,
        );

        let cm_L1 = prover_key.bip_prover_key.cm_L1;
        let cm_eta_L1 = (cm_L1.into_group() * eta).into_affine();

        let pi_bip = BIP::<E>::prove_bip(
            &prover_key.bip_prover_key,
            &cm_eta_L1,
            &eta,
            &f,
            &rho_f1,
            &rho_f2,
        );

        let t1 = t_poly_with_blind.evaluate(&E::ScalarField::one());
        assert_eq!(t1, alpha, "t(1) should equal alpha");

        let pi_sme = SMEProver::<E, FS>::prove_sme(
            srs,
            rng,
            N,
            &prover_key.sme_prover_aux,
            &cm_t,
            &cm_alpha,
            &cm_f,
            &t_tilde,
            &f,
            &t_poly_with_blind,
            &f_poly_with_blind,
            (rho_t1, rho_t2),
        );

        let pi_sigma = SigmaProver::prove(
            rng,
            srs,
            &s,
            &v,
            &cm_alpha,
            &cm_r,
            &cm_alpha_r,
            &cm_L1,
            &cm_eta_L1,
            &alpha,
            &r,
            &eta,
        );

        let proof = DrawProof {
            cm_r,
            cm_t,
            cm_alpha,
            cm_alpha_r,
            s,
            cm_f,
            cm_eta_L1,
            pi_bip,
            pi_sme,
            pi_sigma,
        };

        Ok((dpk, proof))
    }
}

pub(crate) fn commit_draw_values<E: Pairing>(
    srs: &PowersOfTau<E>,
    domain_size: usize,
    prover_key: &DrawProverKey<E>,
    selected_index: usize,
    t_value: E::ScalarField,
    alpha: E::ScalarField,
    rho_t1: E::ScalarField,
    rho_t2: E::ScalarField,
    rho_f1: E::ScalarField,
    rho_f2: E::ScalarField,
) -> (E::G1Affine, E::G2Affine) {
    assert!(
        srs.powers_of_g.len() > domain_size + 1 && srs.powers_of_h.len() > domain_size + 1,
        "SRS must contain powers up to X^(N+1) for draw commitments"
    );
    assert!(
        prover_key.cm_li_g1.len() > 1,
        "draw commitments require the first two Lagrange bases"
    );
    assert!(
        selected_index + 1 < prover_key.bip_prover_key.cm_li_2.len(),
        "selected index out of range for draw commitments"
    );

    let cm_zh_g1 = srs.powers_of_g[domain_size].into_group() - srs.powers_of_g[0].into_group();
    let cm_xzh_g1 = srs.powers_of_g[domain_size + 1].into_group() - srs.powers_of_g[1].into_group();
    let cm_zh_g2 = srs.powers_of_h[domain_size].into_group() - srs.powers_of_h[0].into_group();
    let cm_xzh_g2 = srs.powers_of_h[domain_size + 1].into_group() - srs.powers_of_h[1].into_group();

    let mut t_bases = Vec::with_capacity(4);
    let mut t_scalars = Vec::with_capacity(4);
    t_bases.push(prover_key.cm_li_g1[0]);
    t_scalars.push(alpha);
    if !t_value.is_zero() {
        t_bases.push(prover_key.cm_li_g1[1]);
        t_scalars.push(t_value);
    }
    t_bases.push(cm_zh_g1.into_affine());
    t_scalars.push(rho_t1);
    t_bases.push(cm_xzh_g1.into_affine());
    t_scalars.push(rho_t2);
    let cm_t = E::G1::msm(&t_bases, &t_scalars).unwrap();

    let mut f_bases = Vec::with_capacity(4);
    let mut f_scalars = Vec::with_capacity(4);
    f_bases.push(prover_key.bip_prover_key.cm_li_2[0]);
    f_scalars.push(alpha);
    if !t_value.is_zero() {
        f_bases.push(prover_key.bip_prover_key.cm_li_2[selected_index + 1]);
        f_scalars.push(t_value);
    }
    f_bases.push(cm_zh_g2.into_affine());
    f_scalars.push(rho_f1);
    f_bases.push(cm_xzh_g2.into_affine());
    f_scalars.push(rho_f2);
    let cm_f = E::G2::msm(&f_bases, &f_scalars).unwrap();

    (cm_t.into_affine(), cm_f.into_affine())
}

fn add_vanishing_blind<F: Field>(
    base: &DensePolynomial<F>,
    zh: &DensePolynomial<F>,
    rho1: F,
    rho2: F,
) -> DensePolynomial<F> {
    let mut coeffs = base.coeffs.clone();
    coeffs.resize(zh.coeffs.len() + 1, F::zero());
    for (i, coeff) in zh.coeffs.iter().enumerate() {
        coeffs[i] += *coeff * rho1;
        coeffs[i + 1] += *coeff * rho2;
    }
    DensePolynomial::from_coefficients_vec(coeffs)
}
