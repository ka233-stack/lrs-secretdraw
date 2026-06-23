use crate::bip::key_pair::PublicKey;
use crate::bip::BIP;
use crate::utils::compute_all_lagrange_polynomials;
use crate::{DrawArgument, DrawProverKey, DrawVerifierKey, FiatShamirRng, PowersOfTau};
use ark_ec::pairing::Pairing;
use ark_poly::univariate::DensePolynomial;
use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};

#[derive(Clone)]
pub struct DomainPrecompute<E: Pairing> {
    pub lagrange_polynomials: Vec<DensePolynomial<E::ScalarField>>,
    pub zh_poly: DensePolynomial<E::ScalarField>,
}

impl<E: Pairing> DomainPrecompute<E> {
    pub fn new(n: usize) -> Self {
        let domain = Radix2EvaluationDomain::<E::ScalarField>::new(n).unwrap();
        let lagrange_polynomials = compute_all_lagrange_polynomials(domain);
        let zh_poly = DensePolynomial::from(domain.vanishing_polynomial());

        Self {
            lagrange_polynomials,
            zh_poly,
        }
    }
}

#[allow(non_snake_case)]
impl<E: Pairing, FS: FiatShamirRng> DrawArgument<E, FS> {
    pub fn precompute_serial(
        srs: &PowersOfTau<E>,
        N: usize,
        pk: &Vec<PublicKey<E>>,
    ) -> (DrawProverKey<E>, DrawVerifierKey<E>) {
        let domain_precompute = DomainPrecompute::<E>::new(N);
        Self::precompute_with_domain_serial(srs, pk, &domain_precompute)
    }

    pub fn precompute(
        srs: &PowersOfTau<E>,
        N: usize,
        pk: &Vec<PublicKey<E>>,
    ) -> (DrawProverKey<E>, DrawVerifierKey<E>) {
        let domain_precompute = DomainPrecompute::<E>::new(N);
        Self::precompute_with_domain(srs, pk, &domain_precompute)
    }

    pub fn precompute_with_domain_serial(
        srs: &PowersOfTau<E>,
        pk: &Vec<PublicKey<E>>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> (DrawProverKey<E>, DrawVerifierKey<E>) {
        let (bip_prover_key, bip_verifier_key) = BIP::<E>::precompute_with_domain_serial(
            pk,
            srs,
            &domain_precompute.lagrange_polynomials,
        )
        .expect("BIP precompute should not fail");

        let (sme_prover_aux, sme_verifier_aux) =
            crate::sme::precompute::precompute_with_lagrange_polys_serial(
                srs,
                &domain_precompute.lagrange_polynomials,
                &domain_precompute.zh_poly,
            );

        (
            DrawProverKey {
                cm_li_g1: build_draw_lagrange_commitments_g1::<E>(
                    bip_prover_key.cm_L1,
                    &sme_verifier_aux.cm_Li,
                ),
                bip_prover_key,
                sme_prover_aux,
            },
            DrawVerifierKey {
                bip_verifier_key,
                sme_verifier_aux,
            },
        )
    }

    pub fn precompute_with_domain(
        srs: &PowersOfTau<E>,
        pk: &Vec<PublicKey<E>>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> (DrawProverKey<E>, DrawVerifierKey<E>) {
        let (bip_prover_key, bip_verifier_key) =
            BIP::<E>::precompute_with_domain(pk, srs, &domain_precompute.lagrange_polynomials)
                .expect("BIP precompute should not fail");

        let (sme_prover_aux, sme_verifier_aux) =
            crate::sme::precompute::precompute_with_lagrange_polys(
                srs,
                &domain_precompute.lagrange_polynomials,
                &domain_precompute.zh_poly,
            );

        (
            DrawProverKey {
                cm_li_g1: build_draw_lagrange_commitments_g1::<E>(
                    bip_prover_key.cm_L1,
                    &sme_verifier_aux.cm_Li,
                ),
                bip_prover_key,
                sme_prover_aux,
            },
            DrawVerifierKey {
                bip_verifier_key,
                sme_verifier_aux,
            },
        )
    }

    pub fn precompute_with_tau(
        N: usize,
        srs: &PowersOfTau<E>,
        tau: &E::ScalarField,
        sk: &Vec<E::ScalarField>,
    ) -> (DrawProverKey<E>, DrawVerifierKey<E>) {
        let domain_precompute = DomainPrecompute::<E>::new(N);
        Self::precompute_with_tau_and_domain(srs, tau, sk, &domain_precompute)
    }

    pub fn precompute_with_tau_and_domain(
        srs: &PowersOfTau<E>,
        tau: &E::ScalarField,
        sk: &Vec<E::ScalarField>,
        domain_precompute: &DomainPrecompute<E>,
    ) -> (DrawProverKey<E>, DrawVerifierKey<E>) {
        let (bip_prover_key, bip_verifier_key) =
            BIP::<E>::precompute_with_tau(srs, tau, sk, &domain_precompute.lagrange_polynomials)
                .expect("BIP precompute should not fail");

        let (sme_prover_aux, sme_verifier_aux) =
            crate::sme::precompute::precompute_with_tau_from_lagrange_polys(
                srs,
                tau,
                &domain_precompute.lagrange_polynomials,
                &domain_precompute.zh_poly,
            );

        (
            DrawProverKey {
                cm_li_g1: build_draw_lagrange_commitments_g1::<E>(
                    bip_prover_key.cm_L1,
                    &sme_verifier_aux.cm_Li,
                ),
                bip_prover_key,
                sme_prover_aux,
            },
            DrawVerifierKey {
                bip_verifier_key,
                sme_verifier_aux,
            },
        )
    }
}

fn build_draw_lagrange_commitments_g1<E: Pairing>(
    cm_l1: E::G1Affine,
    cm_li_tail: &[E::G1Affine],
) -> Vec<E::G1Affine> {
    let mut commitments = Vec::with_capacity(cm_li_tail.len() + 1);
    commitments.push(cm_l1);
    commitments.extend_from_slice(cm_li_tail);
    commitments
}
