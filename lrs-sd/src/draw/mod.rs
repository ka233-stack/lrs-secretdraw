pub mod precompute;
pub mod prover;
mod tests;
mod utils;
pub mod verifier;

use crate::bip::precompute::{BIPProveKey, BIPVerifyKey};
use crate::bip::BIPProof;
use crate::rng::FiatShamirRng;
use crate::sigma::SigmaProof;
use crate::sme::{SMEProof, SMEProverAux, SMEVerifierAux};
use ark_ec::pairing::Pairing;
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use std::marker::PhantomData;

pub struct DrawArgument<E: Pairing, FS: FiatShamirRng> {
    _marker: PhantomData<(E, FS)>,
}

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct DrawProof<E: Pairing> {
    pub cm_r: E::G1Affine,
    pub cm_t: E::G1Affine,
    pub cm_alpha: E::G1Affine,
    pub cm_alpha_r: E::G1Affine,
    pub s: E::G1Affine,
    pub cm_f: E::G2Affine,
    pub cm_eta_L1: E::G1Affine,
    pub pi_bip: BIPProof<E>,
    pub pi_sme: SMEProof<E>,
    pub pi_sigma: SigmaProof<E>,
}

#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct DrawProverKey<E: Pairing> {
    pub bip_prover_key: BIPProveKey<E>,
    pub sme_prover_aux: SMEProverAux<E>,
    pub cm_li_g1: Vec<E::G1Affine>,
}

#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct DrawVerifierKey<E: Pairing> {
    pub bip_verifier_key: BIPVerifyKey<E>,
    pub sme_verifier_aux: SMEVerifierAux<E>,
}
