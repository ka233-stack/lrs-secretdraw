pub mod prover;
#[allow(dead_code)]
pub(crate) mod verifier;

#[cfg(test)]
mod tests;

use ark_ec::pairing::Pairing;
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct SigmaProof<E: Pairing> {
    pub cm_alpha_tilde: E::G1Affine,
    pub cm_r_tilde: E::G1Affine,
    pub cm_alpha_r_tilde: E::G1Affine,
    pub cm_eta_L1_tilde: E::G1Affine,
    pub v_tilde: E::G1Affine,
    pub z_alpha: E::ScalarField,
    pub z_r: E::ScalarField,
    pub z_eta: E::ScalarField,
}
