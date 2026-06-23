pub mod precompute;
pub mod prover;
#[cfg(test)]
mod tests;
pub mod verifier;

pub use precompute::{precompute, precompute_with_tau, SMEProverAux, SMEVerifierAux};

use ark_ec::pairing::Pairing;
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct SMEProof<E: Pairing> {
    // Based on the updated SME flow: 6 G1 + 5 F.
    pub cm_tilde_Z: E::G1Affine, // [\tilde{Z}(\tau)]_1
    pub cm_q: E::G1Affine,       // [Q(\tau)]_1

    pub v_t: E::ScalarField,  // \tilde{t}(\zeta)
    pub v_f: E::ScalarField,  // f(\zeta)
    pub v_Z: E::ScalarField,  // \tilde{Z}(\zeta)
    pub v_Zp: E::ScalarField, // \tilde{Z}(\omega \zeta)
    pub v_q: E::ScalarField,  // Q(\zeta)

    pub pi_qt: E::G1Affine, // [q_t(\tau)]_1
    pub pi_qf: E::G1Affine, // [q_f(\tau)]_1
    pub pi_Zp: E::G1Affine, // [q_{Z'}(\tau)]_1
    pub pi_P: E::G1Affine,  // [q_P(\tau)]_1
}

// Fiat-Shamir transcript items
#[allow(non_snake_case)]
#[derive(CanonicalSerialize, Clone, Debug)]
pub struct FSInit1<E: Pairing> {
    pub cm_t: E::G1Affine,  // [\tilde{t}(\tau)]_1
    pub cm_t1: E::G1Affine, // [\tilde{t}_1]_1
    pub cm_f: E::G2Affine,  // [f(\tau)]_2
}

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, Clone, Debug)]
pub struct FSAbsorbZ<E: Pairing> {
    pub cm_tilde_Z: E::G1Affine,
}

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, Clone, Debug)]
pub struct FSAbsorbQ<E: Pairing> {
    pub cm_q: E::G1Affine,
}

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, Clone, Debug)]
pub struct FSAbsorbVals<E: Pairing> {
    pub v_t: E::ScalarField,
    pub v_f: E::ScalarField,
    pub v_Z: E::ScalarField,
    pub v_q: E::ScalarField,
}
