use ark_ec::pairing::Pairing;
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use std::marker::PhantomData;

pub mod key_pair;
pub mod precompute;
pub mod prover;
pub mod tests;
pub mod verifier;

pub struct BIP<E: Pairing> {
    _marker: PhantomData<E>,
}

#[allow(non_snake_case)]
#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct BIPProof<E: Pairing> {
    pub cm_R_hat: E::G1Affine,
    pub cm_Q: E::G1Affine,
    pub cm_R: E::G1Affine,
}
