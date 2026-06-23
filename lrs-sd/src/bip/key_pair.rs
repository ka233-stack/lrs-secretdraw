use crate::bip::precompute::RegisterPrecomp;
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, PrimeGroup};
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use ark_std::{rand::RngCore, UniformRand};

#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct SecretKey<E: Pairing> {
    pub sk: E::ScalarField,
}

#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Default, Debug)]
pub struct PublicKey<E: Pairing> {
    pub id: usize,
    // [sk]_1
    pub pk: E::G1Affine,
    pub sk_li_plus_1: E::G1Affine,
    pub sk_tau_li_plus_1: E::G1Affine,
    pub sk_li_plus_1_x: E::G1Affine,
    pub sk_x_li_plus_1_minus0: E::G1Affine,
    pub sk_liplus1_pow_2_minus_li_z: E::G1Affine,
    pub skj_li_ljplus1_z: Vec<E::G1Affine>,
}

impl<E: Pairing> SecretKey<E> {
    pub fn new<R: RngCore>(rng: &mut R) -> Self {
        SecretKey {
            sk: E::ScalarField::rand(rng),
        }
    }

    pub fn get_pk_with_precomp(&self, id: usize, pre: &RegisterPrecomp<E>) -> PublicKey<E> {
        let n = pre.n;
        let pk = (E::G1::generator() * self.sk).into_affine();
        let sk_li_plus_1 = (pre.cm_li_g1[id] * self.sk).into_affine();
        let sk_lip1_minus0_x = (pre.cm_li_x_g1[id] * self.sk).into_affine();
        let sk_x_li_plus_1_minus0 = (pre.cm_tau_li_minus0_g1[id] * self.sk).into_affine();
        let sk_tau_li_plus_1 = (pre.cm_tau_li_g1[id] * self.sk).into_affine();
        let sk_liplus1_pow_2_minus_li_z =
            (pre.cm_li_pow_2_minus_li_z_g1[id] * self.sk).into_affine();
        let mut skj_li_ljplus1_z = vec![E::G1Affine::zero(); n];
        for i in 0..n {
            if i == id {
                continue;
            }
            skj_li_ljplus1_z[i] = (pre.cm_li_lj_z_g1.get(i, id).clone() * self.sk).into_affine();
        }
        PublicKey {
            id,
            pk,
            sk_li_plus_1,
            sk_tau_li_plus_1,
            sk_li_plus_1_x: sk_lip1_minus0_x,
            sk_x_li_plus_1_minus0,
            sk_liplus1_pow_2_minus_li_z,
            skj_li_ljplus1_z,
        }
    }
}
