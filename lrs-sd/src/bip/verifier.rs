use crate::bip::precompute::BIPVerifyKey;
pub(crate) use crate::bip::{BIPProof, BIP};
use crate::kzg::PowersOfTau;
use crate::Error;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::Field;

#[allow(non_snake_case)]
impl<E: Pairing> BIP<E> {
    pub fn verify(
        srs: &PowersOfTau<E>,
        N: usize,
        ipa_vk: &BIPVerifyKey<E>,
        cm_eta_L1: &E::G1Affine,
        cm_f: &E::G2Affine,
        s: &E::G1Affine,
        ipa_proof: &BIPProof<E>,
    ) -> Result<bool, Error> {
        let check1_left = E::pairing(ipa_proof.cm_R, srs.powers_of_h[2]);
        let check1_right = E::pairing(ipa_proof.cm_R_hat, srs.powers_of_h[0]);

        if check1_left != check1_right {
            println!("BIP verification failed at check1: degree constraint check");
            return Ok(false);
        }

        let left = E::pairing(*cm_eta_L1 + ipa_vk.cm_sk0, *cm_f);

        let N_inv = E::ScalarField::from(N as u128).inverse().unwrap();
        let s_times_N_inv = (*s * N_inv).into_affine();

        let right = E::multi_pairing(
            &[s_times_N_inv, ipa_proof.cm_Q, ipa_proof.cm_R],
            &[srs.powers_of_h[0], ipa_vk.cm_ZH_2, srs.powers_of_h[1]],
        );

        if left != right {
            println!("BIP verification failed at check2: main pairing check");
            return Ok(false);
        }

        Ok(true)
    }
}
