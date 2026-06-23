use crate::bip::precompute::BIPProveKey;
use crate::bip::{BIPProof, BIP};
use ark_ec::{pairing::Pairing, CurveGroup, VariableBaseMSM};
use ark_ff::{PrimeField, Zero};

#[allow(non_snake_case)]
impl<E: Pairing> BIP<E> {
    pub fn prove_bip(
        aux_p: &BIPProveKey<E>,
        cm_eta_L1: &E::G1Affine,
        eta: &E::ScalarField,
        f_vec: &Vec<E::ScalarField>,
        rho1: &E::ScalarField,
        rho2: &E::ScalarField,
    ) -> BIPProof<E> {
        let N = aux_p.n;
        assert_eq!(f_vec.len(), N, "f_vec length should be N");

        let mut bases_Q = Vec::with_capacity(6 + 2 * (N - 1));
        let mut scalars_Q = Vec::with_capacity(6 + 2 * (N - 1));

        bases_Q.push(*cm_eta_L1);
        scalars_Q.push(*rho1);
        bases_Q.push(aux_p.cm_sk0);
        scalars_Q.push(*rho1);

        bases_Q.push(aux_p.cm_tau_L1);
        scalars_Q.push(*eta * rho2);
        bases_Q.push(aux_p.cm_tau_sk0);
        scalars_Q.push(*rho2);

        bases_Q.push(aux_p.d3);
        scalars_Q.push(*eta * f_vec[0]);
        bases_Q.push(aux_p.d4);
        scalars_Q.push(f_vec[0]);

        for i in 1..N {
            if f_vec[i].is_zero() {
                continue;
            }
            bases_Q.push(aux_p.c3[i - 1]);
            scalars_Q.push(f_vec[i]);
            bases_Q.push(aux_p.c4[i - 1]);
            scalars_Q.push(*eta * f_vec[i]);
        }

        let scalars_Q_bigint: Vec<<E::ScalarField as PrimeField>::BigInt> =
            scalars_Q.iter().map(|s| s.into_bigint()).collect();
        let cm_Q =
            <E::G1 as VariableBaseMSM>::msm_bigint(bases_Q.as_slice(), scalars_Q_bigint.as_slice());

        // R and R_hat share the same scalar vector, so convert scalars to bigint once.
        let mut bases_R = Vec::with_capacity(N);
        let mut bases_R_hat = Vec::with_capacity(N);
        let mut scalars_R = Vec::with_capacity(N);

        bases_R.push(aux_p.d1);
        bases_R_hat.push(aux_p.d2);
        scalars_R.push(*eta * f_vec[0]);

        for i in 1..N {
            if f_vec[i].is_zero() {
                continue;
            }
            bases_R.push(aux_p.c1[i - 1]);
            bases_R_hat.push(aux_p.c2[i - 1]);
            scalars_R.push(f_vec[i]);
        }

        let scalars_R_bigint: Vec<<E::ScalarField as PrimeField>::BigInt> =
            scalars_R.iter().map(|s| s.into_bigint()).collect();
        let cm_R =
            <E::G1 as VariableBaseMSM>::msm_bigint(bases_R.as_slice(), scalars_R_bigint.as_slice());
        let cm_R_hat = <E::G1 as VariableBaseMSM>::msm_bigint(
            bases_R_hat.as_slice(),
            scalars_R_bigint.as_slice(),
        );

        BIPProof {
            cm_R_hat: cm_R_hat.into_affine(),
            cm_Q: cm_Q.into_affine(),
            cm_R: cm_R.into_affine(),
        }
    }
}
