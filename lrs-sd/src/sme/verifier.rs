use crate::kzg::PowersOfTau;
use crate::rng::FiatShamirRng;
use crate::utils::{first_lagrange_eval_on_radix2_domain, radix2_vanishing_eval};
use ark_ec::pairing::Pairing;
use ark_ec::{CurveGroup, VariableBaseMSM};
use ark_ff::{One, PrimeField, Zero};
use ark_std::UniformRand;

use super::{FSAbsorbQ, FSAbsorbVals, FSAbsorbZ, FSInit1, SMEProof, SMEVerifierAux};

#[allow(non_snake_case)]
pub struct SMEVerifier<E: Pairing, FS: FiatShamirRng> {
    _e: core::marker::PhantomData<E>,
    _fs: core::marker::PhantomData<FS>,
}

#[allow(non_snake_case)]
impl<E: Pairing, FS: FiatShamirRng> SMEVerifier<E, FS> {
    pub fn verify_sme(
        srs: &PowersOfTau<E>,
        N: usize,
        aux_V: &SMEVerifierAux<E>,
        cm_t: &E::G1Affine,
        cm_t1: &E::G1Affine,
        cm_f: &E::G2Affine,
        t: &Vec<E::ScalarField>,
        proof: &SMEProof<E>,
    ) -> bool {
        let mut bases = Vec::new();
        let mut scalars = Vec::new();
        for i in 1..N {
            if !t[i].is_zero() {
                bases.push(aux_V.cm_Li[i - 1]);
                scalars.push(t[i]);
            }
        }

        let cm_t_dot = if bases.is_empty() {
            E::G1::zero().into_affine()
        } else {
            let scalars_bigint: Vec<<E::ScalarField as PrimeField>::BigInt> =
                scalars.iter().map(|s| s.into_bigint()).collect();
            <E::G1 as VariableBaseMSM>::msm_bigint(bases.as_slice(), scalars_bigint.as_slice())
                .into_affine()
        };

        let init = FSInit1::<E> {
            cm_t: *cm_t,
            cm_t1: *cm_t1,
            cm_f: *cm_f,
        };
        let mut fs = FS::initialize(&init);
        let beta = E::ScalarField::rand(&mut fs);

        let fs_z = FSAbsorbZ::<E> {
            cm_tilde_Z: proof.cm_tilde_Z,
        };
        fs.absorb(&fs_z);
        let gamma = E::ScalarField::rand(&mut fs);

        let fs_q = FSAbsorbQ::<E> { cm_q: proof.cm_q };
        fs.absorb(&fs_q);
        let zeta = E::ScalarField::rand(&mut fs);

        let fs_vals = FSAbsorbVals::<E> {
            v_t: proof.v_t,
            v_f: proof.v_f,
            v_Z: proof.v_Z,
            v_q: proof.v_q,
        };
        fs.absorb(&fs_vals);
        let mu = E::ScalarField::rand(&mut fs);

        let v_L = first_lagrange_eval_on_radix2_domain(N, &zeta);
        let v_ZH = radix2_vanishing_eval(N, &zeta);
        let left = proof.v_Zp * (proof.v_f + beta) - proof.v_Z * (proof.v_t + beta)
            + gamma * v_L * (proof.v_Z - E::ScalarField::one());
        let right = proof.v_q * v_ZH;
        if left != right {
            eprintln!("Constraint failed: left={:?}, right={:?}", left, right);
            return false;
        }

        let mu_sq = mu * mu;
        let mu_cu = mu_sq * mu;
        let v_P = proof.v_t + mu * proof.v_f + mu_sq * proof.v_Z + mu_cu * proof.v_q;

        let lhs_qt = E::pairing(*cm_t - cm_t_dot, srs.powers_of_h[0]);
        let rhs_qt = E::multi_pairing(&[proof.pi_qt, *cm_t1], &[aux_V.cm_ZH_2, aux_V.cm_L1_2]);
        if lhs_qt != rhs_qt {
            eprintln!("KZG qt verification failed");
            return false;
        }

        let lhs_qf = E::pairing(srs.powers_of_g[0], *cm_f);
        let rhs_qf = E::multi_pairing(
            &[proof.pi_qf, *cm_t1],
            &[aux_V.cm_tau_minus_1, srs.powers_of_h[0]],
        );
        if lhs_qf != rhs_qf {
            eprintln!("KZG qf verification failed");
            return false;
        }

        let aggregated_commit =
            *cm_t + (proof.cm_tilde_Z * mu_sq).into() + (proof.cm_q * mu_cu).into()
                - (srs.powers_of_g[0] * v_P).into();
        let lhs_P = E::multi_pairing(
            &[
                aggregated_commit.into_affine(),
                (srs.powers_of_g[0] * mu).into_affine(),
            ],
            &[srs.powers_of_h[0], *cm_f],
        );
        let rhs_P = E::pairing(
            proof.pi_P,
            (srs.powers_of_h[1] + (srs.powers_of_h[0] * (-zeta))).into_affine(),
        );
        if lhs_P != rhs_P {
            eprintln!("KZG P verification failed");
            return false;
        }

        let wz = zeta * aux_V.domain_gen;
        let lhs_Zp = E::pairing(
            proof.cm_tilde_Z - (srs.powers_of_g[0] * proof.v_Zp).into_affine(),
            srs.powers_of_h[0],
        );
        let rhs_Zp = E::pairing(
            proof.pi_Zp,
            (srs.powers_of_h[1] + (srs.powers_of_h[0] * (-wz))).into_affine(),
        );
        if lhs_Zp != rhs_Zp {
            eprintln!("KZG Zp verification failed");
            return false;
        }

        true
    }
}
