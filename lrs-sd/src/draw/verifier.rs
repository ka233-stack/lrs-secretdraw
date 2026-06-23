use crate::draw::utils::hash_to_field_from_sk_commitment;
use crate::draw::*;
use crate::kzg::PowersOfTau;
use crate::rng::FiatShamirRng;
use crate::sme::{FSAbsorbQ, FSAbsorbVals, FSAbsorbZ, FSInit1};
use crate::utils::{first_lagrange_eval_on_radix2_domain, radix2_vanishing_eval};
use ark_ec::pairing::{Pairing, PairingOutput};
use ark_ec::{AffineRepr, CurveGroup, PrimeGroup};
use ark_ff::{Field, One, Zero};
use ark_std::{rand::RngCore, UniformRand};

#[allow(non_snake_case)]
impl<E: Pairing, FS: FiatShamirRng> DrawArgument<E, FS> {
    pub fn verify<R: RngCore>(
        rng: &mut R,
        srs: &PowersOfTau<E>,
        verifier_key: &DrawVerifierKey<E>,
        N: usize,
        proof: &DrawProof<E>,
        dpk: &E::G1Affine,
    ) -> Result<bool, crate::error::Error> {
        let (t_prime, v) =
            reconstruct_t_value_and_v::<E>(&verifier_key.bip_verifier_key.cm_sk0, proof, dpk);
        let cm_t_dot = commit_t_value::<E>(&verifier_key.sme_verifier_aux.cm_Li, t_prime);

        let init = FSInit1::<E> {
            cm_t: proof.cm_t,
            cm_t1: proof.cm_alpha,
            cm_f: proof.cm_f,
        };
        let mut fs = FS::initialize(&init);
        let beta = E::ScalarField::rand(&mut fs);

        let fs_z = FSAbsorbZ::<E> {
            cm_tilde_Z: proof.pi_sme.cm_tilde_Z,
        };
        fs.absorb(&fs_z);
        let gamma = E::ScalarField::rand(&mut fs);

        let fs_q = FSAbsorbQ::<E> {
            cm_q: proof.pi_sme.cm_q,
        };
        fs.absorb(&fs_q);
        let zeta = E::ScalarField::rand(&mut fs);

        let fs_vals = FSAbsorbVals::<E> {
            v_t: proof.pi_sme.v_t,
            v_f: proof.pi_sme.v_f,
            v_Z: proof.pi_sme.v_Z,
            v_q: proof.pi_sme.v_q,
        };
        fs.absorb(&fs_vals);
        let alpha_fs = E::ScalarField::rand(&mut fs);

        let v_L = first_lagrange_eval_on_radix2_domain(N, &zeta);
        let v_ZH = radix2_vanishing_eval(N, &zeta);
        let perm_left = proof.pi_sme.v_Zp * (proof.pi_sme.v_f + beta)
            - proof.pi_sme.v_Z * (proof.pi_sme.v_t + beta)
            + gamma * v_L * (proof.pi_sme.v_Z - E::ScalarField::one());
        let perm_right = proof.pi_sme.v_q * v_ZH;
        if perm_left != perm_right {
            return Ok(false);
        }

        let cm_L1 = verifier_key.bip_verifier_key.cm_L1;
        let sigma_e = compute_sigma_challenge::<E>(
            &proof.s,
            &v,
            &proof.cm_alpha,
            &proof.cm_r,
            &proof.cm_alpha_r,
            &cm_L1,
            &proof.cm_eta_L1,
            &proof.pi_sigma,
        );

        let generator = E::G1::generator();
        let cm_r_proj = proof.cm_r.into_group();
        let cm_alpha_proj = proof.cm_alpha.into_group();
        let cm_alpha_r_proj = proof.cm_alpha_r.into_group();
        let cm_L1_proj = cm_L1.into_group();
        let cm_eta_L1_proj = proof.cm_eta_L1.into_group();
        let s_proj = proof.s.into_group();
        let v_proj = v.into_group();

        let sigma_coeffs: Vec<E::ScalarField> =
            (0..5).map(|_| sample_nonzero_scalar::<E, _>(rng)).collect();

        let sigma_eq1 = generator * proof.pi_sigma.z_r
            - proof.pi_sigma.cm_r_tilde.into_group()
            - cm_r_proj * sigma_e;
        let sigma_eq2 = generator * proof.pi_sigma.z_alpha
            - proof.pi_sigma.cm_alpha_tilde.into_group()
            - cm_alpha_proj * sigma_e;
        let sigma_eq3 = cm_r_proj * proof.pi_sigma.z_alpha
            - proof.pi_sigma.cm_alpha_r_tilde.into_group()
            - cm_alpha_r_proj * sigma_e;
        let sigma_eq4 = cm_L1_proj * proof.pi_sigma.z_eta
            - proof.pi_sigma.cm_eta_L1_tilde.into_group()
            - cm_eta_L1_proj * sigma_e;
        let sigma_eq5 = s_proj * proof.pi_sigma.z_r
            - proof.pi_sigma.v_tilde.into_group()
            - v_proj * sigma_e
            - cm_alpha_r_proj * proof.pi_sigma.z_eta;

        let sigma_acc = sigma_eq1 * sigma_coeffs[0]
            + sigma_eq2 * sigma_coeffs[1]
            + sigma_eq3 * sigma_coeffs[2]
            + sigma_eq4 * sigma_coeffs[3]
            + sigma_eq5 * sigma_coeffs[4];
        if !sigma_acc.is_zero() {
            return Ok(false);
        }

        let pair_coeffs: Vec<E::ScalarField> =
            (0..6).map(|_| sample_nonzero_scalar::<E, _>(rng)).collect();

        let g1_gen = srs.powers_of_g[0].into_group();
        let one_h = srs.powers_of_h[0];
        let tau_h = srs.powers_of_h[1];
        let tau_sq_h = srs.powers_of_h[2];
        let zh_h = verifier_key.sme_verifier_aux.cm_ZH_2;
        let l1_h = verifier_key.sme_verifier_aux.cm_L1_2;

        let N_inv = E::ScalarField::from(N as u128).inverse().unwrap();
        let s_times_N_inv = proof.s.into_group() * N_inv;

        let alpha_sq = alpha_fs * alpha_fs;
        let alpha_cu = alpha_sq * alpha_fs;
        let v_P = proof.pi_sme.v_t
            + alpha_fs * proof.pi_sme.v_f
            + alpha_sq * proof.pi_sme.v_Z
            + alpha_cu * proof.pi_sme.v_q;
        let aggregated_commit = proof.cm_t.into_group()
            + proof.pi_sme.cm_tilde_Z.into_group() * alpha_sq
            + proof.pi_sme.cm_q.into_group() * alpha_cu
            - g1_gen * v_P;

        let wz = zeta * verifier_key.sme_verifier_aux.domain_gen;

        let mut bucket_one = E::G1::zero();
        let mut bucket_tau = E::G1::zero();
        let mut bucket_tau_sq = E::G1::zero();
        let mut bucket_zh = E::G1::zero();
        let mut bucket_l1 = E::G1::zero();
        let mut bucket_f = E::G1::zero();

        let c0 = pair_coeffs[0];
        bucket_tau_sq += proof.pi_bip.cm_R.into_group() * c0;
        bucket_one -= proof.pi_bip.cm_R_hat.into_group() * c0;

        let c1 = pair_coeffs[1];
        bucket_f +=
            (proof.cm_eta_L1.into_group() + verifier_key.bip_verifier_key.cm_sk0.into_group()) * c1;
        bucket_one -= s_times_N_inv * c1;
        bucket_zh -= proof.pi_bip.cm_Q.into_group() * c1;
        bucket_tau -= proof.pi_bip.cm_R.into_group() * c1;

        let c2 = pair_coeffs[2];
        bucket_one += (proof.cm_t.into_group() - cm_t_dot.into_group()) * c2;
        bucket_zh -= proof.pi_sme.pi_qt.into_group() * c2;
        bucket_l1 -= proof.cm_alpha.into_group() * c2;

        let c3 = pair_coeffs[3];
        bucket_one += (proof.pi_sme.pi_qf.into_group() - proof.cm_alpha.into_group()) * c3;
        bucket_f += g1_gen * c3;
        bucket_tau -= proof.pi_sme.pi_qf.into_group() * c3;

        let c4 = pair_coeffs[4];
        bucket_one += (aggregated_commit + proof.pi_sme.pi_P.into_group() * zeta) * c4;
        bucket_f += (g1_gen * alpha_fs) * c4;
        bucket_tau -= proof.pi_sme.pi_P.into_group() * c4;

        let c5 = pair_coeffs[5];
        bucket_one += (proof.pi_sme.cm_tilde_Z.into_group() - g1_gen * proof.pi_sme.v_Zp
            + proof.pi_sme.pi_Zp.into_group() * wz)
            * c5;
        bucket_tau -= proof.pi_sme.pi_Zp.into_group() * c5;

        let batched_g1 = vec![
            bucket_one.into_affine(),
            bucket_tau.into_affine(),
            bucket_tau_sq.into_affine(),
            bucket_zh.into_affine(),
            bucket_l1.into_affine(),
            bucket_f.into_affine(),
        ];
        let batched_g2 = vec![one_h, tau_h, tau_sq_h, zh_h, l1_h, proof.cm_f];

        let final_res = E::multi_pairing(&batched_g1, &batched_g2);
        Ok(final_res == PairingOutput::<E>::default())
    }
}

fn reconstruct_t_value_and_v<E: Pairing>(
    cm_sk0: &E::G1Affine,
    proof: &DrawProof<E>,
    dpk: &E::G1Affine,
) -> (E::ScalarField, E::G1Affine) {
    let t = hash_to_field_from_sk_commitment::<E>(cm_sk0, dpk, &proof.cm_r, &proof.cm_eta_L1);
    let v = (*dpk * t).into_affine();
    (t, v)
}

fn commit_t_value<E: Pairing>(
    lagrange_bases: &[E::G1Affine],
    t_value: E::ScalarField,
) -> E::G1Affine {
    assert!(
        !lagrange_bases.is_empty(),
        "t-value commitment requires one Lagrange basis"
    );

    if t_value.is_zero() {
        E::G1::zero().into_affine()
    } else {
        (lagrange_bases[0] * t_value).into_affine()
    }
}

fn sample_nonzero_scalar<E: Pairing, R: RngCore>(rng: &mut R) -> E::ScalarField {
    loop {
        let candidate = E::ScalarField::rand(rng);
        if !candidate.is_zero() {
            return candidate;
        }
    }
}

#[allow(non_snake_case)]
fn compute_sigma_challenge<E: Pairing>(
    s: &E::G1Affine,
    v: &E::G1Affine,
    cm_alpha: &E::G1Affine,
    cm_r: &E::G1Affine,
    cm_alpha_r: &E::G1Affine,
    cm_L1: &E::G1Affine,
    cm_eta_L1: &E::G1Affine,
    proof: &SigmaProof<E>,
) -> E::ScalarField {
    use ark_serialize::CanonicalSerialize;
    use blake2::Blake2s;
    use digest::{consts::U32, Digest};
    use rand::SeedableRng;
    use rand_chacha::ChaChaRng;

    let mut hasher = Blake2s::<U32>::new();
    let mut bytes = Vec::new();

    s.serialize_uncompressed(&mut bytes).unwrap();
    v.serialize_uncompressed(&mut bytes).unwrap();
    cm_alpha.serialize_uncompressed(&mut bytes).unwrap();
    cm_r.serialize_uncompressed(&mut bytes).unwrap();
    cm_alpha_r.serialize_uncompressed(&mut bytes).unwrap();
    cm_L1.serialize_uncompressed(&mut bytes).unwrap();
    cm_eta_L1.serialize_uncompressed(&mut bytes).unwrap();
    proof
        .cm_alpha_tilde
        .serialize_uncompressed(&mut bytes)
        .unwrap();
    proof.cm_r_tilde.serialize_uncompressed(&mut bytes).unwrap();
    proof
        .cm_alpha_r_tilde
        .serialize_uncompressed(&mut bytes)
        .unwrap();
    proof
        .cm_eta_L1_tilde
        .serialize_uncompressed(&mut bytes)
        .unwrap();
    proof.v_tilde.serialize_uncompressed(&mut bytes).unwrap();

    hasher.update(&bytes);
    let hash = hasher.finalize();

    let mut seed = [0u8; 32];
    seed.copy_from_slice(&hash);
    let mut rng = ChaChaRng::from_seed(seed);
    E::ScalarField::rand(&mut rng)
}
