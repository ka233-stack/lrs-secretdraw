//! LLRing-DL: Logarithmic Linkable Ring Signature based on Discrete Logarithms
//! Based on the Java implementation

use crate::ring_signature::{SegregatedBulletproofs, SegregatedBulletproofsProof};
use crate::tag::TagDL;
use crate::utils::{HashUtils, IntUtils};
use ark_ec::{pairing::Pairing, CurveGroup, VariableBaseMSM};
use ark_ff::{Field, One, UniformRand, Zero};
use ark_std::rand::RngCore;
use ark_std::vec::Vec;

/// LLRing-DL: Logarithmic Linkable Ring Signature
pub struct LLRingDL<E: Pairing> {
    /// Ring size
    pub r_size: usize,
    /// Public keys
    pub pks: Vec<E::G1Affine>,
    /// Generator Gs
    pub gs: Vec<E::G1Affine>,
    /// Generator Rs
    pub rs: Vec<E::G1Affine>,
    /// Generator Hs
    pub hs: Vec<E::G1Affine>,
    /// Secret keys (for signing, not stored in production)
    pub sks: Vec<E::ScalarField>,
    /// Generator Q
    pub q: E::G1Affine,
    /// Generator F
    pub f: E::G1Affine,
    /// Generator K
    pub k: E::G1Affine,
    /// Generator R
    pub r: E::G1Affine,
    /// Generator P (for TagDL)
    pub p: E::G1Affine,
    /// TagDL instance
    pub tag: TagDL<E>,
    /// Prefix for tag
    pub prefix: String,
}

impl<E: Pairing> LLRingDL<E> {
    /// Create a new LLRing-DL instance with given size
    pub fn new<R: RngCore>(size: usize, rng: &mut R) -> Self {
        // Generate generators
        let p = E::G1::rand(rng).into_affine();
        let q = E::G1::rand(rng).into_affine();
        let f = E::G1::rand(rng).into_affine();
        let k = E::G1::rand(rng).into_affine();
        let r = E::G1::rand(rng).into_affine();

        // Initialize TagDL
        let tag = TagDL::new(p, q);

        // Generate secret keys and public keys
        let mut sks = Vec::new();
        let mut pks = Vec::new();
        for _ in 0..size {
            let sk = E::ScalarField::rand(rng);
            let p_proj: E::G1 = p.into();
            let pk_proj: E::G1 = p_proj * sk;
            sks.push(sk);
            pks.push(pk_proj.into_affine());
        }

        // Compute Rs, Hs, Gs
        let mut rs = Vec::new();
        let mut hs = Vec::new();
        let mut gs = Vec::new();

        for i in 0..size {
            // R_i = R * hash(pk_i)
            let hash_pk = HashUtils::hash_g1_points::<E>(&[pks[i]]);
            let r_proj: E::G1 = r.into();
            let r_i_proj: E::G1 = r_proj * hash_pk;
            rs.push(r_i_proj.into_affine());

            // H_i = R_i + pk_i
            let pk_i_proj: E::G1 = pks[i].into();
            let h_i_proj: E::G1 = r_i_proj + pk_i_proj;
            hs.push(h_i_proj.into_affine());

            // G_i = H_i
            gs.push(h_i_proj.into_affine());
        }

        Self {
            r_size: size,
            pks,
            gs,
            rs,
            hs,
            sks,
            q,
            f,
            k,
            r,
            p,
            tag,
            prefix: "f".to_string(),
        }
    }

    /// Sign a message with the secret key at the given index
    pub fn sign<R: RngCore>(&self, m: &str, index: usize, rng: &mut R) -> Signature<E> {
        assert!(index < self.r_size, "Index out of bounds");

        // Initialize cs and c_ps
        let mut cs = vec![E::ScalarField::zero(); self.r_size];
        let mut c_ps = vec![E::ScalarField::zero(); self.r_size];
        cs[index] = E::ScalarField::one();
        for i in 0..self.r_size {
            c_ps[i] = cs[i] - E::ScalarField::one();
        }

        // Generate randomness
        let r_cm = E::ScalarField::rand(rng);
        let r_a_hat = E::ScalarField::rand(rng);

        // cm = pk[index] + Q * r_cm
        let pk_proj: E::G1 = self.pks[index].into();
        let q_proj: E::G1 = self.q.into();
        let cm_proj: E::G1 = pk_proj + (q_proj * r_cm);
        let cm = cm_proj.into_affine();

        // A_hat = Q * r_a_hat + R[index]
        let r_index_proj: E::G1 = self.rs[index].into();
        let a_hat_proj: E::G1 = (q_proj * r_a_hat) + r_index_proj;
        let a_hat = a_hat_proj.into_affine();

        // Generate tag proof
        let tag_pi = self.tag.tag_gen(&self.prefix, self.sks[index], r_cm, rng);

        // Generate random s_1s and s_2s
        let mut s_1s = Vec::new();
        let mut s_2s = Vec::new();
        for _ in 0..self.r_size {
            s_1s.push(E::ScalarField::rand(rng));
            s_2s.push(E::ScalarField::rand(rng));
        }

        // r_A = r_cm + r_a_hat
        let r_a = r_cm + r_a_hat;
        let r_b = E::ScalarField::rand(rng);

        // A = Q * r_A + sum(Gs[i] * cs[i])
        let gs_sum_proj: E::G1 = VariableBaseMSM::msm(&self.gs, &cs).unwrap();
        let a_proj: E::G1 = (q_proj * r_a) + gs_sum_proj;
        let a = a_proj.into_affine();

        // B = Q * r_B + sum(Hs[i] * c_ps[i])
        let hs_sum_proj: E::G1 = VariableBaseMSM::msm(&self.hs, &c_ps).unwrap();
        let b_proj: E::G1 = (q_proj * r_b) + hs_sum_proj;
        let b = b_proj.into_affine();

        // Generate S1 and S2
        let r_s1 = E::ScalarField::rand(rng);
        let r_s2 = E::ScalarField::rand(rng);

        let gs_s1_sum_proj: E::G1 = VariableBaseMSM::msm(&self.gs, &s_1s).unwrap();
        let s1_proj: E::G1 = (q_proj * r_s1) + gs_s1_sum_proj;
        let s1 = s1_proj.into_affine();

        let hs_s2_sum_proj: E::G1 = VariableBaseMSM::msm(&self.hs, &s_2s).unwrap();
        let s2_proj: E::G1 = (q_proj * r_s2) + hs_s2_sum_proj;
        let s2 = s2_proj.into_affine();

        // z = hash(hash(A, B, S1, S2), hash(m))
        let hash_abs = HashUtils::hash_g1_points::<E>(&[a, b, s1, s2]);
        let hash_m = HashUtils::hash_string::<E>(m);
        let z = HashUtils::hash_fields::<E>(&[hash_abs, hash_m]);

        // y = hash(z)
        let y = HashUtils::hash_fields::<E>(&[z]);

        // Compute zs, z2s, ys, ones
        let zs = vec![z; self.r_size];
        let mut z2s = Vec::new();
        let mut ys = Vec::new();
        let _ones = vec![E::ScalarField::one(); self.r_size];

        // Compute y powers more efficiently
        let mut y_power = E::ScalarField::one();
        for i in 0..self.r_size {
            z2s.push(z * z);
            if i == 0 {
                ys.push(y_power);
            } else {
                y_power = y_power * y;
                ys.push(y_power);
            }
        }

        // Compute y_c_z and y_s2
        let mut y_c_z = Vec::new();
        let mut y_s2 = Vec::new();
        for i in 0..self.r_size {
            y_c_z.push(ys[i] * (c_ps[i] + z));
            y_s2.push(ys[i] * s_2s[i]);
        }

        // t_1 = inner_prod(y_c_z, s_1s) + inner_prod(z2s, s_1s) + inner_prod(cs, y_s2) - inner_prod(zs, y_s2)
        let t_1 = IntUtils::inner_prod::<E>(&y_c_z, &s_1s)
            + IntUtils::inner_prod::<E>(&z2s, &s_1s)
            + IntUtils::inner_prod::<E>(&cs, &y_s2)
            - IntUtils::inner_prod::<E>(&zs, &y_s2);

        // t_2 = inner_prod(s_1s, y_s2)
        let t_2 = IntUtils::inner_prod::<E>(&s_1s, &y_s2);

        // Generate tau_1 and tau_2
        let tau_1 = E::ScalarField::rand(rng);
        let tau_2 = E::ScalarField::rand(rng);

        // T_1 = F * t_1 + Q * tau_1
        let f_proj: E::G1 = self.f.into();
        let t_1_proj: E::G1 = (f_proj * t_1) + (q_proj * tau_1);
        let t_1 = t_1_proj.into_affine();

        // T_2 = F * t_2 + Q * tau_2
        let t_2_proj: E::G1 = (f_proj * t_2) + (q_proj * tau_2);
        let t_2 = t_2_proj.into_affine();

        // x = hash(T_1, T_2)
        let x = HashUtils::hash_g1_points::<E>(&[t_1, t_2]);

        // Compute ls and rs
        let mut ls = Vec::new();
        let mut rs = Vec::new();
        for i in 0..self.r_size {
            ls.push(cs[i] - z + (s_1s[i] * x));
            rs.push((ys[i] * (c_ps[i] + z + (s_2s[i] * x))) + z2s[i]);
        }

        // t_hat = inner_prod(ls, rs)
        let t_hat = IntUtils::inner_prod::<E>(&ls, &rs);

        // tau_x = tau_2 * x^2 + tau_1 * x
        let x2 = x * x;
        let tau_x = (tau_2 * x2) + (tau_1 * x);

        // r_W1 = r_A + r_S1 * x
        let r_w1 = r_a + (r_s1 * x);

        // r_W2 = r_B + r_S2 * x
        let r_w2 = r_b + (r_s2 * x);

        // Compute H_ys
        let mut h_ys = Vec::new();
        for i in 0..self.r_size {
            let y_inv = ys[i].inverse().unwrap();
            let h_i_proj: E::G1 = self.hs[i].into();
            h_ys.push((h_i_proj * y_inv).into_affine());
        }

        // Create SegregatedBulletproofs instance
        let bp = SegregatedBulletproofs::new(self.gs.clone(), h_ys.clone(), self.k);

        // Generate bulletproof
        let (w1, w2, bp_pi) = bp.prove(&ls, &rs, rng);

        Signature {
            cm,
            a_hat,
            a,
            b,
            s1,
            s2,
            t_1,
            t_2,
            t_hat,
            tau_x,
            r_w1,
            r_w2,
            w1,
            w2,
            pi: bp_pi,
            tag: tag_pi,
        }
    }

    /// Verify a signature
    pub fn single_multi_verify(&self, m: &str, sig: &Signature<E>) -> bool {
        // z = hash(hash(A, B, S1, S2), hash(m))
        let hash_abs = HashUtils::hash_g1_points::<E>(&[sig.a, sig.b, sig.s1, sig.s2]);
        let hash_m = HashUtils::hash_string::<E>(m);
        let z = HashUtils::hash_fields::<E>(&[hash_abs, hash_m]);

        // y = hash(z)
        let y = HashUtils::hash_fields::<E>(&[z]);

        // x = hash(T_1, T_2)
        let x = HashUtils::hash_g1_points::<E>(&[sig.t_1, sig.t_2]);

        // Verify tag
        if !self.tag.verify(sig.cm, &sig.tag, &self.prefix) {
            return false;
        }

        // Verify A == cm + A_hat
        let cm_proj: E::G1 = sig.cm.into();
        let a_hat_proj: E::G1 = sig.a_hat.into();
        let expected_a_proj: E::G1 = cm_proj + a_hat_proj;
        if expected_a_proj.into_affine() != sig.a {
            return false;
        }

        // Compute zs, z2s, ys, ones, v, mz
        let _zs = vec![z; self.r_size];
        let mut z2s = Vec::new();
        let mut ys = Vec::new();
        let ones = vec![E::ScalarField::one(); self.r_size];
        let mut _v = Vec::new();
        let mut _mz = Vec::new();

        // Compute y powers more efficiently
        let mut y_power = E::ScalarField::one();
        for i in 0..self.r_size {
            z2s.push(z * z);
            if i == 0 {
                ys.push(y_power);
            } else {
                y_power = y_power * y;
                ys.push(y_power);
            }
            _v.push((z * ys[i]) + z2s[i]);
            _mz.push(-z);
        }

        // delta = (z - z^2) * inner_prod(ones, ys) - z^3 * inner_prod(ones, ones) + z^2
        let z3 = z * z * z;
        let inner_ones_ys = IntUtils::inner_prod::<E>(&ones, &ys);
        let inner_ones_ones = IntUtils::inner_prod::<E>(&ones, &ones);
        let delta = ((z - z2s[0]) * inner_ones_ys) - (z3 * inner_ones_ones) + z2s[0];

        // Verify: F * t_hat + Q * tau_x == F * delta + T_1 * x + T_2 * x^2
        let f_proj: E::G1 = self.f.into();
        let q_proj: E::G1 = self.q.into();
        let t_1_proj: E::G1 = sig.t_1.into();
        let t_2_proj: E::G1 = sig.t_2.into();
        let x2 = x * x;

        let ret1_proj: E::G1 = (f_proj * sig.t_hat) + (q_proj * sig.tau_x);
        let ret2_proj: E::G1 = (f_proj * delta) + (t_1_proj * x) + (t_2_proj * x2);

        if ret1_proj.into_affine() != ret2_proj.into_affine() {
            return false;
        }

        // Verify bulletproof
        let mut z1_proj: E::G1 = sig.w1.into();
        let mut z2_proj: E::G1 = sig.w2.into();
        let k_proj: E::G1 = self.k.into();
        z2_proj = z2_proj + (k_proj * sig.t_hat);

        // Compute H_ys
        let mut h_ys = Vec::new();
        for i in 0..self.r_size {
            let y_inv = ys[i].inverse().unwrap();
            let h_i_proj: E::G1 = self.hs[i].into();
            h_ys.push((h_i_proj * y_inv).into_affine());
        }

        // Process bulletproof LRs
        for lr in &sig.pi.lrs {
            let l1: E::G1 = lr[0].into();
            let l2: E::G1 = lr[1].into();
            let r1: E::G1 = lr[2].into();
            let r2: E::G1 = lr[3].into();

            let c = HashUtils::hash_g1_points::<E>(lr);
            let c2 = c * c;
            let cinv = c.inverse().unwrap();
            let cinv2 = cinv * cinv;

            z1_proj = (l1 * c2) + z1_proj + (r1 * cinv2);
            z2_proj = (l2 * c2) + z2_proj + (r2 * cinv2);
        }

        // Compute es1_1, es2_1, es1_2, es2_2
        let mut es1_1 = Vec::new();
        let mut es2_1 = Vec::new();
        let mut es1_2 = Vec::new();
        let mut es2_2 = Vec::new();

        for i in 0..self.r_size {
            let mut sum1 = E::ScalarField::one();
            let mut sum2 = E::ScalarField::one();

            for j in 0..sig.pi.lrs.len() {
                let lr = &sig.pi.lrs[sig.pi.lrs.len() - j - 1];
                let c = HashUtils::hash_g1_points::<E>(lr);
                let cinv = c.inverse().unwrap();
                let bit = ((i >> j) & 1) == 1;
                // check_bit(i, j, cinv): if bit==1 return cinv^(-1)=c, else return cinv
                sum1 = sum1 * if bit { c } else { cinv };
                // check_bit(i, j, c): if bit==1 return c^(-1)=cinv, else return c
                sum2 = sum2 * if bit { cinv } else { c };
            }

            es1_1.push(sum1 * sig.pi.a);
            es2_1.push(sum2 * sig.pi.b * ys[i].inverse().unwrap());
            es1_2.push(-z);
            es2_2.push((z2s[i] * ys[i].inverse().unwrap()) + z);
        }

        // es1_1 = es1_1 + es1_2
        let es1_1 = IntUtils::vec_add::<E>(&es1_1, &es1_2);
        // es2_1 = es2_1 + es2_2
        let es2_1 = IntUtils::vec_add::<E>(&es2_1, &es2_2);
        // es = es1_1 + es2_1
        let es = IntUtils::vec_add::<E>(&es1_1, &es2_1);

        // ret3 = sum(Gs[i] * es[i]) + K * (pi.a * pi.b)
        let gs_es_sum_proj: E::G1 = VariableBaseMSM::msm(&self.gs, &es).unwrap();
        let ret3_proj: E::G1 = gs_es_sum_proj + (k_proj * (sig.pi.a * sig.pi.b));
        let a_proj: E::G1 = sig.a.into();
        let s1_proj: E::G1 = sig.s1.into();
        let b_proj: E::G1 = sig.b.into();
        let s2_proj: E::G1 = sig.s2.into();
        let ret5_proj: E::G1 = ret3_proj + a_proj + (s1_proj * x) + b_proj + (s2_proj * x);

        // expected = W1 + Q * r_W1 + W2 + Q * r_W2 + Z1 + Z2
        let w1_proj: E::G1 = sig.w1.into();
        let w2_proj: E::G1 = sig.w2.into();
        let expected_proj: E::G1 =
            w1_proj + (q_proj * sig.r_w1) + w2_proj + (q_proj * sig.r_w2) + z1_proj + z2_proj;

        ret5_proj.into_affine() == expected_proj.into_affine()
    }
}

/// Signature structure for LLRing-DL
pub struct Signature<E: Pairing> {
    pub cm: E::G1Affine,
    pub a_hat: E::G1Affine,
    pub a: E::G1Affine,
    pub b: E::G1Affine,
    pub s1: E::G1Affine,
    pub s2: E::G1Affine,
    pub t_1: E::G1Affine,
    pub t_2: E::G1Affine,
    pub t_hat: E::ScalarField,
    pub tau_x: E::ScalarField,
    pub r_w1: E::ScalarField,
    pub r_w2: E::ScalarField,
    pub w1: E::G1Affine,
    pub w2: E::G1Affine,
    pub pi: SegregatedBulletproofsProof<E>,
    pub tag: crate::tag::tag_dl::TagDLProof<E>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Bn254;
    use ark_std::rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn test_llring_dl() {
        let mut rng = StdRng::seed_from_u64(42);
        let ring = LLRingDL::<Bn254>::new(16, &mut rng);
        let sig = ring.sign("123", 1, &mut rng);
        assert!(
            ring.single_multi_verify("123", &sig),
            "LLRing-DL verification failed!"
        );
    }
}
