//! LLRing-P: Logarithmic Linkable Ring Signature based on Pairings
//! Based on the Java implementation

use crate::ring_signature::{DoryProof, DoryZK};
use crate::tag::TagP;
use crate::utils::HashUtils;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::{Field, One, PrimeField, UniformRand, Zero};
use ark_std::rand::RngCore;
use ark_std::vec::Vec;

/// LLRing-P: Logarithmic Linkable Ring Signature based on Pairings
pub struct LLRingP<E: Pairing> {
    /// Ring size
    pub r_size: usize,
    /// Public keys (G1)
    pub pks: Vec<E::G1Affine>,
    /// Generator Rs (G1)
    pub rs: Vec<E::G1Affine>,
    /// Generator Gs (G1)
    pub gs: Vec<E::G1Affine>,
    /// Generator Hs (G2)
    pub hs: Vec<E::G2Affine>,
    /// Secret keys (for signing, not stored in production)
    pub sks: Vec<E::ScalarField>,
    /// Generator Q_t (GT)
    pub q_t: E::TargetField,
    /// Generator R (G1)
    pub r: E::G1Affine,
    /// Generator P (G1, for TagP)
    pub p: E::G1Affine,
    /// Generator L1 (G1)
    pub l1: E::G1Affine,
    /// Generator L2 (G2)
    pub l2: E::G2Affine,
    /// L1s array (all same as L1)
    pub l1s: Vec<E::G1Affine>,
    /// L2s array (all same as L2)
    pub l2s: Vec<E::G2Affine>,
    /// TagP instance
    pub tag: TagP<E>,
    /// Prefix for tag
    pub prefix: String,
    /// Dory_ZK instance
    pub dory: DoryZK<E>,
    /// Pre-computed values
    pub pre_ll: E::TargetField,
    pub pre_gl: E::TargetField,
    pub pre_lh: E::TargetField,
    pub pre_rl: E::TargetField,
}

impl<E: Pairing> LLRingP<E> {
    /// Create a new LLRing-P instance with given size
    pub fn new<R: RngCore>(size: usize, rng: &mut R) -> Self {
        // Generate generators
        let p = E::G1::rand(rng).into_affine();
        let l1 = E::G1::rand(rng).into_affine();
        let l2 = E::G2::rand(rng).into_affine();
        let r = E::G1::rand(rng).into_affine();

        // Generate Q_t (GT element)
        let g1_temp = E::G1::rand(rng).into_affine();
        let g2_temp = E::G2::rand(rng).into_affine();
        let q_t = E::pairing(g1_temp, g2_temp).0;

        // Initialize TagP
        let tag = TagP::new(p, q_t, l2);

        // Generate secret keys and public keys
        let mut sks = Vec::new();
        let mut pks = Vec::new();
        let mut rs = Vec::new();
        let mut gs = Vec::new();
        let mut hs = Vec::new();
        let mut l1s = Vec::new();
        let mut l2s = Vec::new();

        for i in 0..size {
            let sk = E::ScalarField::rand(rng);
            let p_proj: E::G1 = p.into();
            let pk_proj: E::G1 = p_proj * sk;
            sks.push(sk);
            pks.push(pk_proj.into_affine());

            // R_i = R * hash(pk_i)
            let hash_pk = HashUtils::hash_g1_points::<E>(&[pks[i]]);
            let r_proj: E::G1 = r.into();
            let r_i_proj: E::G1 = r_proj * hash_pk;
            rs.push(r_i_proj.into_affine());

            // H_i = random G2 element
            hs.push(E::G2::rand(rng).into_affine());

            // G_i = R_i + pk_i
            let g_i_proj: E::G1 = r_i_proj + pk_proj.into();
            gs.push(g_i_proj.into_affine());

            // L1s[i] = L1, L2s[i] = L2
            l1s.push(l1);
            l2s.push(l2);
        }

        // Pre-compute values
        // Pre_LL = pair(L1, L2)
        let pre_ll = E::pairing(l1, l2).0;

        // Pre_GL = inner_prod(Gs, L2s) = product(pair(Gs[i], L2s[i]))
        // Because L2s is constant, aggregate Gs before pairing.
        // sum(pair(Gs[i], L2)) = pair(sum(Gs), L2)
        let gs_sum: E::G1 = gs
            .iter()
            .map(|g| {
                let g_proj: E::G1 = (*g).into();
                g_proj
            })
            .sum();
        let pre_gl = E::pairing(gs_sum.into_affine(), l2).0;

        // Pre_LH = inner_prod(L1s, Hs) = product(pair(L1s[i], Hs[i]))
        // Because L1s is constant, aggregate Hs before pairing.
        // sum(pair(L1, Hs[i])) = pair(L1, sum(Hs))
        let hs_sum: E::G2 = hs
            .iter()
            .map(|h| {
                let h_proj: E::G2 = (*h).into();
                h_proj
            })
            .sum();
        let pre_lh = E::pairing(l1, hs_sum.into_affine()).0;

        // Pre_RL = pair(R, L2)
        let pre_rl = E::pairing(r, l2).0;

        // Create Dory_ZK instance
        let mut dory = DoryZK::from_vectors(size, q_t, gs.clone(), hs.clone(), rng)
            .expect("Failed to create DoryZK instance");
        dory.pre_process();

        Self {
            r_size: size,
            pks,
            rs,
            gs,
            hs,
            sks,
            q_t,
            r,
            p,
            l1,
            l2,
            l1s,
            l2s,
            tag,
            prefix: "f".to_string(),
            dory,
            pre_ll,
            pre_gl,
            pre_lh,
            pre_rl,
        }
    }

    /// Sign a message with the secret key at the given index
    pub fn sign<R: RngCore>(&mut self, m: &str, index: usize, rng: &mut R) -> Signature<E> {
        assert!(index < self.r_size, "Index out of bounds");

        // Initialize cs (only index position is 1, others are 0)
        let mut cs = vec![E::ScalarField::zero(); self.r_size];
        cs[index] = E::ScalarField::one();

        // Generate randomness
        let r_cm = E::ScalarField::rand(rng);
        let r_a_hat = E::ScalarField::rand(rng);
        let r_b = E::ScalarField::rand(rng);
        let r_c = E::ScalarField::rand(rng);
        let c = E::ScalarField::rand(rng);

        // Pre-compute affine points to avoid repeated conversions
        let pk_index_affine = self.pks[index];
        let r_index_affine = self.rs[index];
        let g_index_affine = self.gs[index];
        let h_index_affine = self.hs[index];

        // Compute pairings (cannot use multi_pairing here as we need individual results)
        // But we can optimize by pre-computing affine points
        let cm_pairing = E::pairing(pk_index_affine, self.l2).0;
        let a_hat_pairing = E::pairing(r_index_affine, self.l2).0;
        let b_pairing = E::pairing(g_index_affine, h_index_affine).0;

        // cm = pair(pks[index], L2) * Q_t^r_cm
        let cm = cm_pairing * gt_pow::<E>(&self.q_t, &r_cm);

        // Generate TagP proof
        let tag_pi = self.tag.tag_gen(&self.prefix, &self.sks[index], &r_cm, rng);

        // A_hat = pair(Rs[index], L2) * Q_t^r_a_hat
        let a_hat = a_hat_pairing * gt_pow::<E>(&self.q_t, &r_a_hat);

        // B = pair(Gs[index], Hs[index]) * Q_t^r_B
        let b = b_pairing * gt_pow::<E>(&self.q_t, &r_b);

        // C = Pre_RL^c * Q_t^r_C
        let c_gt = gt_pow::<E>(&self.pre_rl, &c) * gt_pow::<E>(&self.q_t, &r_c);

        // phi = hash(hash(m), hash(C))
        let hash_m = HashUtils::hash_string::<E>(m);
        let hash_c = HashUtils::hash_gt_elements::<E>(&[c_gt]);
        let phi = HashUtils::hash_fields::<E>(&[hash_m, hash_c]);

        // c_p = c + phi * hash(pks[index])
        let hash_pk = HashUtils::hash_g1_points::<E>(&[self.pks[index]]);
        let c_p = c + (phi * hash_pk);

        // r_Cp = r_C + phi * r_A_hat
        let r_cp = r_c + (phi * r_a_hat);

        // r_A = r_cm + r_a_hat
        let r_a = r_cm + r_a_hat;

        // ======================== Batch 1 and 2 =======================
        let r_x1 = E::ScalarField::rand(rng);

        // X1 = pair(L1, Hs[index]) * pair(Gs[index], L2) * Q_t^r_X1
        // Use multi_pairing to batch these two pairings
        let x1_pairings = E::multi_pairing(
            [self.l1, g_index_affine]
                .iter()
                .map(|g| E::G1Prepared::from(*g)),
            [h_index_affine, self.l2]
                .iter()
                .map(|g| E::G2Prepared::from(*g)),
        )
        .0;
        let x1 = x1_pairings * gt_pow::<E>(&self.q_t, &r_x1);

        // gamma1 = hash(cm, A_hat, B, X1)
        let gamma1 = HashUtils::hash_gt_elements::<E>(&[cm, a_hat, b, x1]);

        // Optimization 1: build v_1 using the sparse selector.
        // For i != index, v_1[i] = L1 * gamma1.
        // For i == index, add Gs[index].
        let l1_proj: E::G1 = self.l1.into();
        let l1_gamma1 = (l1_proj * gamma1).into_affine();
        let mut v_1 = vec![l1_gamma1; self.r_size]; // Initially all entries are L1 * gamma1.
        let v1_index_proj: E::G1 = v_1[index].into();
        let g_index_proj: E::G1 = self.gs[index].into();
        v_1[index] = (v1_index_proj + g_index_proj).into_affine();

        // Optimization 2: build v_2 using the sparse selector.
        // For i != index, v_2[i] remains zero.
        // For i == index, v_2[index] = L2 * gamma1 + Hs[index].
        let mut v_2 = vec![E::G2::zero().into_affine(); self.r_size]; // Initially all entries are zero.
        let l2_proj: E::G2 = self.l2.into();
        let l2_gamma1 = l2_proj * gamma1;
        let h_index_proj: E::G2 = self.hs[index].into();
        v_2[index] = (l2_gamma1 + h_index_proj).into_affine();

        // r_D0 = gamma1^2 * 0 + gamma1 * r_X1 + r_B
        let r_d0 = (gamma1 * r_x1) + r_b;

        // r_D1 = gamma1 * 0 + r_B
        let r_d1 = r_b;

        // r_D2 = gamma1 * r_A + r_B
        let r_d2 = (gamma1 * r_a) + r_b;

        // ======================== Batch the 3rd =======================
        let r_x2 = E::ScalarField::rand(rng);

        // Optimization 3: compute X2 with one aggregated pairing and one point pairing.
        // Part A: inner_prod(v_1, L2s). Since L2s is constant, aggregate v_1 first.
        let v1_sum: E::G1 = v_1
            .iter()
            .map(|p| {
                let p_proj: E::G1 = (*p).into();
                p_proj
            })
            .sum();
        let inner_v1_l2s = E::pairing(v1_sum.into_affine(), self.l2).0;

        // Part B: inner_prod(Gs * cs, v_2). Only the selected index contributes.
        let inner_gs_cs_v2 = E::pairing(self.gs[index], v_2[index]).0;

        let x2 = inner_v1_l2s * inner_gs_cs_v2 * gt_pow::<E>(&self.q_t, &r_x2);

        // gamma2 = hash(cm, A_hat, B, X1, X2)
        let gamma2 = HashUtils::hash_gt_elements::<E>(&[cm, a_hat, b, x1, x2]);

        // Optimization 4: update v_1 using the sparse selector.
        // For i != index, scale by gamma2.
        // For i == index, scale by gamma2 and add Gs[index].
        for i in 0..self.r_size {
            let v1_i_proj: E::G1 = v_1[i].into();
            v_1[i] = (v1_i_proj * gamma2).into_affine();
        }
        let v1_index_proj: E::G1 = v_1[index].into();
        let g_index_proj: E::G1 = self.gs[index].into();
        v_1[index] = (v1_index_proj + g_index_proj).into_affine();

        // Optimization 5: update v_2 using constant L2s.
        // For i != index, v_2[i] = L2.
        // For i == index, scale by gamma2 and add L2.
        for i in 0..self.r_size {
            if i != index {
                v_2[i] = self.l2; // Directly set to L2.
            } else {
                let v2_i_proj: E::G2 = v_2[i].into();
                let l2_proj: E::G2 = self.l2.into();
                v_2[i] = (v2_i_proj * gamma2 + l2_proj).into_affine();
            }
        }

        // r_D0 = gamma2^2 * r_D0 + gamma2 * r_X2 + r_A
        let gamma2_2 = gamma2 * gamma2;
        let r_d0 = (gamma2_2 * r_d0) + (gamma2 * r_x2) + r_a;

        // r_D1 = gamma2 * r_D1 + r_B
        let r_d1 = (gamma2 * r_d1) + r_b;

        // r_D2 = gamma2 * r_D2
        let r_d2 = gamma2 * r_d2;

        // Generate Dory proof with specified randomness
        let (_, _, _, pi1) =
            self.dory
                .prove_with_randoms(&v_1, &v_2, Some(r_d0), Some(r_d1), Some(r_d2), rng);

        Signature {
            cm,
            a_hat,
            b,
            c: c_gt,
            x1,
            x2,
            c_p,
            r_cp,
            pi1,
            tag: tag_pi,
        }
    }

    /// Verify a signature
    pub fn verify(&self, m: &str, sig: &Signature<E>) -> bool {
        // phi = hash(hash(m), hash(C))
        let hash_m = HashUtils::hash_string::<E>(m);
        let hash_c = HashUtils::hash_gt_elements::<E>(&[sig.c]);
        let phi = HashUtils::hash_fields::<E>(&[hash_m, hash_c]);

        // T0 = Pre_RL^c_p * Q_t^r_Cp
        let t0 = gt_pow::<E>(&self.pre_rl, &sig.c_p) * gt_pow::<E>(&self.q_t, &sig.r_cp);

        // Verify T0 == C * A_hat^phi
        let a_hat_phi = gt_pow::<E>(&sig.a_hat, &phi);
        if t0 != (sig.c * a_hat_phi) {
            return false;
        }

        // Verify tag
        if !self.tag.verify(sig.cm, &sig.tag, &self.prefix) {
            return false;
        }

        // Pre-compute A = cm * A_hat (used in multiple places)
        let a = sig.cm * sig.a_hat;

        // gamma1 = hash(cm, A_hat, B, X1)
        let gamma1 = HashUtils::hash_gt_elements::<E>(&[sig.cm, sig.a_hat, sig.b, sig.x1]);
        let gamma1_2 = gamma1 * gamma1; // Pre-compute gamma1^2 for later use

        // Compute D0, D1, D2 using gamma1
        let d0 = gt_pow::<E>(&self.pre_ll, &gamma1_2) * gt_pow::<E>(&sig.x1, &gamma1) * sig.b;
        let d1 = gt_pow::<E>(&self.pre_lh, &gamma1) * sig.b;
        let d2 = gt_pow::<E>(&a, &gamma1) * sig.b;

        // gamma2 = hash(cm, A_hat, B, X1, X2)
        let gamma2 = HashUtils::hash_gt_elements::<E>(&[sig.cm, sig.a_hat, sig.b, sig.x1, sig.x2]);
        let gamma2_2 = gamma2 * gamma2; // Pre-compute gamma2^2

        let c1 = gt_pow::<E>(&d0, &gamma2_2) * gt_pow::<E>(&sig.x2, &gamma2) * a;
        let d1_1 = gt_pow::<E>(&d1, &gamma2) * sig.b;
        let d2_1 = gt_pow::<E>(&d2, &gamma2) * self.pre_gl;

        // Verify Dory proof
        self.dory.verify(c1, d1_1, d2_1, &sig.pi1)
    }
}

/// Exponentiation of GT element: gt^scalar
fn gt_pow<E: Pairing>(gt: &E::TargetField, scalar: &E::ScalarField) -> E::TargetField {
    gt.pow(scalar.into_bigint())
}

/// Signature structure for LLRing-P
#[derive(Clone)]
pub struct Signature<E: Pairing> {
    pub cm: E::TargetField,
    pub a_hat: E::TargetField,
    pub b: E::TargetField,
    pub c: E::TargetField,
    pub x1: E::TargetField,
    pub x2: E::TargetField,
    pub c_p: E::ScalarField,
    pub r_cp: E::ScalarField,
    pub pi1: DoryProof<E>,
    pub tag: crate::tag::tag_p::TagPProof<E>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Bn254;
    use ark_std::rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn test_llring_p() {
        let mut rng = StdRng::seed_from_u64(42);
        let mut ring = LLRingP::<Bn254>::new(4, &mut rng);
        let sig = ring.sign("123", 0, &mut rng);
        assert!(ring.verify("123", &sig), "LLRing-P verification failed!");
    }
}
