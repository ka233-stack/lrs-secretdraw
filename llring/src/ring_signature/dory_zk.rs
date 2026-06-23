//! Dory Zero-Knowledge Inner Product Proof implementation
//! Based on the Java implementation, used internally by LLRing-P

use crate::utils::HashUtils;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::{Field, PrimeField, UniformRand, Zero};
use ark_std::rand::RngCore;
use ark_std::vec::Vec;

/// Dory Zero-Knowledge proof system
pub struct DoryZK<E: Pairing> {
    pub size: usize,
    pub l2s: Vec<Vec<E::G2Affine>>,
    pub l1s: Vec<Vec<E::G1Affine>>,
    pub pre_paras: Vec<PrePara<E>>,
    pub q_t: E::TargetField,
    pub x: E::TargetField,
}

/// Pre-computed parameters for Dory verification
pub struct PrePara<E: Pairing> {
    pub delta1l: E::TargetField,
    pub delta1r: E::TargetField,
    pub delta2l: E::TargetField,
    pub delta2r: E::TargetField,
    pub x: E::TargetField,
}

impl<E: Pairing> DoryZK<E> {
    /// Create a new Dory_ZK instance
    /// Size must be a power of two
    pub fn new<R: RngCore>(
        size: usize,
        q_t: E::TargetField,
        rng: &mut R,
    ) -> Result<Self, &'static str> {
        if !is_power_of_two(size) {
            return Err("Size must be a power of two");
        }

        let mut l2s = Vec::new();
        let mut l1s = Vec::new();
        let mut current_size = size;

        while current_size > 0 {
            let mut arr_g1 = Vec::new();
            let mut arr_g2 = Vec::new();

            for _ in 0..current_size {
                arr_g1.push(E::G1::rand(rng).into_affine());
                arr_g2.push(E::G2::rand(rng).into_affine());
            }

            l1s.push(arr_g1);
            l2s.push(arr_g2);
            current_size = current_size / 2;
        }

        let mut instance = Self {
            size,
            l2s,
            l1s,
            pre_paras: Vec::new(),
            q_t,
            x: Zero::zero(),
        };

        instance.pre_process();
        Ok(instance)
    }

    /// Create from existing G1 and G2 vectors
    pub fn from_vectors<R: RngCore>(
        size: usize,
        q_t: E::TargetField,
        g_1s: Vec<E::G1Affine>,
        g_2s: Vec<E::G2Affine>,
        rng: &mut R,
    ) -> Result<Self, &'static str> {
        if !is_power_of_two(size) {
            return Err("Size must be a power of two");
        }

        let mut l2s = Vec::new();
        let mut l1s = Vec::new();

        l2s.push(g_2s);
        l1s.push(g_1s);

        let mut current_size = size / 2;

        while current_size > 0 {
            let mut arr_g1 = Vec::new();
            let mut arr_g2 = Vec::new();

            for _ in 0..current_size {
                arr_g1.push(E::G1::rand(rng).into_affine());
                arr_g2.push(E::G2::rand(rng).into_affine());
            }

            l1s.push(arr_g1);
            l2s.push(arr_g2);
            current_size = current_size / 2;
        }

        let mut instance = Self {
            size,
            l2s,
            l1s,
            pre_paras: Vec::new(),
            q_t,
            x: Zero::zero(),
        };

        instance.pre_process();
        Ok(instance)
    }

    /// Pre-process parameters for efficient verification
    pub fn pre_process(&mut self) {
        for i in 0..(self.l1s.len() - 1) {
            let (l1_l, l1_r) = split_into_halves_affine_g1::<E>(&self.l1s[i]);
            let (l2_l, l2_r) = split_into_halves_affine_g2::<E>(&self.l2s[i]);

            let delta1l = inner_prod_gt::<E>(&l1_l, &self.l2s[i + 1]);
            let delta1r = inner_prod_gt::<E>(&l1_r, &self.l2s[i + 1]);
            let delta2l = inner_prod_gt::<E>(&self.l1s[i + 1], &l2_l);
            let delta2r = inner_prod_gt::<E>(&self.l1s[i + 1], &l2_r);
            let x = inner_prod_gt::<E>(&self.l1s[i], &self.l2s[i]);

            self.pre_paras.push(PrePara {
                delta1l,
                delta1r,
                delta2l,
                delta2r,
                x,
            });
        }

        let last_idx = self.l1s.len() - 1;
        self.x = inner_prod_gt::<E>(&self.l1s[last_idx], &self.l2s[last_idx]);
    }

    /// Generate a proof
    pub fn prove<R: RngCore>(
        &mut self,
        v_in: &[E::G1Affine],
        c_in: &[E::G2Affine],
        rng: &mut R,
    ) -> (E::TargetField, E::TargetField, E::TargetField, DoryProof<E>) {
        self.prove_with_randoms(v_in, c_in, None, None, None, rng)
    }

    pub fn prove_with_randoms<R: RngCore>(
        &mut self,
        v_in: &[E::G1Affine],
        c_in: &[E::G2Affine],
        r_c_opt: Option<E::ScalarField>,
        r_d1_opt: Option<E::ScalarField>,
        r_d2_opt: Option<E::ScalarField>,
        rng: &mut R,
    ) -> (E::TargetField, E::TargetField, E::TargetField, DoryProof<E>) {
        assert_eq!(v_in.len(), c_in.len());

        let mut v: Vec<E::G1> = v_in.iter().map(|p| (*p).into()).collect();
        let mut c: Vec<E::G2> = c_in.iter().map(|p| (*p).into()).collect();

        let mut r_c = r_c_opt.unwrap_or_else(|| E::ScalarField::rand(rng));
        let mut r_d1 = r_d1_opt.unwrap_or_else(|| E::ScalarField::rand(rng));
        let mut r_d2 = r_d2_opt.unwrap_or_else(|| E::ScalarField::rand(rng));

        // Initial commitments
        let l2s_0_proj: Vec<E::G2> = self.l2s[0].iter().map(|p| (*p).into()).collect();
        let l1s_0_proj: Vec<E::G1> = self.l1s[0].iter().map(|p| (*p).into()).collect();
        let c_val = inner_prod_gt_vectors::<E>(&v, &c) * gt_pow::<E>(&self.q_t, &r_c);
        let d1_val = inner_prod_gt_vectors::<E>(&v, &l2s_0_proj) * gt_pow::<E>(&self.q_t, &r_d1);
        let d2_val = inner_prod_gt_vectors::<E>(&l1s_0_proj, &c) * gt_pow::<E>(&self.q_t, &r_d2);

        let mut pi = DoryProof::new();

        // Recursive proof generation
        for s in 1..self.l1s.len() {
            let (vs_l, vs_r) = split_into_halves_projective_g1::<E>(&v);
            let (cs_l, cs_r) = split_into_halves_projective_g2::<E>(&c);

            let r_d1l = E::ScalarField::rand(rng);
            let r_d1r = E::ScalarField::rand(rng);
            let r_d2l = E::ScalarField::rand(rng);
            let r_d2r = E::ScalarField::rand(rng);

            // Convert l2s[s] to projective for inner_prod_gt_vectors
            let l2s_proj: Vec<E::G2> = self.l2s[s].iter().map(|p| (*p).into()).collect();
            let l1s_proj: Vec<E::G1> = self.l1s[s].iter().map(|p| (*p).into()).collect();

            let d1l = inner_prod_gt_vectors::<E>(&vs_l, &l2s_proj) * gt_pow::<E>(&self.q_t, &r_d1l);
            let d1r = inner_prod_gt_vectors::<E>(&vs_r, &l2s_proj) * gt_pow::<E>(&self.q_t, &r_d1r);
            let d2l = inner_prod_gt_vectors::<E>(&l1s_proj, &cs_l) * gt_pow::<E>(&self.q_t, &r_d2l);
            let d2r = inner_prod_gt_vectors::<E>(&l1s_proj, &cs_r) * gt_pow::<E>(&self.q_t, &r_d2r);

            let ds = vec![d1l, d1r, d2l, d2r];
            let beta = HashUtils::hash_gt_elements::<E>(&ds);
            let beta_inv = Field::inverse(&beta).unwrap();

            // Update v and c
            for i in 0..v.len() {
                let l1_proj: E::G1 = self.l1s[s - 1][i].into();
                let l2_proj: E::G2 = self.l2s[s - 1][i].into();
                v[i] = v[i] + (l1_proj * beta);
                c[i] = c[i] + (l2_proj * beta_inv);
            }

            r_c = r_c + beta * r_d2 + beta_inv * r_d1;

            let r_c1 = E::ScalarField::rand(rng);
            let r_c2 = E::ScalarField::rand(rng);

            let (vs_new_l, vs_new_r) = split_into_halves_projective_g1::<E>(&v);
            let (cs_new_l, cs_new_r) = split_into_halves_projective_g2::<E>(&c);

            let cl =
                inner_prod_gt_vectors::<E>(&vs_new_l, &cs_new_r) * gt_pow::<E>(&self.q_t, &r_c1);
            let cr =
                inner_prod_gt_vectors::<E>(&vs_new_r, &cs_new_l) * gt_pow::<E>(&self.q_t, &r_c2);

            let cs = vec![cl, cr];
            let alpha = HashUtils::hash_gt_elements::<E>(&cs);
            let alpha_inv = Field::inverse(&alpha).unwrap();

            // Fold vectors
            v = fold_g1::<E>(&vs_new_l, &vs_new_r, alpha);
            c = fold_g2::<E>(&cs_new_l, &cs_new_r, alpha_inv);

            r_d1 = alpha * r_d1l + r_d1r;
            r_d2 = alpha_inv * r_d2l + r_d2r;
            r_c = r_c + alpha * r_c1 + alpha_inv * r_c2;

            pi.ds.push(ds);
            pi.cs.push(cs);
        }

        // Final step: n=1
        let r_p1 = E::ScalarField::rand(rng);
        let r_p2 = E::ScalarField::rand(rng);
        let r_q = E::ScalarField::rand(rng);
        let r_r = E::ScalarField::rand(rng);

        let v_p = E::G1::rand(rng);
        let k_p = E::G2::rand(rng);

        let v_val = v[0];
        let k_val = c[0];

        let l1 = self.l1s[self.l1s.len() - 1][0];
        let l2 = self.l2s[self.l2s.len() - 1][0];

        // Pre-compute affine points to avoid repeated conversions
        let v_p_affine = v_p.into_affine();
        let k_p_affine = k_p.into_affine();
        let v_val_affine = v_val.into_affine();
        let k_val_affine = k_val.into_affine();

        // Compute pairings (cannot use multi_pairing here as we need individual results)
        let p1: E::TargetField = E::pairing(v_p_affine, l2).0 * gt_pow::<E>(&self.q_t, &r_p1);
        let p2: E::TargetField = E::pairing(l1, k_p_affine).0 * gt_pow::<E>(&self.q_t, &r_p2);
        let q: E::TargetField = E::pairing(v_val_affine, k_p_affine).0
            * E::pairing(v_p_affine, k_val_affine).0
            * gt_pow::<E>(&self.q_t, &r_q);
        let r: E::TargetField = E::pairing(v_p_affine, k_p_affine).0 * gt_pow::<E>(&self.q_t, &r_r);

        let e = HashUtils::hash_gt_elements::<E>(&[p1, p2, q, r]);

        let e1: E::G1Affine = (v_p + v_val * e).into_affine();
        let e2: E::G2Affine = (k_p + k_val * e).into_affine();

        r_d1 = r_p1 + e * r_d1;
        r_d2 = r_p2 + e * r_d2;
        r_c = r_r + e * r_q + (e * e) * r_c;

        pi.e1 = e1;
        pi.e2 = e2;
        pi.p1 = p1;
        pi.p2 = p2;
        pi.q = q;
        pi.r = r;
        pi.r_c = r_c;
        pi.r_d1 = r_d1;
        pi.r_d2 = r_d2;

        (c_val, d1_val, d2_val, pi)
    }

    /// Verify a proof
    pub fn verify(
        &self,
        c_init: E::TargetField,
        d1_init: E::TargetField,
        d2_init: E::TargetField,
        pi: &DoryProof<E>,
    ) -> bool {
        let mut c = c_init;
        let mut d1 = d1_init;
        let mut d2 = d2_init;

        for i in 0..pi.cs.len() {
            let para = &self.pre_paras[i];
            let cl = pi.cs[i][0];
            let cr = pi.cs[i][1];

            let beta = HashUtils::hash_gt_elements::<E>(&pi.ds[i]);
            let alpha = HashUtils::hash_gt_elements::<E>(&pi.cs[i]);
            let beta_inv = Field::inverse(&beta).unwrap();
            let alpha_inv = Field::inverse(&alpha).unwrap();

            // Update C
            c = c
                * para.x
                * gt_pow::<E>(&d2, &beta)
                * gt_pow::<E>(&d1, &beta_inv)
                * gt_pow::<E>(&cl, &alpha)
                * gt_pow::<E>(&cr, &alpha_inv);

            // Update D1 and D2
            let d1l = pi.ds[i][0];
            let d1r = pi.ds[i][1];
            let d2l = pi.ds[i][2];
            let d2r = pi.ds[i][3];

            let alpha_beta = alpha * beta;
            let alpha_inv_beta_inv = alpha_inv * beta_inv;
            d1 = gt_pow::<E>(&d1l, &alpha)
                * d1r
                * gt_pow::<E>(&para.delta1l, &alpha_beta)
                * gt_pow::<E>(&para.delta1r, &beta);

            d2 = gt_pow::<E>(&d2l, &alpha_inv)
                * d2r
                * gt_pow::<E>(&para.delta2l, &alpha_inv_beta_inv)
                * gt_pow::<E>(&para.delta2r, &beta_inv);
        }

        let l1 = self.l1s[self.l1s.len() - 1][0];
        let l2 = self.l2s[self.l2s.len() - 1][0];

        let e = HashUtils::hash_gt_elements::<E>(&[pi.p1, pi.p2, pi.q, pi.r]);
        let r = pi.r_c + pi.r_d1 + pi.r_d2;

        let e1_proj: E::G1 = pi.e1.into();
        let e2_proj: E::G2 = pi.e2.into();
        let l1_proj: E::G1 = l1.into();
        let l2_proj: E::G2 = l2.into();

        let pairing_result = E::pairing(
            (e1_proj + l1_proj).into_affine(),
            (e2_proj + l2_proj).into_affine(),
        );
        let target1: E::TargetField = pairing_result.0 * gt_pow::<E>(&self.q_t, &r);

        let e_sq = e * e;
        // Java: X.mul(pi.R).mul(pi.Q.pow(e)).mul(C_prime.pow(e.pow(2).mod(n))).mul(pi.P2).mul(D2_prime.pow(e)).mul(pi.P1).mul(D1_prime.pow(e))
        let target2 = self.x
            * pi.r
            * gt_pow::<E>(&pi.q, &e)
            * gt_pow::<E>(&c, &e_sq)
            * pi.p2
            * gt_pow::<E>(&d2, &e)
            * pi.p1
            * gt_pow::<E>(&d1, &e);

        target1 == target2
    }
}

/// Proof structure for Dory ZK
#[derive(Clone)]
pub struct DoryProof<E: Pairing> {
    pub ds: Vec<Vec<E::TargetField>>,
    pub cs: Vec<Vec<E::TargetField>>,
    pub e1: E::G1Affine,
    pub e2: E::G2Affine,
    pub p1: E::TargetField,
    pub p2: E::TargetField,
    pub q: E::TargetField,
    pub r: E::TargetField,
    pub r_c: E::ScalarField,
    pub r_d1: E::ScalarField,
    pub r_d2: E::ScalarField,
}

impl<E: Pairing> DoryProof<E> {
    fn new() -> Self {
        Self {
            ds: Vec::new(),
            cs: Vec::new(),
            e1: E::G1::zero().into_affine(),
            e2: E::G2::zero().into_affine(),
            p1: Zero::zero(),
            p2: Zero::zero(),
            q: Zero::zero(),
            r: Zero::zero(),
            r_c: Zero::zero(),
            r_d1: Zero::zero(),
            r_d2: Zero::zero(),
        }
    }
}

// Helper functions

fn is_power_of_two(n: usize) -> bool {
    n > 0 && (n & (n - 1)) == 0
}

fn split_into_halves_affine_g1<E: Pairing>(
    arr: &[E::G1Affine],
) -> (Vec<E::G1Affine>, Vec<E::G1Affine>) {
    let mid = (arr.len() + 1) / 2;
    (arr[..mid].to_vec(), arr[mid..].to_vec())
}

fn split_into_halves_affine_g2<E: Pairing>(
    arr: &[E::G2Affine],
) -> (Vec<E::G2Affine>, Vec<E::G2Affine>) {
    let mid = (arr.len() + 1) / 2;
    (arr[..mid].to_vec(), arr[mid..].to_vec())
}

fn split_into_halves_projective_g1<E: Pairing>(arr: &[E::G1]) -> (Vec<E::G1>, Vec<E::G1>) {
    let mid = (arr.len() + 1) / 2;
    (arr[..mid].to_vec(), arr[mid..].to_vec())
}

fn split_into_halves_projective_g2<E: Pairing>(arr: &[E::G2]) -> (Vec<E::G2>, Vec<E::G2>) {
    let mid = (arr.len() + 1) / 2;
    (arr[..mid].to_vec(), arr[mid..].to_vec())
}

fn inner_prod_gt<E: Pairing>(g1s: &[E::G1Affine], g2s: &[E::G2Affine]) -> E::TargetField {
    assert_eq!(g1s.len(), g2s.len());
    // Use multi_pairing for batch pairing operations
    E::multi_pairing(
        g1s.iter().map(|g| E::G1Prepared::from(*g)),
        g2s.iter().map(|g| E::G2Prepared::from(*g)),
    )
    .0
}

fn inner_prod_gt_vectors<E: Pairing>(g1s: &[E::G1], g2s: &[E::G2]) -> E::TargetField {
    assert_eq!(g1s.len(), g2s.len());
    // Use multi_pairing for batch pairing operations
    E::multi_pairing(
        g1s.iter().map(|g| E::G1Prepared::from(g.into_affine())),
        g2s.iter().map(|g| E::G2Prepared::from(g.into_affine())),
    )
    .0
}

fn fold_g1<E: Pairing>(l: &[E::G1], r: &[E::G1], alpha: E::ScalarField) -> Vec<E::G1> {
    assert_eq!(l.len(), r.len());
    l.iter()
        .zip(r.iter())
        .map(|(li, ri)| *li * alpha + *ri)
        .collect()
}

fn fold_g2<E: Pairing>(l: &[E::G2], r: &[E::G2], alpha_inv: E::ScalarField) -> Vec<E::G2> {
    assert_eq!(l.len(), r.len());
    l.iter()
        .zip(r.iter())
        .map(|(li, ri)| *li * alpha_inv + *ri)
        .collect()
}

/// Exponentiation of GT element: gt^scalar
fn gt_pow<E: Pairing>(gt: &E::TargetField, scalar: &E::ScalarField) -> E::TargetField {
    gt.pow(scalar.into_bigint())
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Bn254;
    use ark_ec::pairing::Pairing;
    use ark_ff::UniformRand;
    use ark_std::rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn test_dory_zk() {
        // Test based on Java code: Dory_ZK.main()
        let size = 16;
        let mut rng = StdRng::seed_from_u64(42);

        // Create Q_t (random GT element)
        let g1 = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
        let g2 = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();
        let q_t = <Bn254 as Pairing>::pairing(g1, g2).0;

        // Create Dory_ZK instance
        let mut dory = DoryZK::<Bn254>::new(size, q_t, &mut rng).expect("Failed to create DoryZK");

        // Pre-process (already done in new(), but we can verify)
        dory.pre_process();

        // Generate random G1 and G2 vectors
        let mut g1s = Vec::new();
        let mut g2s = Vec::new();
        for _ in 0..size {
            g1s.push(<Bn254 as Pairing>::G1::rand(&mut rng).into_affine());
            g2s.push(<Bn254 as Pairing>::G2::rand(&mut rng).into_affine());
        }

        // Generate proof
        let (c, d1, d2, pi) = dory.prove(&g1s, &g2s, &mut rng);

        // Verify proof
        assert!(
            dory.verify(c, d1, d2, &pi),
            "Dory ZK proof verification failed"
        );
    }
}
