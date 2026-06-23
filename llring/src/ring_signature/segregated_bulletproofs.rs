//! Segregated Bulletproofs implementation for inner product proofs
//! Based on the Java implementation, used internally by LLRing-DL

use crate::utils::{HashUtils, IntUtils};
use ark_ec::{pairing::Pairing, CurveGroup, VariableBaseMSM};
use ark_ff::{Field, UniformRand, Zero};
use ark_std::rand::RngCore;
use ark_std::vec::Vec;

/// Segregated Bulletproofs prover and verifier
pub struct SegregatedBulletproofs<E: Pairing> {
    pub size: usize,
    pub gs: Vec<E::G1Affine>,
    pub hs: Vec<E::G1Affine>,
    pub u: E::G1Affine,
}

impl<E: Pairing> SegregatedBulletproofs<E> {
    /// Create a new SegregatedBulletproofs instance with given generators
    pub fn new(gs: Vec<E::G1Affine>, hs: Vec<E::G1Affine>, u: E::G1Affine) -> Self {
        assert_eq!(gs.len(), hs.len());
        Self {
            size: gs.len(),
            gs,
            hs,
            u,
        }
    }

    /// Create a new SegregatedBulletproofs instance with random generators
    /// Similar to Java constructor: SegregatedBulletproofs(int size)
    pub fn new_with_random_generators<R: RngCore>(size: usize, rng: &mut R) -> Self {
        let g = E::G1::rand(rng).into_affine();
        let h = E::G1::rand(rng).into_affine();
        let u = E::G1::rand(rng).into_affine();

        // Pre-compute projective points to avoid repeated conversions in loop
        let g_proj: E::G1 = g.into();
        let h_proj: E::G1 = h.into();

        let mut gs = Vec::new();
        let mut hs = Vec::new();

        for i in 0..size {
            let scalar = E::ScalarField::from((i + 1) as u64);
            gs.push((g_proj * scalar).into_affine());
            hs.push((h_proj * scalar).into_affine());
        }

        Self { size, gs, hs, u }
    }

    /// Prove inner product relation
    pub fn prove<R: RngCore>(
        &self,
        a: &[E::ScalarField],
        b: &[E::ScalarField],
        _rng: &mut R,
    ) -> (E::G1Affine, E::G1Affine, Proof<E>) {
        assert_eq!(a.len(), b.len());
        assert_eq!(a.len(), self.size);

        let mut pi = Proof {
            p: Zero::zero(),
            lrs: Vec::new(),
            a: Zero::zero(),
            b: Zero::zero(),
        };

        // W1 = sum(gs[i] * a[i])
        let w1_proj: E::G1 = VariableBaseMSM::msm(&self.gs, a).unwrap();
        let w1 = w1_proj.into_affine();

        // W2 = sum(hs[i] * b[i])
        let w2_proj: E::G1 = VariableBaseMSM::msm(&self.hs, b).unwrap();
        let w2 = w2_proj.into_affine();

        // p = inner product of a and b
        pi.p = IntUtils::inner_prod::<E>(a, b);

        // Compress the proof recursively
        self.compress(&self.gs, &self.hs, a, b, &mut pi);

        (w1, w2, pi)
    }

    /// Recursive compression of the proof
    fn compress(
        &self,
        g: &[E::G1Affine],
        h: &[E::G1Affine],
        a: &[E::ScalarField],
        b: &[E::ScalarField],
        pi: &mut Proof<E>,
    ) {
        if g.len() == 1 {
            pi.a = a[0];
            pi.b = b[0];
            return;
        }

        // Split vectors into halves
        let (a_l, a_r) = split_into_halves(a);
        let (b_l, b_r) = split_into_halves(b);
        let (g_l, g_r) = split_into_halves_affine::<E>(g);
        let (h_l, h_r) = split_into_halves_affine::<E>(h);

        // Compute cross products
        let c_l = IntUtils::inner_prod::<E>(&a_l, &b_r);
        let c_r = IntUtils::inner_prod::<E>(&a_r, &b_l);

        // Compute L and R commitments
        let l1: E::G1 = VariableBaseMSM::msm(&g_r, &a_l).unwrap();
        let l1 = l1.into_affine();
        let u_proj: E::G1 = self.u.into();
        let h_l_b_r_proj: E::G1 = VariableBaseMSM::msm(&h_l, &b_r).unwrap();
        let l2_proj: E::G1 = h_l_b_r_proj + (u_proj * c_l);
        let l2 = l2_proj.into_affine();
        let g_l_a_r_proj: E::G1 = VariableBaseMSM::msm(&g_l, &a_r).unwrap();
        let r1_proj: E::G1 = g_l_a_r_proj;
        let r1 = r1_proj.into_affine();
        let h_r_b_l_proj: E::G1 = VariableBaseMSM::msm(&h_r, &b_l).unwrap();
        let r2_proj: E::G1 = h_r_b_l_proj + (u_proj * c_r);
        let r2 = r2_proj.into_affine();

        let lrs: Vec<E::G1Affine> = vec![l1, l2, r1, r2];
        pi.lrs.push(lrs.clone());

        // Hash to get challenge
        let c = HashUtils::hash_g1_points::<E>(&lrs);
        let cinv = c.inverse().unwrap();

        // Update generators and vectors
        let mut g_l_new = Vec::new();
        let mut g_r_new = Vec::new();
        let mut h_l_new = Vec::new();
        let mut h_r_new = Vec::new();
        let mut aprime = Vec::new();
        let mut bprime = Vec::new();

        for i in 0..g_r.len() {
            let g_l_proj: E::G1 = g_l[i].into();
            let h_l_proj: E::G1 = h_l[i].into();
            let g_r_proj: E::G1 = g_r[i].into();
            let h_r_proj: E::G1 = h_r[i].into();
            g_l_new.push((g_l_proj * cinv).into_affine());
            h_l_new.push((h_l_proj * c).into_affine());
            g_r_new.push((g_r_proj * c).into_affine());
            h_r_new.push((h_r_proj * cinv).into_affine());

            aprime.push(a_l[i] * c + a_r[i] * cinv);
            bprime.push(b_l[i] * cinv + b_r[i] * c);
        }

        let gprime: Vec<E::G1Affine> = g_l_new
            .iter()
            .zip(g_r_new.iter())
            .map(|(gl, gr)| {
                let gl_proj: E::G1 = (*gl).into();
                let gr_proj: E::G1 = (*gr).into();
                (gl_proj + gr_proj).into_affine()
            })
            .collect();

        let hprime: Vec<E::G1Affine> = h_l_new
            .iter()
            .zip(h_r_new.iter())
            .map(|(hl, hr)| {
                let hl_proj: E::G1 = (*hl).into();
                let hr_proj: E::G1 = (*hr).into();
                (hl_proj + hr_proj).into_affine()
            })
            .collect();

        self.compress(&gprime, &hprime, &aprime, &bprime, pi);
    }

    /// Verify a proof
    pub fn verify(&self, w1: E::G1Affine, w2: E::G1Affine, pi: &Proof<E>) -> bool {
        let mut w1_proj: E::G1 = w1.into();
        let mut w2_proj: E::G1 = w2.into();
        let u_proj: E::G1 = self.u.into();
        w2_proj += u_proj * pi.p;

        let mut gprime = self.gs.clone();
        let mut hprime = self.hs.clone();

        for lr in &pi.lrs {
            let l1: E::G1Affine = lr[0];
            let l2: E::G1Affine = lr[1];
            let r1: E::G1Affine = lr[2];
            let r2: E::G1Affine = lr[3];

            let c = HashUtils::hash_g1_points::<E>(lr);
            let c2 = c * c;
            let cinv = <E::ScalarField as Field>::inverse(&c).unwrap();
            let cinv2 = cinv * cinv;

            let l1_proj: E::G1 = l1.into();
            let l2_proj: E::G1 = l2.into();
            let r1_proj: E::G1 = r1.into();
            let r2_proj: E::G1 = r2.into();
            w1_proj = l1_proj * c2 + w1_proj + r1_proj * cinv2;
            w2_proj = l2_proj * c2 + w2_proj + r2_proj * cinv2;

            let (g_l, g_r) = split_into_halves_affine::<E>(&gprime);
            let (h_l, h_r) = split_into_halves_affine::<E>(&hprime);

            let mut g_l_new = Vec::new();
            let mut g_r_new = Vec::new();
            let mut h_l_new = Vec::new();
            let mut h_r_new = Vec::new();

            for j in 0..g_r.len() {
                let g_l_proj: E::G1 = g_l[j].into();
                let h_l_proj: E::G1 = h_l[j].into();
                let g_r_proj: E::G1 = g_r[j].into();
                let h_r_proj: E::G1 = h_r[j].into();
                g_l_new.push((g_l_proj * cinv).into_affine());
                h_l_new.push((h_l_proj * c).into_affine());
                g_r_new.push((g_r_proj * c).into_affine());
                h_r_new.push((h_r_proj * cinv).into_affine());
            }

            gprime = g_l_new
                .iter()
                .zip(g_r_new.iter())
                .map(|(gl, gr)| {
                    let gl_proj: E::G1 = (*gl).into();
                    let gr_proj: E::G1 = (*gr).into();
                    (gl_proj + gr_proj).into_affine()
                })
                .collect();

            hprime = h_l_new
                .iter()
                .zip(h_r_new.iter())
                .map(|(hl, hr)| {
                    let hl_proj: E::G1 = (*hl).into();
                    let hr_proj: E::G1 = (*hr).into();
                    (hl_proj + hr_proj).into_affine()
                })
                .collect();
        }

        let theta = HashUtils::hash_g1_points::<E>(&[gprime[0], hprime[0]]);

        let g0_proj: E::G1 = gprime[0].into();
        let h0_proj: E::G1 = hprime[0].into();
        let result =
            (g0_proj * (pi.a * theta) + h0_proj * pi.b + u_proj * (pi.a * pi.b)).into_affine();

        let expected = (w1_proj * theta + w2_proj).into_affine();

        result == expected
    }
}

/// Proof structure for SegregatedBulletproofs
pub struct Proof<E: Pairing> {
    pub p: E::ScalarField,
    pub lrs: Vec<Vec<E::G1Affine>>,
    pub a: E::ScalarField,
    pub b: E::ScalarField,
}

/// Helper function to split array into halves
fn split_into_halves<T: Clone>(arr: &[T]) -> (Vec<T>, Vec<T>) {
    let mid = (arr.len() + 1) / 2;
    let first = arr[..mid].to_vec();
    let second = arr[mid..].to_vec();
    (first, second)
}

/// Helper function to split G1Affine array into halves
fn split_into_halves_affine<E: Pairing>(
    arr: &[E::G1Affine],
) -> (Vec<E::G1Affine>, Vec<E::G1Affine>) {
    split_into_halves(arr)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Bn254;
    use ark_ec::pairing::Pairing;
    use ark_ff::{One, Zero};
    use ark_std::rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn test_segregated_bulletproofs() {
        // Test based on Java code: SegregatedBulletproofs.main()
        let size = 16;
        let mut rng = StdRng::seed_from_u64(42);

        let bp = SegregatedBulletproofs::<Bn254>::new_with_random_generators(size, &mut rng);

        let z = <Bn254 as Pairing>::ScalarField::from(9u64);
        let y = <Bn254 as Pairing>::ScalarField::from(2u64);

        // Initialize vectors like Java code
        let mut t = vec![<Bn254 as Pairing>::ScalarField::one(); size];
        let mut t1 = vec![<Bn254 as Pairing>::ScalarField::zero(); size];
        t[0] = <Bn254 as Pairing>::ScalarField::zero();
        t1[0] = -<Bn254 as Pairing>::ScalarField::one();

        // Transform vectors
        let mut y_powers = Vec::new();
        y_powers.push(<Bn254 as Pairing>::ScalarField::one()); // y^0 = 1
        for i in 1..size {
            y_powers.push(y_powers[i - 1] * y);
        }

        for i in 0..size {
            t[i] = t[i] - z;
            t1[i] = ((t1[i] + z) * y_powers[i]) + (z * z);
        }

        // Generate proof
        let (w1, w2, pi) = bp.prove(&t, &t1, &mut rng);

        // Verify proof
        assert!(bp.verify(w1, w2, &pi), "Proof verification failed");

        // Check inner product matches
        let expected_p = IntUtils::inner_prod::<Bn254>(&t, &t1);
        assert_eq!(pi.p, expected_p, "Inner product mismatch");
    }
}
