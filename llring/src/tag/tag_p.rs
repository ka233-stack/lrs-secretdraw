//! TagP: Tagging scheme based on Pairings
//! Based on the Java implementation

use crate::utils::HashUtils;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::{Field, PrimeField, UniformRand};
use ark_std::rand::RngCore;

/// TagP: Tagging scheme for pairing-based signatures
pub struct TagP<E: Pairing> {
    pub p: E::G1Affine,
    pub q: E::TargetField,
    pub l: E::G2Affine,
}

impl<E: Pairing> TagP<E> {
    /// Create a new TagP instance
    pub fn new(p: E::G1Affine, q: E::TargetField, l: E::G2Affine) -> Self {
        Self { p, q, l }
    }

    /// Generate a tag and proof for given prefix, secret key, and randomness
    pub fn tag_gen<R: RngCore>(
        &self,
        prefix: &str,
        sk: &E::ScalarField,
        r: &E::ScalarField,
        rng: &mut R,
    ) -> TagPProof<E> {
        // h = hash(prefix)
        let h = HashUtils::hash_string::<E>(prefix);

        // Pre-compute pair(P, L) once to avoid repeated pairing
        let pair_pl: E::TargetField = E::pairing(self.p, self.l).0;
        let pair_pl_h = gt_pow::<E>(&pair_pl, &h);

        // cm = pair(P * sk, L) * Q^r
        let p_proj: E::G1 = self.p.into();
        // Random values for proof
        let r_b = E::ScalarField::rand(rng);
        let a = E::ScalarField::rand(rng);

        // tag = pair(P, L)^h^sk = (pair(P, L)^h)^sk
        // Note: Java uses chain pow: pair(P,L).pow(h).pow(sk)
        let tag = gt_pow::<E>(&pair_pl_h, sk);

        // A = pair(P, L)^h^a = (pair(P, L)^h)^a
        let a_gt = gt_pow::<E>(&pair_pl_h, &a);

        // B = pair(P * a, L) * Q^r_B
        let p_a_proj: E::G1 = p_proj * a;
        let b = E::pairing(p_a_proj.into_affine(), self.l).0 * gt_pow::<E>(&self.q, &r_b);

        // rho = hash(tag, A, B)
        let rho = HashUtils::hash_gt_elements::<E>(&[tag, a_gt, b]);

        // a_p = a + rho * sk (mod n)
        let a_p = a + (rho * sk);

        // r_p = r_B + rho * r (mod n)
        let r_p = r_b + (rho * r);

        TagPProof {
            tag,
            b,
            a: a_gt,
            a_p,
            r_p,
        }
    }

    /// Verify a tag proof
    pub fn verify(&self, cm: E::TargetField, pi: &TagPProof<E>, prefix: &str) -> bool {
        // rho = hash(tag, A, B)
        let rho = HashUtils::hash_gt_elements::<E>(&[pi.tag, pi.a, pi.b]);

        // h = hash(prefix)
        let h = HashUtils::hash_string::<E>(prefix);

        // Check: A * tag^rho == pair(P, L)^h^a_p = (pair(P, L)^h)^a_p
        let pair_pl: E::TargetField = E::pairing(self.p, self.l).0;
        let pair_pl_h = gt_pow::<E>(&pair_pl, &h);
        let left1 = pi.a * gt_pow::<E>(&pi.tag, &rho);
        let right1 = gt_pow::<E>(&pair_pl_h, &pi.a_p);
        let b1 = left1 == right1;

        // Check: B * cm^rho == pair(P * a_p, L) * Q^r_p
        let p_proj: E::G1 = self.p.into();
        let p_ap_proj: E::G1 = p_proj * pi.a_p;
        let left2 = pi.b * gt_pow::<E>(&cm, &rho);
        let right2 = E::pairing(p_ap_proj.into_affine(), self.l).0 * gt_pow::<E>(&self.q, &pi.r_p);
        let b2 = left2 == right2;

        b1 && b2
    }
}

/// Proof structure for TagP
#[derive(Clone)]
pub struct TagPProof<E: Pairing> {
    pub tag: E::TargetField,
    pub b: E::TargetField,
    pub a: E::TargetField,
    pub a_p: E::ScalarField,
    pub r_p: E::ScalarField,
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
    use ark_ec::AffineRepr;
    use ark_ff::UniformRand;
    use ark_std::rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn test_tag_p() {
        // Test based on Java code: TagP.main()
        let mut rng = StdRng::seed_from_u64(42);

        // Create random generators
        let p = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
        let q = {
            let g1 = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
            let g2 = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();
            <Bn254 as Pairing>::pairing(g1, g2).0
        };
        let l = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();

        let tag_p = TagP::<Bn254>::new(p, q, l);

        // Generate random secret key and randomness
        let sk = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
        let r = <Bn254 as Pairing>::ScalarField::rand(&mut rng);

        // Generate tag and proof
        let pi = tag_p.tag_gen("www", &sk, &r, &mut rng);
        let cm = <Bn254 as Pairing>::pairing((p.into_group() * sk).into_affine(), l).0
            * gt_pow::<Bn254>(&q, &r);

        // Verify proof
        let verified = tag_p.verify(cm, &pi, "www");
        assert!(verified, "TagP verification failed!");
    }
}
