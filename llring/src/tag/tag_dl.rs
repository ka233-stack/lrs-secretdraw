//! TagDL: Tagging scheme based on Discrete Logarithms
//! Based on the Java implementation

use crate::utils::HashUtils;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::UniformRand;
use ark_std::rand::RngCore;

/// TagDL: Tagging scheme for discrete logarithm based signatures
pub struct TagDL<E: Pairing> {
    pub p: E::G1Affine,
    pub q: E::G1Affine,
}

impl<E: Pairing> TagDL<E> {
    /// Create a new TagDL instance
    pub fn new(p: E::G1Affine, q: E::G1Affine) -> Self {
        Self { p, q }
    }

    /// Generate a tag and proof for given prefix, secret key, and randomness
    pub fn tag_gen<R: RngCore>(
        &self,
        prefix: &str,
        sk: E::ScalarField,
        r: E::ScalarField,
        rng: &mut R,
    ) -> TagDLProof<E> {
        // Pre-compute projective points to avoid repeated conversions
        let p_proj: E::G1 = self.p.into();
        let q_proj: E::G1 = self.q.into();

        // cm = P * sk + Q * r
        let _cm_proj: E::G1 = (p_proj * sk) + (q_proj * r);

        // Random values for proof
        let r_b = E::ScalarField::rand(rng);
        let a = E::ScalarField::rand(rng);

        // h = hash(prefix)
        let h = HashUtils::hash_string::<E>(prefix);

        // tag = P * h * sk
        let tag_proj: E::G1 = (p_proj * h) * sk;
        let tag = tag_proj.into_affine();

        // A = P * h * a
        let a_proj: E::G1 = (p_proj * h) * a;
        let a_point = a_proj.into_affine();

        // B = P * a + Q * r_B
        let b_proj: E::G1 = (p_proj * a) + (q_proj * r_b);
        let b = b_proj.into_affine();

        // rho = hash(tag, A, B)
        let rho = HashUtils::hash_g1_points::<E>(&[tag, a_point, b]);

        // a_p = a + rho * sk (mod n)
        let a_p = a + (rho * sk);

        // r_p = r_B + rho * r (mod n)
        let r_p = r_b + (rho * r);

        TagDLProof {
            tag,
            b,
            a: a_point,
            a_p,
            r_p,
        }
    }

    /// Verify a tag proof
    pub fn verify(&self, cm: E::G1Affine, pi: &TagDLProof<E>, prefix: &str) -> bool {
        // rho = hash(tag, A, B)
        let rho = HashUtils::hash_g1_points::<E>(&[pi.tag, pi.a, pi.b]);

        // h = hash(prefix)
        let h = HashUtils::hash_string::<E>(prefix);

        // Pre-compute projective points to avoid repeated conversions
        let p_proj: E::G1 = self.p.into();
        let q_proj: E::G1 = self.q.into();

        // Check: A + tag * rho == P * h * a_p
        let a_proj: E::G1 = pi.a.into();
        let tag_proj: E::G1 = pi.tag.into();
        let left1_proj: E::G1 = a_proj + (tag_proj * rho);
        let right1_proj: E::G1 = (p_proj * h) * pi.a_p;
        let b1 = left1_proj.into_affine() == right1_proj.into_affine();

        // Check: B + cm * rho == P * a_p + Q * r_p
        let b_proj: E::G1 = pi.b.into();
        let cm_proj: E::G1 = cm.into();
        let left2_proj: E::G1 = b_proj + (cm_proj * rho);
        let right2_proj: E::G1 = (p_proj * pi.a_p) + (q_proj * pi.r_p);
        let b2 = left2_proj.into_affine() == right2_proj.into_affine();

        b1 && b2
    }
}

/// Proof structure for TagDL
pub struct TagDLProof<E: Pairing> {
    pub tag: E::G1Affine,
    pub b: E::G1Affine,
    pub a: E::G1Affine,
    pub a_p: E::ScalarField,
    pub r_p: E::ScalarField,
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Bn254;
    use ark_ec::AffineRepr;
    use ark_ff::UniformRand;
    use ark_std::rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn test_tag_dl() {
        // Test based on Java code: TagDL.main()
        let mut rng = StdRng::seed_from_u64(42);

        // Create random generators
        let p = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
        let q = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();

        let tag_dl = TagDL::<Bn254>::new(p, q);

        // Generate random secret key and randomness
        let sk = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
        let r = <Bn254 as Pairing>::ScalarField::rand(&mut rng);

        // Generate tag and proof
        let pi = tag_dl.tag_gen("www", sk, r, &mut rng);
        let cm = (p.into_group() * sk + q.into_group() * r).into_affine();

        // Verify proof
        let verified = tag_dl.verify(cm, &pi, "www");
        assert!(verified, "TagDL verification failed!");
    }
}
