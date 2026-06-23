use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup};
use ark_ff::PrimeField;
use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
use ark_std::{rand::RngCore, UniformRand};
use blake2::Blake2s;
use digest::{consts::U32, Digest};

#[derive(CanonicalSerialize, CanonicalDeserialize, Clone, Debug)]
pub struct DLEQProof<E: Pairing> {
    pub a1: E::G1Affine,
    pub a2: E::G1Affine,
    pub z: E::ScalarField,
}

impl<E: Pairing> DLEQProof<E> {
    fn compute_challenge(
        r_base: &E::G1Affine,
        dk: &E::G1Affine,
        h: &E::G1Affine,
        l: &E::G1Affine,
        a1: &E::G1Affine,
        a2: &E::G1Affine,
    ) -> E::ScalarField {
        let mut hasher = Blake2s::<U32>::new();

        let mut bytes = Vec::new();
        r_base.serialize_uncompressed(&mut bytes).unwrap();
        dk.serialize_uncompressed(&mut bytes).unwrap();
        h.serialize_uncompressed(&mut bytes).unwrap();
        l.serialize_uncompressed(&mut bytes).unwrap();
        a1.serialize_uncompressed(&mut bytes).unwrap();
        a2.serialize_uncompressed(&mut bytes).unwrap();

        hasher.update(&bytes);
        let hash = hasher.finalize();
        E::ScalarField::from_be_bytes_mod_order(&hash)
    }

    pub fn new<R: RngCore>(
        r_base: E::G1Affine,
        dk: E::G1Affine,
        h: E::G1Affine,
        l: E::G1Affine,
        sk: E::ScalarField,
        rng: &mut R,
    ) -> Self {
        let w = E::ScalarField::rand(rng);
        let a1 = (r_base * w).into_affine();
        let a2 = (h * w).into_affine();
        let e = Self::compute_challenge(&r_base, &dk, &h, &l, &a1, &a2);

        Self {
            a1,
            a2,
            z: w + e * sk,
        }
    }

    pub fn verify(
        &self,
        r_base: E::G1Affine,
        dk: E::G1Affine,
        h: E::G1Affine,
        l: E::G1Affine,
    ) -> bool {
        let e = Self::compute_challenge(&r_base, &dk, &h, &l, &self.a1, &self.a2);

        let lhs1 = r_base * self.z;
        let rhs1 = self.a1.into_group() + dk.into_group() * e;
        if lhs1 != rhs1 {
            return false;
        }

        let lhs2 = h * self.z;
        let rhs2 = self.a2.into_group() + l.into_group() * e;
        lhs2 == rhs2
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Bn254;
    use ark_std::{test_rng, UniformRand};
    use std::time::Instant;

    #[test]
    fn test_dleq_proof() {
        let rng = &mut test_rng();
        let r_base = <Bn254 as Pairing>::G1Affine::rand(rng);
        let h = <Bn254 as Pairing>::G1Affine::rand(rng);
        let sk = <Bn254 as Pairing>::ScalarField::rand(rng);
        let dk = (r_base * sk).into_affine();
        let l = (h * sk).into_affine();

        let prove_start = Instant::now();
        let proof = DLEQProof::<Bn254>::new(r_base, dk, h, l, sk, rng);
        let prove_duration = prove_start.elapsed();
        let prove_ms = prove_duration.as_nanos() as f64 / 1_000_000.0;
        println!("prove: {:.4} ms", prove_ms);

        let verify_start = Instant::now();
        let result = proof.verify(r_base, dk, h, l);
        let verify_duration = verify_start.elapsed();
        let verify_ms = verify_duration.as_nanos() as f64 / 1_000_000.0;
        println!("verify: {:.4} ms", verify_ms);

        assert!(result);
    }
}
