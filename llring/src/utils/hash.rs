use ark_ec::pairing::Pairing;
use ark_ff::{BigInteger, PrimeField, Zero};
use ark_serialize::CanonicalSerialize;
use ark_std::vec::Vec;
use sha3::{Digest, Keccak256};

/// Hash utilities using Keccak-256
pub struct HashUtils;

impl HashUtils {
    /// Hash a string to a field element
    pub fn hash_string<E: Pairing>(s: &str) -> E::ScalarField {
        let mut hasher = Keccak256::new();
        hasher.update(s.as_bytes());
        let result = hasher.finalize();
        E::ScalarField::from_be_bytes_mod_order(&result)
    }

    /// Hash field elements to a field element
    pub fn hash_fields<E: Pairing>(fields: &[E::ScalarField]) -> E::ScalarField {
        if fields.is_empty() {
            return E::ScalarField::zero();
        }

        let mut hasher = Keccak256::new();
        for field in fields {
            let bytes = field.into_bigint().to_bytes_be();
            hasher.update(&bytes);
        }
        let result = hasher.finalize();
        E::ScalarField::from_be_bytes_mod_order(&result)
    }

    /// Hash G1 points to a field element
    pub fn hash_g1_points<E: Pairing>(points: &[E::G1Affine]) -> E::ScalarField
    where
        E::G1Affine: CanonicalSerialize,
    {
        if points.is_empty() {
            return E::ScalarField::zero();
        }

        let mut hasher = Keccak256::new();
        for point in points {
            let mut bytes = Vec::new();
            point.serialize_compressed(&mut bytes).unwrap();
            hasher.update(&bytes);
        }
        let result = hasher.finalize();
        E::ScalarField::from_be_bytes_mod_order(&result)
    }

    /// Hash G2 points to a field element
    pub fn hash_g2_points<E: Pairing>(points: &[E::G2Affine]) -> E::ScalarField
    where
        E::G2Affine: CanonicalSerialize,
    {
        if points.is_empty() {
            return E::ScalarField::zero();
        }

        let mut hasher = Keccak256::new();
        for point in points {
            let mut bytes = Vec::new();
            point.serialize_compressed(&mut bytes).unwrap();
            hasher.update(&bytes);
        }
        let result = hasher.finalize();
        E::ScalarField::from_be_bytes_mod_order(&result)
    }

    /// Hash GT elements to a field element
    pub fn hash_gt_elements<E: Pairing>(elements: &[E::TargetField]) -> E::ScalarField
    where
        E::TargetField: CanonicalSerialize,
    {
        if elements.is_empty() {
            return E::ScalarField::zero();
        }

        let mut hasher = Keccak256::new();
        for element in elements {
            let mut bytes = Vec::new();
            element.serialize_compressed(&mut bytes).unwrap();
            hasher.update(&bytes);
        }
        let result = hasher.finalize();
        E::ScalarField::from_be_bytes_mod_order(&result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Bn254;

    #[test]
    fn test_hash_string() {
        let h1 = HashUtils::hash_string::<Bn254>("test");
        let h2 = HashUtils::hash_string::<Bn254>("test");
        assert_eq!(h1, h2);
    }
}
