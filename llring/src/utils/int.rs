use ark_ec::pairing::Pairing;

/// Integer utility functions
pub struct IntUtils;

impl IntUtils {
    /// Decompose a number into bits
    pub fn decompose_bits<E: Pairing>(value: u64, size: usize) -> Vec<E::ScalarField> {
        (0..size)
            .map(|i| E::ScalarField::from((value >> i) & 1))
            .collect()
    }

    /// Inner product of two vectors modulo field order
    pub fn inner_prod<E: Pairing>(a: &[E::ScalarField], b: &[E::ScalarField]) -> E::ScalarField {
        assert_eq!(a.len(), b.len());
        a.iter().zip(b.iter()).map(|(ai, bi)| *ai * *bi).sum()
    }

    /// Sum of vector elements
    pub fn sum<E: Pairing>(v: &[E::ScalarField]) -> E::ScalarField {
        v.iter().sum()
    }

    /// Vector addition
    pub fn vec_add<E: Pairing>(a: &[E::ScalarField], b: &[E::ScalarField]) -> Vec<E::ScalarField> {
        assert_eq!(a.len(), b.len());
        a.iter().zip(b.iter()).map(|(ai, bi)| *ai + *bi).collect()
    }

    /// Vector subtraction
    pub fn vec_sub<E: Pairing>(a: &[E::ScalarField], b: &[E::ScalarField]) -> Vec<E::ScalarField> {
        assert_eq!(a.len(), b.len());
        a.iter().zip(b.iter()).map(|(ai, bi)| *ai - *bi).collect()
    }

    /// Vector element-wise multiplication
    pub fn vec_mul<E: Pairing>(a: &[E::ScalarField], b: &[E::ScalarField]) -> Vec<E::ScalarField> {
        assert_eq!(a.len(), b.len());
        a.iter().zip(b.iter()).map(|(ai, bi)| *ai * *bi).collect()
    }

    /// Scalar vector multiplication
    pub fn scalar_vec_mul<E: Pairing>(
        v: &[E::ScalarField],
        scalar: E::ScalarField,
    ) -> Vec<E::ScalarField> {
        v.iter().map(|vi| *vi * scalar).collect()
    }

    /// Vector negation
    pub fn vec_neg<E: Pairing>(v: &[E::ScalarField]) -> Vec<E::ScalarField>
    where
        E::ScalarField: ark_ff::Field,
    {
        v.iter().map(|vi| -*vi).collect()
    }

    /// Count number of ones in a number
    pub fn count_ones(n: u32) -> u32 {
        n.count_ones()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Bn254;
    use ark_ec::pairing::Pairing;

    #[test]
    fn test_inner_prod() {
        let a = vec![
            <Bn254 as Pairing>::ScalarField::from(2u64),
            <Bn254 as Pairing>::ScalarField::from(3u64),
        ];
        let b = vec![
            <Bn254 as Pairing>::ScalarField::from(4u64),
            <Bn254 as Pairing>::ScalarField::from(5u64),
        ];
        let result = IntUtils::inner_prod::<Bn254>(&a, &b);
        assert_eq!(result, <Bn254 as Pairing>::ScalarField::from(23u64)); // 2*4 + 3*5 = 23
    }
}
