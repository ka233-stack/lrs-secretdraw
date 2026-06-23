#[cfg(test)]
mod tests {
    use ark_bn254::{Bn254, Fr, G1Affine, G2Affine};
    use ark_ec::{pairing::Pairing, CurveGroup};
    use ark_serialize::{CanonicalDeserialize, CanonicalSerialize};
    use ark_std::{test_rng, UniformRand};

    /// Checks serialized BN254 element sizes.
    #[test]
    fn test_bn254_element_sizes() {
        let mut rng = test_rng();

        // Scalar field elements are 32 bytes in uncompressed form.
        let scalar = Fr::rand(&mut rng);
        let mut scalar_bytes = Vec::new();
        scalar.serialize_uncompressed(&mut scalar_bytes).unwrap();
        println!(
            "Scalar field element (Fr) size: {} bytes",
            scalar_bytes.len()
        );
        assert_eq!(
            scalar_bytes.len(),
            32,
            "scalar field elements should be 32 bytes"
        );

        // G1 elements are 64 bytes in uncompressed form.
        let g1 = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
        let mut g1_bytes = Vec::new();
        g1.serialize_uncompressed(&mut g1_bytes).unwrap();
        println!("G1 element (uncompressed) size: {} bytes", g1_bytes.len());
        assert_eq!(
            g1_bytes.len(),
            64,
            "uncompressed G1 elements should be 64 bytes"
        );

        // G1 elements are 32 bytes in compressed form.
        let mut g1_compressed_bytes = Vec::new();
        g1.serialize_compressed(&mut g1_compressed_bytes).unwrap();
        println!(
            "G1 element (compressed) size: {} bytes",
            g1_compressed_bytes.len()
        );
        assert_eq!(
            g1_compressed_bytes.len(),
            32,
            "compressed G1 elements should be 32 bytes"
        );

        // G2 elements are 128 bytes in uncompressed form.
        let g2 = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();
        let mut g2_bytes = Vec::new();
        g2.serialize_uncompressed(&mut g2_bytes).unwrap();
        println!("G2 element (uncompressed) size: {} bytes", g2_bytes.len());
        assert_eq!(
            g2_bytes.len(),
            128,
            "uncompressed G2 elements should be 128 bytes"
        );

        // G2 elements are 64 bytes in compressed form.
        let mut g2_compressed_bytes = Vec::new();
        g2.serialize_compressed(&mut g2_compressed_bytes).unwrap();
        println!(
            "G2 element (compressed) size: {} bytes",
            g2_compressed_bytes.len()
        );
        assert_eq!(
            g2_compressed_bytes.len(),
            64,
            "compressed G2 elements should be 64 bytes"
        );

        // A target-group pairing result is 384 bytes in uncompressed form.
        let g1_point = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
        let g2_point = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();
        let pairing_result = Bn254::pairing(g1_point, g2_point);
        let mut gt_bytes = Vec::new();
        pairing_result
            .serialize_uncompressed(&mut gt_bytes)
            .unwrap();
        println!("Target group element (Gt) size: {} bytes", gt_bytes.len());
        assert_eq!(
            gt_bytes.len(),
            384,
            "target group elements should be 384 bytes"
        );

        println!("\nAll BN254 element size checks passed.");
        println!("\nBN254 element size summary:");
        println!("  - Scalar field (Fr): {} bytes", scalar_bytes.len());
        println!("  - G1 (compressed): {} bytes", g1_compressed_bytes.len());
        println!("  - G1 (uncompressed): {} bytes", g1_bytes.len());
        println!("  - G2 (compressed): {} bytes", g2_compressed_bytes.len());
        println!("  - G2 (uncompressed): {} bytes", g2_bytes.len());
        println!("  - Gt (pairing result): {} bytes", gt_bytes.len());
    }

    /// Checks serialization and deserialization round trips.
    #[test]
    fn test_serialization_roundtrip() {
        let mut rng = test_rng();

        let original_scalar = Fr::rand(&mut rng);
        let mut bytes = Vec::new();
        original_scalar.serialize_uncompressed(&mut bytes).unwrap();
        let deserialized_scalar = Fr::deserialize_uncompressed(&bytes[..]).unwrap();
        assert_eq!(
            original_scalar, deserialized_scalar,
            "scalar serialization round trip failed"
        );

        let original_g1 = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
        let mut bytes = Vec::new();
        original_g1.serialize_uncompressed(&mut bytes).unwrap();
        let deserialized_g1 = G1Affine::deserialize_uncompressed(&bytes[..]).unwrap();
        assert_eq!(
            original_g1, deserialized_g1,
            "G1 serialization round trip failed"
        );

        let original_g2 = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();
        let mut bytes = Vec::new();
        original_g2.serialize_uncompressed(&mut bytes).unwrap();
        let deserialized_g2 = G2Affine::deserialize_uncompressed(&bytes[..]).unwrap();
        assert_eq!(
            original_g2, deserialized_g2,
            "G2 serialization round trip failed"
        );

        println!("All serialization round-trip checks passed.");
    }

    /// Checks aggregate serialized sizes for multiple elements.
    #[test]
    fn test_multiple_elements_size() {
        let mut rng = test_rng();
        let n = 100;

        let scalars: Vec<Fr> = (0..n).map(|_| Fr::rand(&mut rng)).collect();
        let mut scalar_bytes = Vec::new();
        for scalar in &scalars {
            scalar.serialize_uncompressed(&mut scalar_bytes).unwrap();
        }
        println!(
            "{} scalar elements total size: {} bytes (average: {} bytes/element)",
            n,
            scalar_bytes.len(),
            scalar_bytes.len() / n
        );

        let g1_points: Vec<G1Affine> = (0..n)
            .map(|_| <Bn254 as Pairing>::G1::rand(&mut rng).into_affine())
            .collect();
        let mut g1_bytes = Vec::new();
        for point in &g1_points {
            point.serialize_uncompressed(&mut g1_bytes).unwrap();
        }
        println!(
            "{} G1 elements total size: {} bytes (average: {} bytes/element)",
            n,
            g1_bytes.len(),
            g1_bytes.len() / n
        );

        let g2_points: Vec<G2Affine> = (0..n)
            .map(|_| <Bn254 as Pairing>::G2::rand(&mut rng).into_affine())
            .collect();
        let mut g2_bytes = Vec::new();
        for point in &g2_points {
            point.serialize_uncompressed(&mut g2_bytes).unwrap();
        }
        println!(
            "{} G2 elements total size: {} bytes (average: {} bytes/element)",
            n,
            g2_bytes.len(),
            g2_bytes.len() / n
        );

        assert_eq!(scalar_bytes.len(), 32 * n, "incorrect scalar total size");
        assert_eq!(g1_bytes.len(), 64 * n, "incorrect G1 total size");
        assert_eq!(g2_bytes.len(), 128 * n, "incorrect G2 total size");
    }
}
