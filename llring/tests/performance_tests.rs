//! Smoke performance tests for LLRing-DL and LLRing-P.

use ark_bn254::Bn254;
use ark_ec::{pairing::Pairing, AffineRepr};
use ark_ff::UniformRand;
use ark_serialize::CanonicalSerialize;
use ark_std::rand::{rngs::StdRng, SeedableRng};
use ark_std::vec::Vec;
use llring::ring_signature::{llring_dl, llring_p};
use std::time::Instant;

const MESSAGE: &str = "123";
// LLRing-DL Performance Tests

#[test]
fn test_llring_dl_perf_size() {
    let ring_size = 32;
    let mut rng = StdRng::seed_from_u64(42);
    let ring = llring_dl::LLRingDL::<Bn254>::new(ring_size, &mut rng);
    let signer_index = ring_size / 2;

    let sign_start = Instant::now();
    let sig = ring.sign(MESSAGE, signer_index, &mut rng);
    let sign_duration = sign_start.elapsed();

    let verify_start = Instant::now();
    let verify_result = ring.single_multi_verify(MESSAGE, &sig);
    let verify_duration = verify_start.elapsed();

    assert!(verify_result, "LLRing-DL verification failed for size 32");
    println!(
        "LLRing-DL size {}: Sign={:.4}ms, Verify={:.4}ms",
        ring_size,
        sign_duration.as_secs_f64() * 1000.0,
        verify_duration.as_secs_f64() * 1000.0
    );
}

// LLRing-P Performance Tests

#[test]
fn test_llring_p_perf() {
    let ring_size = 32;
    let mut rng = StdRng::seed_from_u64(42);
    let mut ring = llring_p::LLRingP::<Bn254>::new(ring_size, &mut rng);
    let signer_index = ring_size / 2;

    let sign_start = Instant::now();
    let sig = ring.sign(MESSAGE, signer_index, &mut rng);
    let sign_duration = sign_start.elapsed();

    let verify_start = Instant::now();
    let verify_result = ring.verify(MESSAGE, &sig);
    let verify_duration = verify_start.elapsed();

    assert!(
        verify_result,
        "LLRing-P verification failed for size {}",
        ring_size
    );
    println!(
        "LLRing-P size {}: Sign={:.4}ms, Verify={:.4}ms",
        ring_size,
        sign_duration.as_secs_f64() * 1000.0,
        verify_duration.as_secs_f64() * 1000.0
    );
}

// BN254 Element Size Tests

#[test]
fn test_bn254_compressed_sizes() {
    let mut rng = StdRng::seed_from_u64(42);

    // Generate sample elements
    let g1_point = <Bn254 as Pairing>::G1Affine::generator();
    let g2_point = <Bn254 as Pairing>::G2Affine::generator();
    let scalar = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
    let gt_element = Bn254::pairing(g1_point, g2_point).0;

    // Measure compressed sizes
    let mut g1_bytes = Vec::new();
    g1_point.serialize_compressed(&mut g1_bytes).unwrap();
    let g1_compressed = g1_bytes.len();

    let mut g2_bytes = Vec::new();
    g2_point.serialize_compressed(&mut g2_bytes).unwrap();
    let g2_compressed = g2_bytes.len();

    let mut scalar_bytes = Vec::new();
    scalar.serialize_compressed(&mut scalar_bytes).unwrap();
    let scalar_compressed = scalar_bytes.len();

    let mut gt_bytes_compressed = Vec::new();
    gt_element
        .serialize_compressed(&mut gt_bytes_compressed)
        .unwrap();
    let gt_compressed = gt_bytes_compressed.len();

    // Measure uncompressed sizes for comparison
    let mut g1_bytes_uncompressed = Vec::new();
    g1_point
        .serialize_uncompressed(&mut g1_bytes_uncompressed)
        .unwrap();
    let g1_uncompressed = g1_bytes_uncompressed.len();

    let mut g2_bytes_uncompressed = Vec::new();
    g2_point
        .serialize_uncompressed(&mut g2_bytes_uncompressed)
        .unwrap();
    let g2_uncompressed = g2_bytes_uncompressed.len();

    let mut scalar_bytes_uncompressed = Vec::new();
    scalar
        .serialize_uncompressed(&mut scalar_bytes_uncompressed)
        .unwrap();
    let scalar_uncompressed = scalar_bytes_uncompressed.len();

    let mut gt_bytes_uncompressed = Vec::new();
    gt_element
        .serialize_uncompressed(&mut gt_bytes_uncompressed)
        .unwrap();
    let gt_uncompressed = gt_bytes_uncompressed.len();

    // Print results
    println!("\n=== BN254 element sizes (compressed vs uncompressed) ===");
    println!("G1 point (G1Affine):");
    println!(
        "  compressed: {} bytes, uncompressed: {} bytes",
        g1_compressed, g1_uncompressed
    );
    println!("G2 point (G2Affine):");
    println!(
        "  compressed: {} bytes, uncompressed: {} bytes",
        g2_compressed, g2_uncompressed
    );
    println!("Scalar field (ScalarField/Fr):");
    println!(
        "  compressed: {} bytes, uncompressed: {} bytes",
        scalar_compressed, scalar_uncompressed
    );
    println!("Target field (TargetField/GT):");
    println!(
        "  compressed: {} bytes, uncompressed: {} bytes",
        gt_compressed, gt_uncompressed
    );
    println!("=======================================================\n");
}
