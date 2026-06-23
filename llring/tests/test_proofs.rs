//! Integration tests for Bulletproofs and Dory implementations
//! Based on Java test code

use ark_bn254::Bn254;
use ark_ec::{pairing::Pairing, CurveGroup};
use ark_ff::{Field, UniformRand};
use ark_std::rand::{rngs::StdRng, SeedableRng};
use ark_std::Zero;
use llring::ring_signature::{dory_zk, segregated_bulletproofs};
use llring::utils::IntUtils;

#[test]
fn test_segregated_bulletproofs() {
    // Test based on Java code: SegregatedBulletproofs.main()
    let size = 16;
    let mut rng = StdRng::seed_from_u64(42);

    // Create instance with random generators (like Java: new SegregatedBulletproofs(size))
    let bp = segregated_bulletproofs::SegregatedBulletproofs::<Bn254>::new_with_random_generators(
        size, &mut rng,
    );

    // Prepare test vectors like Java code
    let z = <Bn254 as Pairing>::ScalarField::from(9u64);
    let y = <Bn254 as Pairing>::ScalarField::from(2u64);

    let mut t = vec![<Bn254 as Pairing>::ScalarField::ONE; size];
    let mut t1 = vec![<Bn254 as Pairing>::ScalarField::zero(); size];
    t[0] = <Bn254 as Pairing>::ScalarField::zero();
    t1[0] = -<Bn254 as Pairing>::ScalarField::ONE;

    // Transform vectors as in Java
    for i in 0..size {
        t[i] = t[i] - z;
        let y_pow_i = y.pow(&[i as u64, 0, 0, 0]);
        t1[i] = ((t1[i] + z) * y_pow_i) + (z * z);
    }

    // Generate proof
    let (w1, w2, pi) = bp.prove(&t, &t1, &mut rng);

    println!("Generated proof with inner product: {:?}", pi.p);

    // Verify proof
    let verified = bp.verify(w1, w2, &pi);
    println!("Proof verification: {}", verified);

    assert!(verified, "SegregatedBulletproofs verification failed!");

    // Verify inner product matches
    let expected_p = IntUtils::inner_prod::<Bn254>(&t, &t1);
    assert_eq!(pi.p, expected_p, "Inner product mismatch");
}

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
    let mut dory =
        dory_zk::DoryZK::<Bn254>::new(size, q_t, &mut rng).expect("Failed to create DoryZK");

    // Pre-process
    dory.pre_process();

    // Generate random G1 and G2 vectors (like Java test)
    let mut g1s = Vec::new();
    let mut g2s = Vec::new();
    for _ in 0..size {
        g1s.push(<Bn254 as Pairing>::G1::rand(&mut rng).into_affine());
        g2s.push(<Bn254 as Pairing>::G2::rand(&mut rng).into_affine());
    }

    // Generate proof
    let (c, d1, d2, pi) = dory.prove(&g1s, &g2s, &mut rng);

    // Verify proof
    let verified = dory.verify(c, d1, d2, &pi);
    println!("Dory ZK proof verification: {}", verified);

    assert!(verified, "Dory ZK verification failed!");
}
