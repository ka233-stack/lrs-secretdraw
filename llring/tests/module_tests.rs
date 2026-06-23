//! Integration tests for all completed modules

use ark_bn254::Bn254;
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup};
use ark_ff::{Field, PrimeField, UniformRand};
use ark_std::rand::{rngs::StdRng, SeedableRng};
use ark_std::Zero;
use llring::ring_signature::{dory_zk, segregated_bulletproofs};
use llring::tag::{TagDL, TagP};
use llring::utils::IntUtils;

#[test]
fn test_tag_dl() {
    let mut rng = StdRng::seed_from_u64(42);
    let p = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
    let q = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
    let tag_dl = TagDL::<Bn254>::new(p, q);
    let sk = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
    let r = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
    let pi = tag_dl.tag_gen("www", sk, r, &mut rng);
    let cm = (p.into_group() * sk + q.into_group() * r).into_affine();
    assert!(tag_dl.verify(cm, &pi, "www"), "TagDL verification failed!");
}

#[test]
fn test_tag_p() {
    let mut rng = StdRng::seed_from_u64(42);
    let p = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
    let q = {
        let g1 = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
        let g2 = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();
        <Bn254 as Pairing>::pairing(g1, g2).0
    };
    let l = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();
    let tag_p = TagP::<Bn254>::new(p, q, l);
    let sk = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
    let r = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
    let pi = tag_p.tag_gen("www", &sk, &r, &mut rng);
    let cm = <Bn254 as Pairing>::pairing((p.into_group() * sk).into_affine(), l).0
        * q.pow(r.into_bigint());
    assert!(tag_p.verify(cm, &pi, "www"), "TagP verification failed!");
}

#[test]
fn test_segregated_bulletproofs() {
    let size = 16;
    let mut rng = StdRng::seed_from_u64(42);
    let bp = segregated_bulletproofs::SegregatedBulletproofs::<Bn254>::new_with_random_generators(
        size, &mut rng,
    );
    let z = <Bn254 as Pairing>::ScalarField::from(9u64);
    let y = <Bn254 as Pairing>::ScalarField::from(2u64);
    let mut t = vec![<Bn254 as Pairing>::ScalarField::ONE; size];
    let mut t1 = vec![<Bn254 as Pairing>::ScalarField::zero(); size];
    t[0] = <Bn254 as Pairing>::ScalarField::zero();
    t1[0] = -<Bn254 as Pairing>::ScalarField::ONE;
    let mut y_powers = Vec::new();
    y_powers.push(<Bn254 as Pairing>::ScalarField::ONE);
    for i in 1..size {
        y_powers.push(y_powers[i - 1] * y);
    }
    for i in 0..size {
        t[i] = t[i] - z;
        t1[i] = ((t1[i] + z) * y_powers[i]) + (z * z);
    }
    let (w1, w2, pi) = bp.prove(&t, &t1, &mut rng);
    assert!(
        bp.verify(w1, w2, &pi),
        "SegregatedBulletproofs verification failed!"
    );
    let expected_p = IntUtils::inner_prod::<Bn254>(&t, &t1);
    assert_eq!(pi.p, expected_p, "Inner product mismatch");
}

#[test]
fn test_dory_zk() {
    let size = 16;
    let mut rng = StdRng::seed_from_u64(42);
    let g1 = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
    let g2 = <Bn254 as Pairing>::G2::rand(&mut rng).into_affine();
    let q_t = <Bn254 as Pairing>::pairing(g1, g2).0;
    let mut dory =
        dory_zk::DoryZK::<Bn254>::new(size, q_t, &mut rng).expect("Failed to create DoryZK");
    dory.pre_process();
    let mut g1s = Vec::new();
    let mut g2s = Vec::new();
    for _ in 0..size {
        g1s.push(<Bn254 as Pairing>::G1::rand(&mut rng).into_affine());
        g2s.push(<Bn254 as Pairing>::G2::rand(&mut rng).into_affine());
    }
    let (c, d1, d2, pi) = dory.prove(&g1s, &g2s, &mut rng);
    assert!(dory.verify(c, d1, d2, &pi), "Dory ZK verification failed!");
}
