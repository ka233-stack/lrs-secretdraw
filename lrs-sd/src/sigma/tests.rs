use crate::kzg::PowersOfTau;
use crate::sigma::prover::SigmaProver;
use crate::sigma::verifier::SigmaVerifier;
use ark_bn254::Bn254;
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, PrimeGroup};
use ark_std::{test_rng, UniformRand};

#[test]
fn test_sigma_protocol() {
    let mut rng = test_rng();

    let srs = PowersOfTau::<Bn254> {
        powers_of_g: vec![],
        powers_of_h: vec![],
    };

    let alpha = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
    let r = <Bn254 as Pairing>::ScalarField::rand(&mut rng);
    let eta = <Bn254 as Pairing>::ScalarField::rand(&mut rng);

    let g = <Bn254 as Pairing>::G1::generator();

    let cm_alpha = (g * alpha).into_affine();
    let cm_r = (g * r).into_affine();
    let cm_alpha_r = (g * (alpha * r)).into_affine();

    let cm_l1 = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
    let cm_eta_l1 = (cm_l1.into_group() * eta).into_affine();

    let s = <Bn254 as Pairing>::G1::rand(&mut rng).into_affine();
    let v = (s.into_group() * r - cm_alpha_r.into_group() * eta).into_affine();

    let proof = SigmaProver::prove::<Bn254, _>(
        &mut rng,
        &srs,
        &s,
        &v,
        &cm_alpha,
        &cm_r,
        &cm_alpha_r,
        &cm_l1,
        &cm_eta_l1,
        &alpha,
        &r,
        &eta,
    );

    let result = SigmaVerifier::verify::<Bn254>(
        &s,
        &v,
        &cm_alpha,
        &cm_r,
        &cm_alpha_r,
        &cm_l1,
        &cm_eta_l1,
        &proof,
    );

    assert!(result, "Sigma protocol verification failed");
}
