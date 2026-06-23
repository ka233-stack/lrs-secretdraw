use crate::error::Error;
use crate::kzg;
use ark_ec::{pairing::Pairing, PrimeGroup, ScalarMul};
use ark_std::{rand::RngCore, One, UniformRand};
use std::cmp::max;

pub fn universal_setup<E: Pairing, R: RngCore>(
    rng: &mut R,
    g1_max_degree: usize,
    g2_max_degree: usize,
) -> Result<kzg::PowersOfTau<E>, Error> {
    let beta = E::ScalarField::rand(rng);
    let g = E::G1::generator();
    let h = E::G2::generator();

    let max_degree = max(g1_max_degree, g2_max_degree);

    // Pre-allocate powers to avoid repeated reallocations.
    let mut powers_of_beta = Vec::with_capacity(max_degree + 301);
    powers_of_beta.push(E::ScalarField::one());

    let mut cur = beta;
    for _ in 0..max_degree + 300 {
        powers_of_beta.push(cur);
        cur *= beta;
    }

    // Use batch scalar multiplication for the setup powers.
    let powers_of_g: Vec<<E>::G1Affine> = g.batch_mul(&powers_of_beta[0..g1_max_degree + 1]);
    let powers_of_h: Vec<<E>::G2Affine> = h.batch_mul(&powers_of_beta[0..g2_max_degree + 1]);

    Ok(kzg::PowersOfTau {
        powers_of_g,
        powers_of_h,
    })
}

pub fn universal_setup_with_tau<E: Pairing, R: RngCore>(
    rng: &mut R,
    g1_max_degree: usize,
    g2_max_degree: usize,
) -> Result<(kzg::PowersOfTau<E>, E::ScalarField), Error> {
    let beta = E::ScalarField::rand(rng);
    let g = E::G1::generator();
    let h = E::G2::generator();

    let max_degree = max(g1_max_degree, g2_max_degree);

    // Pre-allocate powers to avoid repeated reallocations.
    let mut powers_of_beta = Vec::with_capacity(max_degree + 301);
    powers_of_beta.push(E::ScalarField::one());

    let mut cur = beta;
    for _ in 0..max_degree + 300 {
        powers_of_beta.push(cur);
        cur *= beta;
    }

    // Use batch scalar multiplication for the setup powers.
    let powers_of_g: Vec<<E>::G1Affine> = g.batch_mul(&powers_of_beta[0..g1_max_degree + 1]);
    let powers_of_h: Vec<<E>::G2Affine> = h.batch_mul(&powers_of_beta[0..g2_max_degree + 1]);

    Ok((
        kzg::PowersOfTau {
            powers_of_g,
            powers_of_h,
        },
        beta,
    ))
}
