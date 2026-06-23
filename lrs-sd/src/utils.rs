use ark_ec::{pairing::Pairing, CurveGroup, VariableBaseMSM};
use ark_ff::{batch_inversion, BigInteger, FftField, PrimeField};
use ark_poly::{
    univariate::{DenseOrSparsePolynomial, DensePolynomial},
    DenseUVPolynomial, EvaluationDomain, Evaluations, Radix2EvaluationDomain,
};
use rand::RngCore;
use rayon::prelude::*;

#[derive(Clone, Debug)]
pub struct TauDomainEvals<F: FftField> {
    pub n_inv: F,
    pub tau_inv: F,
    pub zh_at_tau: F,
    pub zh_at_tau_inv: F,
    pub li_at_tau: Vec<F>,
}

pub fn compute_tau_domain_evals<F: FftField>(n: usize, tau: &F) -> TauDomainEvals<F> {
    let domain = Radix2EvaluationDomain::<F>::new(n).unwrap();
    let n_inv = F::from(n as u64)
        .inverse()
        .expect("domain size should be invertible");
    let tau_inv = tau.inverse().expect("tau should be non-zero");

    let omega_powers: Vec<F> = (0..n).map(|i| domain.element(i)).collect();
    let mut tau_minus_omega: Vec<F> = omega_powers.iter().map(|omega_i| *tau - *omega_i).collect();
    batch_inversion(&mut tau_minus_omega);

    let zh_at_tau = tau.pow([n as u64]) - F::one();
    let zh_at_tau_inv = zh_at_tau
        .inverse()
        .expect("Z_H(tau) should be non-zero for tau outside the domain");

    let li_at_tau = omega_powers
        .iter()
        .zip(tau_minus_omega.iter())
        .map(|(omega_i, inv_tau_minus_omega_i)| {
            *omega_i * n_inv * zh_at_tau * *inv_tau_minus_omega_i
        })
        .collect();

    TauDomainEvals {
        n_inv,
        tau_inv,
        zh_at_tau,
        zh_at_tau_inv,
        li_at_tau,
    }
}

pub fn radix2_vanishing_eval<F: FftField>(n: usize, point: &F) -> F {
    point.pow([n as u64]) - F::one()
}

pub fn first_lagrange_eval_on_radix2_domain<F: FftField>(n: usize, point: &F) -> F {
    if point.is_one() {
        return F::one();
    }

    let n_inv = F::from(n as u64)
        .inverse()
        .expect("domain size should be invertible");
    let denominator = *point - F::one();
    let denominator_inv = denominator
        .inverse()
        .expect("zeta != 1 branch should have invertible denominator");

    radix2_vanishing_eval(n, point) * n_inv * denominator_inv
}

pub fn batch_mul_g1_affine<E: Pairing>(
    base: E::G1Affine,
    scalars: &[E::ScalarField],
) -> Vec<E::G1Affine> {
    if scalars.is_empty() {
        return Vec::new();
    }
    let projective: Vec<E::G1> = scalars.par_iter().map(|scalar| base * *scalar).collect();
    E::G1::normalize_batch(&projective)
}

pub fn batch_mul_g1_affine_serial<E: Pairing>(
    base: E::G1Affine,
    scalars: &[E::ScalarField],
) -> Vec<E::G1Affine> {
    if scalars.is_empty() {
        return Vec::new();
    }
    let projective: Vec<E::G1> = scalars.iter().map(|scalar| base * *scalar).collect();
    E::G1::normalize_batch(&projective)
}

pub fn batch_mul_g2_affine<E: Pairing>(
    base: E::G2Affine,
    scalars: &[E::ScalarField],
) -> Vec<E::G2Affine> {
    if scalars.is_empty() {
        return Vec::new();
    }
    let projective: Vec<E::G2> = scalars.par_iter().map(|scalar| base * *scalar).collect();
    E::G2::normalize_batch(&projective)
}

pub fn compute_witness_vector<F: PrimeField>(vector: Vec<F>, max_range: usize) -> Vec<F> {
    let mut result = Vec::new();

    // First element goes directly at the start
    result.push(vector[0]);

    // Process each subsequent element
    for i in 1..vector.len() {
        let next_elem = vector[i];
        let bits = next_elem.into_bigint().to_bits_be();
        let bits = &bits[bits.len() - max_range..];

        // println!("[within_range] cur elem: {:?}", next_elem);

        // println!("[within_range] cur bit: {:?}", bits);

        // Use the previous accumulated value instead of starting from the first bit
        let mut acc = F::from(bits[0] as u64);
        result.push(acc);

        // Build up the number bit by bit
        for &bit in &bits[1..] {
            acc = acc + acc + F::from(bit as u64); // acc = acc * 2 + bit
            result.push(acc);
        }
    }

    // Finally, add the bit representation that accumulates to the first element
    let first_elem = vector[0];
    let bits = first_elem.into_bigint().to_bits_be();
    let bits = &bits[bits.len() - max_range..];

    // Similarly update the final accumulation for the first element
    let mut acc = F::from(bits[0] as u64);
    result.push(acc);

    for &bit in &bits[1..bits.len() - 1] {
        acc = acc + acc + F::from(bit as u64);
        result.push(acc);
    }
    acc = acc + acc + F::from(bits[bits.len() - 1] as u64);
    result[0] = acc;

    result
}

pub fn low_degree_encoding<F: PrimeField>(
    vector: &Vec<F>,
    domain: Radix2EvaluationDomain<F>,
) -> DensePolynomial<F> {
    let coeff = domain.ifft(&vector[..]);
    DensePolynomial::from_coefficients_vec(coeff)
}

pub fn randomized_low_degree_encoding<F: PrimeField, R: RngCore>(
    rng: &mut R,
    vector: Vec<F>,
    domain: Radix2EvaluationDomain<F>,
    num_blinder: usize,
) -> DensePolynomial<F> {
    let coeff = domain.ifft(&vector[..]);
    let witness_polynomial = DensePolynomial::from_coefficients_vec(coeff);
    let blinder_polynomial = construct_blinder_polynomial::<F, R>(rng, num_blinder);

    witness_polynomial + blinder_polynomial.mul_by_vanishing_poly(domain)
}

fn construct_blinder_polynomial<F: PrimeField, R: RngCore>(
    rng: &mut R,
    num_blinder: usize,
) -> DensePolynomial<F> {
    let coefficients: Vec<F> = (0..num_blinder)
        .map(|_| F::rand(rng)) // Random field elements
        .collect();

    // Return the polynomial constructed from the coefficients
    DensePolynomial::from_coefficients_vec(coefficients)
}

pub fn compute_variable_scaled_polynomial<F: PrimeField>(
    p: &DensePolynomial<F>,
    w: F,
) -> DensePolynomial<F> {
    let mut w_pow = F::one();
    let q_coeffs: Vec<F> = p
        .coeffs
        .iter()
        .map(|coeff| {
            let scaled_coeff = *coeff * w_pow;
            w_pow *= w;
            scaled_coeff
        })
        .collect();
    DensePolynomial::from_coefficients_vec(q_coeffs)
}

pub fn kzg_commit<E: Pairing>(
    commitment_key: &Vec<E::G1Affine>,
    polynomial: &DensePolynomial<E::ScalarField>,
) -> E::G1Affine {
    let poly_len = polynomial.coeffs.len();
    // println!("poly degree {}, srs g1 degree {}", poly_len-1, commitment_key.len()-1);
    let commitment =
        <E as Pairing>::G1::msm(&commitment_key[..poly_len], &polynomial.coeffs).unwrap();
    commitment.into_affine()
}

pub fn kzg_commit_g2<E: Pairing>(
    commitment_key: &Vec<E::G2Affine>,
    polynomial: &DensePolynomial<E::ScalarField>,
) -> E::G2Affine {
    let poly_len = polynomial.coeffs.len();
    // println!("poly degree {}, srs g2 degree {}", poly_len-1, commitment_key.len()-1);
    let commitment = <E>::G2::msm(&commitment_key[..poly_len], &polynomial.coeffs).unwrap();
    commitment.into_affine()
}

pub fn compute_all_lagrange_polynomials<F: PrimeField>(
    domain: Radix2EvaluationDomain<F>,
) -> Vec<DensePolynomial<F>> {
    let n = domain.size();
    let omega = domain.group_gen;

    let n_inv = F::from(n as u64)
        .inverse()
        .expect("n should be invertible in the field");

    let mut omega_powers = Vec::with_capacity(n);
    {
        let mut cur = F::one();
        for _ in 0..n {
            omega_powers.push(cur);
            cur *= omega;
        }
    }

    let vanishing_poly = domain.vanishing_polynomial();

    let mut lagrange_polynomials = Vec::with_capacity(n);

    for i in 0..n {
        let divisor = DenseOrSparsePolynomial::from(DensePolynomial::from_coefficients_vec(vec![
            -omega_powers[i],
            F::one(),
        ]));
        let multiplier = omega_powers[i] * n_inv;
        let divident = DenseOrSparsePolynomial::from(&vanishing_poly * multiplier);

        let (quotient, _r) = divident.divide_with_q_and_r(&divisor).unwrap();

        // println!("the coeffs of r is : {:?}", r.coeffs);

        lagrange_polynomials.push(quotient);
    }
    lagrange_polynomials
}

// 1 at omega^i and 0 elsewhere on domain {omega^i}_{i \in [n]}
pub fn lagrange_poly<F: FftField>(n: usize, i: usize) -> DensePolynomial<F> {
    debug_assert!(i < n);
    //todo: check n is a power of 2
    let mut evals = vec![];
    for j in 0..n {
        let l_of_x: u64 = if i == j { 1 } else { 0 };
        evals.push(F::from(l_of_x));
    }

    //powers of nth root of unity
    let domain = Radix2EvaluationDomain::<F>::new(n).unwrap();
    let eval_form = Evaluations::from_vec_and_domain(evals, domain);
    //interpolated polynomial over the n points
    eval_form.interpolate()
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bn254::Fr;
    use ark_poly::Polynomial;
    use ark_std::{One, Zero};

    #[test]
    fn test_lagrange_polynomials() {
        // Create a small domain of size 8 for testing
        let domain_size = 8;
        let domain = Radix2EvaluationDomain::<Fr>::new(domain_size)
            .expect("should be able to create domain");

        // Compute all Lagrange polynomials
        let lagrange_polys = compute_all_lagrange_polynomials(domain);

        // Get domain elements (?^i)
        let domain_elements: Vec<Fr> = (0..domain_size).map(|i| domain.element(i)).collect();

        // Test 1: Each polynomial should evaluate to 1 at its point and 0 at others
        for i in 0..domain_size {
            for j in 0..domain_size {
                let eval = lagrange_polys[i].evaluate(&domain_elements[j]);
                if i == j {
                    assert_eq!(eval, Fr::one(), "L_{i}(?^i) should be 1 for i={}", i);
                } else {
                    assert_eq!(
                        eval,
                        Fr::zero(),
                        "L_{i}(?^j) should be 0 for i={}, j={}",
                        i,
                        j
                    );
                }
            }
        }

        // Test 2: Sum of all Lagrange polynomials should equal 1 at any point
        let random_point = Fr::from(1234u64); // Any random point
        let sum = lagrange_polys
            .iter()
            .map(|poly| poly.evaluate(&random_point))
            .sum::<Fr>();
        assert_eq!(
            sum,
            Fr::one(),
            "Sum of all Lagrange polynomials should equal 1"
        );
    }
}
