#[allow(non_snake_case)]
#[cfg(test)]
mod tests {
    use ark_bn254::{Bn254, Fr};
    use ark_ff::{One, Zero};
    use ark_std::{test_rng, UniformRand};
    use blake2::Blake2s;
    use digest::consts::U32;
    use rand::Rng;
    use rand_chacha::ChaChaRng;

    use crate::rng::SimpleHashFiatShamirRng;
    use crate::setup;
    use crate::sme::prover::SMEProver;
    use crate::sme::verifier::SMEVerifier;
    use crate::utils::compute_all_lagrange_polynomials;
    use ark_ec::{pairing::Pairing, CurveGroup, PrimeGroup};
    use ark_poly::univariate::DensePolynomial;
    use ark_poly::{DenseUVPolynomial, EvaluationDomain, Polynomial, Radix2EvaluationDomain};
    use ark_serialize::CanonicalSerialize;
    use std::time::Instant;

    type FS = SimpleHashFiatShamirRng<Blake2s<U32>, ChaChaRng>;

    fn blind_t_poly(
        t_poly: &DensePolynomial<Fr>,
        domain: Radix2EvaluationDomain<Fr>,
        rho_t1: Fr,
        rho_t2: Fr,
    ) -> DensePolynomial<Fr> {
        let zh_poly = DensePolynomial::from(domain.vanishing_polynomial());
        let mut coeffs = t_poly.coeffs.clone();
        coeffs.resize(zh_poly.coeffs.len() + 1, Fr::zero());
        for (i, coeff) in zh_poly.coeffs.iter().enumerate() {
            coeffs[i] += *coeff * rho_t1;
            coeffs[i + 1] += *coeff * rho_t2;
        }
        DensePolynomial::from_coefficients_vec(coeffs)
    }

    #[test]
    fn test_sme_argument() {
        let mut rng = test_rng();
        let sizes = [8usize, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096];
        let g1_max_degree = sizes[sizes.len() - 1] + 3;
        let g2_max_degree = sizes[sizes.len() - 1] + 1;
        let (large_srs, tau) =
            setup::universal_setup_with_tau::<Bn254, _>(&mut rng, g1_max_degree, g2_max_degree)
                .expect("setup should succeed");

        let non_zero = 4;
        for &N in &sizes {
            let mut srs = large_srs.clone();
            srs.powers_of_g.truncate(N + 3);
            srs.powers_of_h.truncate(N + 1);

            let mut t = vec![Fr::from(0u64); N];
            for i in 0..non_zero.min(N) {
                t[i] = Fr::rand(&mut rng);
            }

            let mut f = t.clone();
            for i in 1..non_zero.min(N) {
                if i + 1 < N {
                    let j = rng.gen_range((i + 1)..N);
                    f.swap(i, j);
                }
            }

            let t_precompute = Instant::now();
            let domain = Radix2EvaluationDomain::new(N).unwrap();
            let lagrange_polys = compute_all_lagrange_polynomials(domain);
            let (aux_P, aux_V) = crate::sme::precompute_with_tau(N, &srs, &tau, &lagrange_polys);
            let precompute_ms = t_precompute.elapsed().as_millis();

            let domain = Radix2EvaluationDomain::new(N).unwrap();
            let rho_t1 = Fr::rand(&mut rng);
            let rho_t2 = Fr::rand(&mut rng);
            let t_poly_base = crate::utils::low_degree_encoding::<Fr>(&t, domain);
            let t_poly = blind_t_poly(&t_poly_base, domain, rho_t1, rho_t2);
            let f_poly = crate::utils::low_degree_encoding::<Fr>(&f, domain);
            let cm_t = crate::utils::kzg_commit::<Bn254>(&srs.powers_of_g, &t_poly);
            let cm_f = crate::utils::kzg_commit_g2::<Bn254>(&srs.powers_of_h, &f_poly);
            let cm_t1 = (<<Bn254 as Pairing>::G1 as PrimeGroup>::generator() * t[0]).into_affine();

            let t_prove = Instant::now();
            let proof = SMEProver::<Bn254, FS>::prove_sme(
                &srs,
                &mut rng,
                N,
                &aux_P,
                &cm_t,
                &cm_t1,
                &cm_f,
                &t,
                &f,
                &t_poly,
                &f_poly,
                (rho_t1, rho_t2),
            );
            let prove_ms = t_prove.elapsed().as_millis();

            let mut proof_bytes = vec![];
            proof.serialize_uncompressed(&mut proof_bytes).unwrap();
            let total_size = proof_bytes.len();

            let g1_elements = 6;
            let g1_total_coordinates = g1_elements * 2;
            let g1_size_bytes = g1_elements * 64;
            let scalar_elements = 5;
            let scalar_size_bytes = scalar_elements * 32;

            let domain = Radix2EvaluationDomain::new(N).unwrap();
            let t_poly_base = crate::utils::low_degree_encoding::<Fr>(&t, domain);
            let t_poly = blind_t_poly(&t_poly_base, domain, rho_t1, rho_t2);
            let cm_t = crate::utils::kzg_commit::<Bn254>(&srs.powers_of_g, &t_poly);
            let t1_val = t_poly.evaluate(&Fr::one());
            let cm_t1 =
                (<<Bn254 as Pairing>::G1 as PrimeGroup>::generator() * t1_val).into_affine();
            let f_poly = crate::utils::low_degree_encoding::<Fr>(&f, domain);
            let cm_f = crate::utils::kzg_commit_g2::<Bn254>(&srs.powers_of_h, &f_poly);

            let mut t_dot = t.clone();
            t_dot[0] = Fr::zero();

            let t_verify = Instant::now();
            let ok = SMEVerifier::<Bn254, FS>::verify_sme(
                &srs, N, &aux_V, &cm_t, &cm_t1, &cm_f, &t_dot, &proof,
            );
            let verify_ms = t_verify.elapsed().as_millis();

            println!(
                "[sme] N={} | precompute={} ms | prove={} ms | verify={} ms | proof={} bytes (G1: {} coordinates/{} bytes, F: {} elements/{} bytes)",
                N, precompute_ms, prove_ms, verify_ms, total_size, g1_total_coordinates,
                g1_size_bytes, scalar_elements, scalar_size_bytes
            );
            assert!(ok, "SME proof should verify for N={}", N);
        }
    }
}
