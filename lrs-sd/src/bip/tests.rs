#[allow(non_snake_case)]
#[cfg(test)]
mod tests {
    use crate::bip::key_pair::SecretKey;
    use crate::bip::precompute::precompute_register_hints_with_tau_and_lagrange_polys;
    use crate::bip::BIP;
    use crate::setup;
    use crate::utils::{compute_all_lagrange_polynomials, kzg_commit_g2, low_degree_encoding};
    use ark_bn254::{Bn254, Fr, G1Projective};
    use ark_ec::{CurveGroup, VariableBaseMSM};
    use ark_ff::Zero;
    use ark_poly::univariate::DensePolynomial;
    use ark_poly::EvaluationDomain;
    use ark_std::{test_rng, UniformRand};
    use std::time::Instant;

    #[allow(non_snake_case)]
    #[test]
    fn test_ipa() {
        let mut rng = test_rng();
        let N = 32;

        let g1_max_degree = N + 2;
        let g2_max_degree = N + 1;

        let domain = ark_poly::Radix2EvaluationDomain::<Fr>::new(N).unwrap();
        let (srs, tau) =
            setup::universal_setup_with_tau::<Bn254, _>(&mut rng, g1_max_degree, g2_max_degree)
                .expect("Setup should not fail");

        let f_vec: Vec<_> = (0..N).map(|_| Fr::rand(&mut rng)).collect();
        let rho1 = Fr::rand(&mut rng);
        let rho2 = Fr::rand(&mut rng);
        let zh_poly = DensePolynomial::from(domain.vanishing_polynomial());
        let cm_ZH_2 = kzg_commit_g2::<Bn254>(&srs.powers_of_h, &zh_poly);
        let mut tau_zh_poly = zh_poly.clone();
        tau_zh_poly.coeffs.insert(0, Fr::zero());
        let cm_tau_ZH_2 = kzg_commit_g2::<Bn254>(&srs.powers_of_h, &tau_zh_poly);
        let f_poly = low_degree_encoding(&f_vec, domain);
        let cm_f = (kzg_commit_g2::<Bn254>(&srs.powers_of_h, &f_poly)
            + cm_ZH_2 * rho1
            + cm_tau_ZH_2 * rho2)
            .into_affine();

        let eta = Fr::rand(&mut rng);

        let sk_list = (0..N - 1)
            .map(|_| SecretKey::<Bn254>::new(&mut rng))
            .collect::<Vec<_>>();

        let lagrange_polys = compute_all_lagrange_polynomials(domain);
        let pre = precompute_register_hints_with_tau_and_lagrange_polys::<Bn254>(
            &tau,
            &srs,
            &lagrange_polys,
            &zh_poly,
        );
        let mut pk = vec![];
        for i in 0..N - 1 {
            pk.push(sk_list[i].get_pk_with_precomp(i + 1, &pre));
        }

        let sk_scalars = sk_list.iter().map(|sk| sk.sk).collect::<Vec<_>>();
        let (aux_p, aux_v) =
            BIP::<Bn254>::precompute_with_tau(&srs, &tau, &sk_scalars, &lagrange_polys)
                .expect("Key derivation should not fail");

        let mut bases = Vec::new();
        let mut scalars = Vec::new();
        bases.push(srs.powers_of_g[0]);
        scalars.push(f_vec[0] * eta);
        for i in 1..N {
            if !f_vec[i].is_zero() {
                bases.push(pk[i - 1].pk);
                scalars.push(f_vec[i]);
            }
        }
        let s = G1Projective::msm(bases.as_slice(), scalars.as_slice())
            .unwrap()
            .into_affine();

        let cm_eta_L1 = (aux_p.cm_L1 * eta).into_affine();

        let prove_start = Instant::now();
        let ipa_proof = BIP::<Bn254>::prove_bip(&aux_p, &cm_eta_L1, &eta, &f_vec, &rho1, &rho2);
        println!("BIP prove time: {:?}", prove_start.elapsed());

        let verify_start = Instant::now();
        let result = BIP::<Bn254>::verify(&srs, N, &aux_v, &cm_eta_L1, &cm_f, &s, &ipa_proof)
            .expect("Verification should not fail");
        println!("BIP verify time: {:?}", verify_start.elapsed());
        assert!(result, "Proof verification failed");
    }
}
