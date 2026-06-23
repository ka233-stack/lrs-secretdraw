#[allow(non_snake_case)]
#[cfg(test)]
mod tests {
    use crate::setup::universal_setup_with_tau;
    use crate::{rng::SimpleHashFiatShamirRng, DrawArgument};
    use ark_bn254::{Bn254, Fr, G1Affine, G2Affine};
    use ark_ec::{pairing::Pairing, CurveGroup, VariableBaseMSM};
    use ark_ff::Zero;
    use ark_std::{test_rng, UniformRand};
    use blake2::Blake2s;
    use digest::consts::U32;
    use rand::RngCore;
    use rand_chacha::ChaChaRng;
    use rayon::prelude::*;
    use std::time::Instant;

    type FS = SimpleHashFiatShamirRng<Blake2s<U32>, ChaChaRng>;

    #[test]
    fn test_draw() {
        let mut rng = test_rng();
        let N = 128;
        let selected_index = N / 2;

        let t_setup = Instant::now();
        let (srs, tau) = universal_setup_with_tau::<Bn254, _>(&mut rng, N + 2, N + 2)
            .expect("Setup should succeed");
        println!("setup: {} ms", t_setup.elapsed().as_millis());

        let mut seeds = Vec::with_capacity(N);
        for _ in 0..N {
            seeds.push(rng.next_u64());
        }

        let t_register = Instant::now();
        let sk_list = (0..N - 1)
            .map(|_| Fr::rand(&mut test_rng()))
            .collect::<Vec<_>>();
        let pk_list: Vec<G1Affine> = (0..N - 1)
            .into_par_iter()
            .map(|i| (srs.powers_of_g[0] * sk_list[i]).into_affine())
            .collect();
        println!("register_pk: {} ms", t_register.elapsed().as_millis());

        let t_precompute = Instant::now();
        let (prover_key, verifier_key) =
            DrawArgument::<Bn254, FS>::precompute_with_tau(N, &srs, &tau, &sk_list);
        println!("precompute: {} ms", t_precompute.elapsed().as_millis());

        let t_draw = Instant::now();
        let (dpk, draw_proof) = DrawArgument::<Bn254, FS>::draw(
            &mut rng,
            &srs,
            N,
            &prover_key,
            &pk_list,
            selected_index,
        )
        .expect("Draw should succeed");
        println!("prove(draw): {} ms", t_draw.elapsed().as_millis());

        let t_verify = Instant::now();
        let result =
            DrawArgument::<Bn254, FS>::verify(&mut rng, &srs, &verifier_key, N, &draw_proof, &dpk)
                .expect("Verification should succeed");
        println!("verify: {} ms", t_verify.elapsed().as_millis());

        assert!(result, "Draw proof should be valid");
    }

    #[test]
    fn test_msm_vs_pairing_performance() {
        let mut rng = test_rng();
        let n = 1000;

        let scalars: Vec<Fr> = (0..n).map(|_| Fr::rand(&mut rng)).collect();
        let bases_affine: Vec<<Bn254 as Pairing>::G2Affine> =
            (0..n).map(|_| G2Affine::rand(&mut rng)).collect();

        let t_msm = Instant::now();
        let msm_res = <Bn254 as Pairing>::G2::msm(&bases_affine, &scalars).unwrap();
        let msm_time = t_msm.elapsed();

        let g1_point = G1Affine::rand(&mut rng);
        let g2_point = G2Affine::rand(&mut rng);
        let t_pair = Instant::now();
        let pair_res = <Bn254 as Pairing>::pairing(g1_point, g2_point);
        let pair_time = t_pair.elapsed();

        println!("=== Correct method: one-shot n-point G2 MSM vs one pairing ===");
        println!("n = {}", n);
        println!(
            "one n-point G2 MSM: {} ms (~ {:.3} us/point)",
            msm_time.as_millis(),
            msm_time.as_micros() as f64 / n as f64
        );
        println!("one pairing: {} ms", pair_time.as_millis());

        assert!(!msm_res.is_zero());
        assert!(!pair_res.is_zero());
    }
}
