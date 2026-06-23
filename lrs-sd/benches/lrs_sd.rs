use ark_bn254::Bn254;
use blake2::Blake2s;
use digest::consts::U32;
use lrs_sd::rng::SimpleHashFiatShamirRng;
use lrs_sd::LinkableRingSignature;
use rand::SeedableRng;
use rand_chacha::{ChaCha20Rng, ChaChaRng};
use std::time::Instant;

type FS = SimpleHashFiatShamirRng<Blake2s<U32>, ChaChaRng>;
type Lrs = LinkableRingSignature<Bn254, FS>;

fn main() {
    benchmark_lrs_sd();
}

fn env_usize(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|value| value.parse::<usize>().ok())
        .filter(|value| *value > 0)
        .unwrap_or(default)
}

fn benchmark_lrs_sd() {
    let ns = [32usize, 64, 128, 256, 512];
    let warmup_trials = env_usize("BENCH_WARMUP", 1);
    let trials = env_usize("BENCH_TRIALS", 3);
    let scope = b"benchmark-scope";

    for &n in &ns {
        let mut setup_rng = ChaCha20Rng::seed_from_u64(0x5D00_0000_u64 ^ n as u64);
        let mut warmup_rng = ChaCha20Rng::seed_from_u64(0x5D00_1000_u64 ^ n as u64);
        let mut measure_rng = ChaCha20Rng::seed_from_u64(0x5D00_2000_u64 ^ n as u64);

        let t_setup = Instant::now();
        let (params, tau) = Lrs::setup_with_tau(&mut setup_rng, n).unwrap();
        let setup_ms = t_setup.elapsed().as_secs_f64() * 1000.0;

        let t_domain = Instant::now();
        let domain_precompute = Lrs::domain_precompute(&params);
        let domain_ms = t_domain.elapsed().as_secs_f64() * 1000.0;

        let t_register = Instant::now();
        let register_precomp =
            Lrs::register_precompute_with_tau_and_domain(&params, &tau, &domain_precompute);
        let register_ms = t_register.elapsed().as_secs_f64() * 1000.0;

        let t_keygen = Instant::now();
        let mut sk_list = Vec::with_capacity(n - 1);
        let mut sk_scalars = Vec::with_capacity(n - 1);
        let mut ring = Vec::with_capacity(n - 1);
        for id in 1..n {
            let (sk, pk) = Lrs::keygen(&mut setup_rng, id, &register_precomp);
            sk_scalars.push(sk.sk);
            sk_list.push(sk);
            ring.push(pk);
        }
        let keygen_ms = t_keygen.elapsed().as_secs_f64() * 1000.0;
        drop(register_precomp);

        let t_index = Instant::now();
        let (ek, vk) =
            Lrs::index_with_tau_and_domain(&params, &tau, &sk_scalars, &domain_precompute);
        let index_ms = t_index.elapsed().as_secs_f64() * 1000.0;
        drop(domain_precompute);
        drop(sk_scalars);

        let signer_index = (n - 2) / 2;
        let signer_sk = &sk_list[signer_index];
        let mut sign_total_ms = 0.0;
        let mut verify_total_ms = 0.0;

        for iter in 0..warmup_trials {
            let message = format!("lrs-sd-warmup-{n}-{iter}");

            let sig = Lrs::sign(
                &mut warmup_rng,
                &params,
                &ek,
                &ring,
                scope,
                message.as_bytes(),
                signer_sk,
            )
            .unwrap();

            let ok = Lrs::verify(
                &mut warmup_rng,
                &params,
                &vk,
                &ring,
                scope,
                message.as_bytes(),
                &sig,
            )
            .unwrap();
            assert!(
                ok,
                "lrs-sd warmup verification failed at N={n}, iter={iter}"
            );
        }

        for iter in 0..trials {
            let message = format!("lrs-sd-bench-{n}-{iter}");

            let t_sign = Instant::now();
            let sig = Lrs::sign(
                &mut measure_rng,
                &params,
                &ek,
                &ring,
                scope,
                message.as_bytes(),
                signer_sk,
            )
            .unwrap();
            sign_total_ms += t_sign.elapsed().as_secs_f64() * 1000.0;

            let t_verify = Instant::now();
            let ok = Lrs::verify(
                &mut measure_rng,
                &params,
                &vk,
                &ring,
                scope,
                message.as_bytes(),
                &sig,
            )
            .unwrap();
            verify_total_ms += t_verify.elapsed().as_secs_f64() * 1000.0;
            assert!(ok, "lrs-sd verification failed at N={n}, iter={iter}");
        }

        println!(
            "[lrs-sd] N={} | trials={} | setup={:.3} ms | domain={:.3} ms | register_precompute={:.3} ms | keygen_ring={:.3} ms | index_precompute={:.3} ms | prove_avg={:.3} ms | verify_avg={:.3} ms",
            n,
            trials,
            setup_ms,
            domain_ms,
            register_ms,
            keygen_ms,
            index_ms,
            sign_total_ms / trials as f64,
            verify_total_ms / trials as f64
        );
    }
}
