use ark_bn254::Bn254;
use ark_std::rand::{rngs::StdRng, SeedableRng};
use llring::ring_signature::{llring_dl, llring_p};
use std::time::Instant;

fn main() {
    let mode = std::env::args()
        .skip(1)
        .find(|arg| !arg.starts_with("--"))
        .unwrap_or_else(|| "all".to_string());

    match mode.as_str() {
        "all" => run_benchmarks(true, true),
        "dl" => run_benchmarks(true, false),
        "p" => run_benchmarks(false, true),
        other => {
            eprintln!("unknown benchmark mode: {other}");
            eprintln!("usage: cargo bench -p llring --bench llring -- [all|dl|p]");
            std::process::exit(2);
        }
    }
}

fn env_usize(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|value| value.parse::<usize>().ok())
        .filter(|value| *value > 0)
        .unwrap_or(default)
}

fn run_benchmarks(run_dl: bool, run_p: bool) {
    let ns = [32usize, 64, 128, 256, 512];
    let warmup_trials = env_usize("BENCH_WARMUP", 1);
    let trials = env_usize("BENCH_TRIALS", 3);

    for &n in &ns {
        if run_dl {
            run_llring_dl_benchmark(n, warmup_trials, trials);
        }
        if run_p {
            run_llring_p_benchmark(n, warmup_trials, trials);
        }
    }
}

fn run_llring_dl_benchmark(n: usize, warmup_trials: usize, trials: usize) {
    let mut setup_rng = StdRng::seed_from_u64(0xD1A0_0000_u64 ^ n as u64);
    let t_setup = Instant::now();
    let ring = llring_dl::LLRingDL::<Bn254>::new(n, &mut setup_rng);
    let setup_ms = t_setup.elapsed().as_secs_f64() * 1000.0;
    let signer_index = n / 2;
    let mut warmup_rng = StdRng::seed_from_u64(0xD1A0_1000_u64 ^ n as u64);
    let mut measure_rng = StdRng::seed_from_u64(0xD1A0_2000_u64 ^ n as u64);

    for iter in 0..warmup_trials {
        let message = format!("llring-dl-warmup-{n}-{iter}");
        let sig = ring.sign(&message, signer_index, &mut warmup_rng);
        let ok = ring.single_multi_verify(&message, &sig);
        assert!(
            ok,
            "LLRing-DL warmup verification failed at N={n}, iter={iter}"
        );
    }

    let mut sign_total_ms = 0.0;
    let mut verify_total_ms = 0.0;

    for iter in 0..trials {
        let message = format!("llring-dl-bench-{n}-{iter}");

        let t_sign = Instant::now();
        let sig = ring.sign(&message, signer_index, &mut measure_rng);
        sign_total_ms += t_sign.elapsed().as_secs_f64() * 1000.0;

        let t_verify = Instant::now();
        let ok = ring.single_multi_verify(&message, &sig);
        verify_total_ms += t_verify.elapsed().as_secs_f64() * 1000.0;
        assert!(ok, "LLRing-DL verification failed at N={n}, iter={iter}");
    }

    println!(
        "[llring-dl] N={} | trials={} | setup={:.3} ms | prove_avg={:.3} ms | verify_avg={:.3} ms",
        n,
        trials,
        setup_ms,
        sign_total_ms / trials as f64,
        verify_total_ms / trials as f64
    );
}

fn run_llring_p_benchmark(n: usize, warmup_trials: usize, trials: usize) {
    let mut setup_rng = StdRng::seed_from_u64(0x50A0_0000_u64 ^ n as u64);
    let t_setup = Instant::now();
    let mut ring = llring_p::LLRingP::<Bn254>::new(n, &mut setup_rng);
    let setup_ms = t_setup.elapsed().as_secs_f64() * 1000.0;
    let signer_index = n / 2;
    let mut warmup_rng = StdRng::seed_from_u64(0x50A0_1000_u64 ^ n as u64);
    let mut measure_rng = StdRng::seed_from_u64(0x50A0_2000_u64 ^ n as u64);

    for iter in 0..warmup_trials {
        let message = format!("llring-p-warmup-{n}-{iter}");
        let sig = ring.sign(&message, signer_index, &mut warmup_rng);
        let ok = ring.verify(&message, &sig);
        assert!(
            ok,
            "LLRing-P warmup verification failed at N={n}, iter={iter}"
        );
    }

    let mut sign_total_ms = 0.0;
    let mut verify_total_ms = 0.0;

    for iter in 0..trials {
        let message = format!("llring-p-bench-{n}-{iter}");

        let t_sign = Instant::now();
        let sig = ring.sign(&message, signer_index, &mut measure_rng);
        sign_total_ms += t_sign.elapsed().as_secs_f64() * 1000.0;

        let t_verify = Instant::now();
        let ok = ring.verify(&message, &sig);
        verify_total_ms += t_verify.elapsed().as_secs_f64() * 1000.0;
        assert!(ok, "LLRing-P verification failed at N={n}, iter={iter}");
    }

    println!(
        "[llring-p] N={} | trials={} | setup={:.3} ms | prove_avg={:.3} ms | verify_avg={:.3} ms",
        n,
        trials,
        setup_ms,
        sign_total_ms / trials as f64,
        verify_total_ms / trials as f64
    );
}
