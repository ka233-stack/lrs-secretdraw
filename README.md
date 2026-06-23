# lrs-secretdraw

This repository contains the code artifact for the manuscript _Efficient Linkable Ring Signatures with Constant Size and Verification via SecretDraw_. The manuscript has not been formally published yet, so no fixed paper URL is included here.

Specifically, this repository contains two Rust implementations:

- `lrs-sd/`: the SecretDraw-based linkable ring signature construction proposed in the manuscript.
- `llring/`: a manual Rust implementation of LLRing-DL and LLRing-P used as comparison baselines.


## Structure

The core modules of this repository are as follows:

- `Cargo.toml`: the workspace manifest.
- `lrs-sd/src/lrs`: the public LRS interface, including setup, key generation, indexing, signing, verification, and linkability checks.
- `lrs-sd/src/draw`: the SecretDraw argument.
- `lrs-sd/src/sme`: specialized multi-set equality argument (SME).
- `lrs-sd/src/bip`: blinded inner-product argument (BIP).
- `lrs-sd/src/sigma`: Sigma-protocol.
- `lrs-sd/src/dleq.rs`: the DLEQ proof used to bind key ownership and tag consistency.
- `lrs-sd/benches/lrs_sd.rs`: benchmark driver for the proposed scheme.
- `llring/src/ring_signature`: LLRing-DL and LLRing-P baseline implementations.
- `llring/benches/llring.rs`: benchmark driver for the LLRing baselines.

## Setup

The code is implemented in Rust. The current artifact has been checked with:

- Rust `1.95.0`
- Cargo `1.95.0`

Install Rust with `rustup` if it is not already available, then build the workspace with:

```shell
cargo build --workspace
```

## Tests

Run all tests:

```shell
cargo test --workspace
```

Run tests for one workspace member:

```shell
cargo test -p lrs_sd
cargo test -p llring
```

## Benchmarks

The benchmark drivers use values `N = [32, 64, 128, 256, 512]`. For `lrs-sd`, `N` is the SecretDraw domain size and the measured ring contains `N - 1` public keys; for `llring`, `N` is the ring size.

By default, they use quick-check parameters so that a local sanity run finishes quickly:

- `BENCH_WARMUP=1`
- `BENCH_TRIALS=3`

Run the proposed scheme:

```shell
cargo bench -p lrs_sd --bench lrs_sd
```

Run both LLRing baselines:

```shell
cargo bench -p llring --bench llring
```

Run one LLRing baseline:

```shell
cargo bench -p llring --bench llring -- dl
cargo bench -p llring --bench llring -- p
```

For a longer measurement run, set the environment variables before running the benchmark:

```powershell
$env:BENCH_WARMUP=5
$env:BENCH_TRIALS=100
```

The reported `prove_avg` and `verify_avg` values measure the signing/proving and verification paths only. Setup, registration, key generation, and indexing/precomputation are reported separately where applicable.
