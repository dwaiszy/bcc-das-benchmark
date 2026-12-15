# BCC data availability sampling benchmarks

Implementations and benchmarks for Section 5 of the paper, covering BCC+KZG, 2D-RS+KZG, BCC+WHIR-JB, and FRIDA.

Scripts save their raw output in `results/`, which is excluded from Git. The measured values used in the paper are listed in [Read the results](#read-the-results).

## Build and test

Run all commands from the repository root:

```sh
cargo test --locked --all-targets
cargo build --locked --release --examples
```

The build creates the binaries in `target/release/examples/`. The scripts below run `das_benchmark`, `consistency_overhead`, `kzg_reconstruction`, `whir_consistency`, `frida_benchmark`, and `reconstruction` automatically.

## Run the benchmarks

All comparisons use rate `1/4`, 1,000 light clients, a sampling failure target of `10^-9`, sampling with replacement, and one proposer thread. WHIR-JB and FRIDA use an 80-bit polynomial commitment security target; FRIDA uses 118 FRI queries at the tested sizes. The scripts set the seeds and parameters.

| Paper comparison | Commands | Output |
| --- | --- | --- |
| Section 5.2: BCC+KZG vs 2D-RS+KZG, and the choice of `mu` | `scripts/run_kzg_k4096.sh`, then `python3 scripts/make_table2.py` | `results/kzg_k4096/table_values.json` |
| Section 5.2 baselines: 1D-RS+KZG (PeerDAS-style), equal-size repair for BCC / 2D-RS (full rows and spread) / 1D-RS at `mu = 4, 16, 64`, and the BCC+WHIR-JB download breakdown at `k = 4096` | `scripts/run_kzg_baselines.sh` | `results/kzg_baselines/{das_rs1d.jsonl,recon.csv,whir_breakdown_k4096.txt}` |
| Section 5.3: BCC+WHIR-JB with `omega=8` vs FRIDA | `python3 scripts/run_whir_frida_omega8.py`, then `scripts/run_whir_frida_omega8_recon.sh` | `results/whir_frida_omega8/` |
| Section 5.3: choice of `omega` (`omega=16`) | `python3 scripts/run_whir_omega16.py`, then `scripts/run_whir_omega16_recon.sh` | `results/whir_omega16/` |

After both Section 5.3 runs, build the combined CSV with `python3 scripts/make_fig2_data.py` and draw the figure with:

```sh
python3 scripts/plot_k_scaling.py results/fixed_omega_vs_frida.csv fig2.pdf
```

| Comparison | Parameters |
| --- | --- |
| Section 5.2 | `k=4096`, `n=16384`; BCC `mu=4,16,64`; 2D-RS `128x128` |
| Section 5.3, `omega=8` | `k=64,256,1024,4096`; `mu=k/8`, `rho=24`, `n0=40` |
| Section 5.3, `omega=16` | `k=64,256,1024,4096`; `mu=k/16` |

Fields and PCS parameters:

- BCC+KZG and 2D-RS+KZG use the BLS12-381 scalar field.
- BCC+WHIR-JB uses Goldilocks2. WHIR uses its own internal RS code of rate `1/8` and folding parameter `log2(k0)` (56 queries, Johnson bound, 80-bit security).
- FRIDA uses Winterfell with Blake3 and 118 FRI queries at every `k`.
- Input symbols are random 64-bit values.

Every run uses the same input and sample seeds. The prover computes an opening proof for every encoded position, and the commitments and Merkle trees are recomputed in every run.

These benchmarks can take a long time, especially the WHIR proofs at `k=4096`. Timings vary by machine. The paper used one thread on an Apple M4 Pro MacBook Pro.

## Read the results

Check the parameters and input data sizes before comparing timings:

- **Prover:** for BCC, the time includes all opening proofs and the overlap consistency check.
- **Download and verification:** for BCC, these include the overlap consistency check.
- **Local repair:** recovers one lost arc of BCC, or the same lost symbols in 2D-RS. FRIDA has no local repair, so its repair time is that of decoding the whole codeword from `k` symbols.
- **Reconstruct `2rho`, one node:** one node decodes the whole codeword, from `n-2rho` symbols for BCC and `k` symbols for FRIDA.
- **Proof per sample:** the opening proof of one sample. For FRIDA it does not include the FRI transcript.


### Section 5.2: BCC+KZG with `mu=4,16,64` vs 2D-RS+KZG

`k=4096`, `n=16384`. The 2D-RS reconstruction uses the same `2rho` erasures as BCC, so it changes with `mu`. The other 2D-RS values do not depend on `mu`.

| mu | Scheme | Samples | Proof/sample (KiB) | Repair download (symbols) | Download (KiB) | Verif. (ms) | Published commitments | Commitment size (KiB) | Prover (s) | Local repair (s) | Reconstruct 2rho, one node (s) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | BCC+KZG | 24 | 0.05 | 3072 | 3.09 | 13.30 | 8 | 0.41 | 43.21 | 0.28 | 0.52 |
| 4 | 2D-RS+KZG | 32 | 0.05 | 8192 | 5.78 | 72.46 | 64 | 3.03 | 13.34 | 0.16 | 0.16 |
| 16 | BCC+KZG | 52 | 0.05 | 768 | 8.50 | 31.76 | 32 | 1.53 | 36.50 | 0.07 | 0.35 |
| 16 | 2D-RS+KZG | 32 | 0.05 | 8192 | 5.78 | 72.46 | 64 | 3.03 | 13.34 | 0.16 | 0.07 |
| 64 | BCC+KZG | 78 | 0.05 | 192 | 22.73 | 75.30 | 128 | 6.03 | 30.37 | 0.01 | 0.31 |
| 64 | 2D-RS+KZG | 32 | 0.05 | 8192 | 5.78 | 72.46 | 64 | 3.03 | 13.34 | 0.16 | 0.05 |

### Section 5.3: BCC+WHIR-JB with `omega=8` vs FRIDA

| k | Scheme | mu | Samples | Proof/sample (KiB) | Download (KiB) | Verif. (ms) | Prover (ms) | Local repair (ms) | Reconstruct 2rho, one node (ms) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | BCC+WHIR-JB | 8 | 1 | 0.83 | 14.0 | 1.84 | 37.2 | 1.01 | 2.74 |
| 64 | FRIDA | - | 1 | 0.61 | 5.8 | 0.10 | 0.59 | 2.10 | 2.10 |
| 256 | BCC+WHIR-JB | 32 | 5 | 0.83 | 57.1 | 7.22 | 149.7 | 0.99 | 8.61 |
| 256 | FRIDA | - | 1 | 0.93 | 15.6 | 0.20 | 2.84 | 9.20 | 9.20 |
| 1024 | BCC+WHIR-JB | 128 | 24 | 0.83 | 231.4 | 28.82 | 595.2 | 1.01 | 13.08 |
| 1024 | FRIDA | - | 2 | 1.32 | 32.1 | 0.35 | 15.44 | 39.96 | 39.96 |
| 4096 | BCC+WHIR-JB | 512 | 118 | 0.83 | 944.8 | 116.97 | 2.38 s | 0.98 | 16.11 |
| 4096 | FRIDA | - | 7 | 1.77 | 66.4 | 0.57 | 76.85 | 166.36 | 166.36 |

### Section 5.3: BCC+WHIR-JB with `omega=8` and `omega=16` vs FRIDA

FRIDA does not depend on `omega`, so its rows repeat the table above.

| k | Scheme | mu | Samples | Proof/sample (KiB) | Download (KiB) | Verif. (ms) | Prover (ms) | Local repair (ms) | Reconstruct 2rho, one node (ms) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 64 | BCC+WHIR-JB, omega = 8 | 8 | 1 | 0.83 | 14.0 | 1.84 | 37.2 | 1.01 | 2.74 |
| 64 | BCC+WHIR-JB, omega = 16 | 4 | 1 | 1.74 | 15.2 | 1.11 | 41.5 | 2.10 | 3.75 |
| 64 | FRIDA | - | 1 | 0.61 | 5.8 | 0.10 | 0.59 | 2.10 | 2.10 |
| 256 | BCC+WHIR-JB, omega = 8 | 32 | 5 | 0.83 | 57.1 | 7.22 | 149.7 | 0.99 | 8.61 |
| 256 | BCC+WHIR-JB, omega = 16 | 16 | 4 | 1.75 | 60.8 | 4.22 | 163.0 | 2.06 | 9.48 |
| 256 | FRIDA | - | 1 | 0.93 | 15.6 | 0.20 | 2.84 | 9.20 | 9.20 |
| 1024 | BCC+WHIR-JB, omega = 8 | 128 | 24 | 0.83 | 231.4 | 28.82 | 595.2 | 1.01 | 13.08 |
| 1024 | BCC+WHIR-JB, omega = 16 | 64 | 20 | 1.75 | 250.2 | 17.04 | 646.3 | 2.40 | 33.99 |
| 1024 | FRIDA | - | 2 | 1.32 | 32.1 | 0.35 | 15.44 | 39.96 | 39.96 |
| 4096 | BCC+WHIR-JB, omega = 8 | 512 | 118 | 0.83 | 944.8 | 116.97 | 2.38 s | 0.98 | 16.11 |
| 4096 | BCC+WHIR-JB, omega = 16 | 256 | 104 | 1.75 | 1042.7 | 70.31 | 2.57 s | 2.28 | 54.21 |
| 4096 | FRIDA | - | 7 | 1.77 | 66.4 | 0.57 | 76.85 | 166.36 | 166.36 |

## Code layout

| Path | Contents |
| --- | --- |
| `benchmarks/` | DAS, FRIDA, overlap consistency, and repair benchmarks |
| `scripts/` | Benchmark scripts and CSV reports |
| `src/benchmark_config.rs` | Shared input, sampling indexes, and code parameters |
| `src/das/` | DAS workflow and BCC/2D-RS implementations |
| `src/fft/` | BCC and 2D-RS encoding and decoding |
| `src/pcs/` | KZG and WHIR PCS implementations |
| `src/archive/` | PCS batch-opening (not used in the paper), and interpolation used by the BCC decoder |

`arc_parallel` (distributed encoding, one node per arc) and `pairing_vs_r` (the overlap consistency check with a pairing) are included but not used in the paper.

The older scripts `bcc-rs2d-kzg.py`, `bcc-rs2d-kzg-10.py`, `bcc-whir-frida.py`, `report-bcc-whir-frida.py`, `communication-storage.py`, `bcc-whir-mu-test.py`, and `report-bcc-whir-mu-test.py` reproduce an earlier version of the paper.
