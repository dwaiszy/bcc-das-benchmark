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

All comparisons use rate `1/4`, 1,000 light clients, a sampling failure target of `10^-9`, sampling with replacement, and one proposer thread. WHIR-JB and FRIDA use an 80-bit polynomial commitment security target. The scripts set the seeds and parameters.

### All DAS benchmarks in one run

```sh
./scripts/run_paper_all.sh
```

This script reruns every DAS benchmark behind Sections 5.2 and 5.3, one after another, and builds the paper tables. It uses the optimized openings of the paper:

- BCC+KZG aggregates the `2*mu` overlap openings at the random point `r` into one proof.
- BCC+WHIR-JB commits to the `mu` quotient polynomials in one batched commitment and opens it with one proof.
- WHIR uses an internal RS code of rate `1/8` and folding parameter `log2(k0)` (the "tuned" runs).

Existing results are first copied to `results/prev_<timestamp>/`. The run takes several hours, mostly for the WHIR proofs at `k=4096`.

| Paper result | Script (called by `run_paper_all.sh`) | Output |
| --- | --- | --- |
| Section 5.2, Table 1: BCC+KZG (`mu=4,8,16,64`) vs 2D-RS+KZG | `scripts/run_kzg_all.sh`, then `scripts/run_kzg_cons_agg.sh` | `results/kzg_all_aggregated/` |
| Section 5.3: BCC+WHIR-JB with `omega=8`, and FRIDA | `python3 scripts/run_whir_frida_omega8_tuned.py`, then `scripts/run_whir_frida_omega8_recon.sh` | `results/whir_frida_omega8_tuned/` |
| Section 5.3, Fig. 2, Table 5: BCC+WHIR-JB with `omega=16` | `python3 scripts/run_whir_omega16_tuned.py`, then `scripts/run_whir_omega16_recon.sh` | `results/whir_omega16_tuned/` |
| Section 5.3, choice of `omega`, Table 6: `omega=32` | `python3 scripts/run_whir_omega32_tuned.py`, then `scripts/run_whir_omega32_recon.sh` | `results/whir_omega32_tuned/` |
| Table values | `KZG_RESULTS=kzg_all_aggregated python3 scripts/make_kzg_tables.py` and `WHIR_RESULTS_SUFFIX=_tuned python3 scripts/make_fig2_data.py`; `run_paper_all.sh` then merges the `omega=16` and FRIDA rows for Fig. 2 | `results/kzg_all_aggregated/table_values.json`, `results/fixed_omega16_vs_frida_tuned.csv` |

### Repair and reconstruction benchmarks

These are run separately. Each script builds the example it needs. They change to the repository given by `BCC_BENCH_REPO` (default `~/bcc-das-benchmark`), so set it when the repository is elsewhere:

```sh
export BCC_BENCH_REPO="$(pwd)"
```

| Paper result | Command | Output |
| --- | --- | --- |
| Section 5.2, Table 4: local repair, BCC (`mu=128`, `k0=64`) vs 2D-RS | `scripts/run_matched_storage_repair.sh` | `results/matched-storage-repair-*/` |
| Section 5.2, Table 4: reconstruction from `2p=128` erasures | `scripts/run_selective_reconstruction.sh` | `results/selective-reconstruction-*/` |
| Section 5.3, Fig. 2(c), Table 7: repair of non-adjacent and adjacent arcs at `omega=16` | `scripts/run_selective_repair_benchmark.sh` | `results/selective_repair_section53/summary.csv` |

### Figures

```sh
# Fig. 2 (six panels): BCC+WHIR-JB (omega=16) vs FRIDA
python3 scripts/plot_fig2_merged.py results/fixed_omega16_vs_frida_tuned.csv results/selective_repair_section53/summary.csv fig2.pdf
# Fig. 4: choice of omega at k=4096 (values of Table 6)
python3 scripts/plot_omega_sweep.py fig4.pdf
```

| Comparison | Parameters |
| --- | --- |
| Section 5.2 | `k=4096`, `n=16384`; BCC `mu=4,8,16,64`; 2D-RS `128x128` |
| Section 5.2, Table 4 | `k=4096`, `n=16384`; BCC `mu=128` (`n0=160`, `k0=64`); 2D-RS rows and columns `(128, 64)` |
| Section 5.3 | `k=64,256,1024,4096`; `omega=16`, `mu=k/16`, `k0=32`, `n0=80` |
| Section 5.3, choice of `omega` | `k=4096`; `omega=8,16,32` |

Fields and PCS parameters:

- BCC+KZG and 2D-RS+KZG use the BLS12-381 scalar field.
- BCC+WHIR-JB uses Goldilocks2. WHIR uses its own internal RS code of rate `1/8` and folding parameter `log2(k0)` (56 queries, Johnson bound, 80-bit security).
- FRIDA uses Winterfell with Blake3 and 118 FRI queries at every `k`.
- Input symbols are random 64-bit values.

Every run uses the same input and sample seeds. The prover computes an opening proof for every encoded position, and the commitments and Merkle trees are recomputed in every run. Reported values are medians over 10 runs after one warm-up run. The BCC+KZG runs with `mu=8,16,64` use 3 runs. Timings vary by machine. The paper used one thread on an Apple M4 Pro MacBook Pro.

## Read the results

Check the parameters and input data sizes before comparing timings:

- **Prover:** for BCC, the time includes encoding, commitments, all opening proofs, and the overlap consistency check.
- **Download and verification:** for BCC, these include the overlap consistency check.
- **Local repair:** recovers the lost symbols of one arc of BCC, or the same lost symbols in 2D-RS. FRIDA has no local repair, so its repair time is that of decoding the whole codeword from `k` symbols.
- **Opening:** the proof of one sample. For FRIDA it does not include the shared FRI transcript.

The tables below list the values used in the paper.

### Section 5.2, Table 1: BCC+KZG vs 2D-RS+KZG

`k=4096`, `n=16384`.

| Scheme | mu | Local `(n0, k0)` | Samples | Download (KiB) | Commitments | Commitment size (KiB) | Prover (s) | Verif. (ms) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| BCC+KZG | 4 | (5120, 2048) | 24 | 2.77 | 8 | 0.41 | 15.98 | 11.30 |
| 2D-RS+KZG | - | (128, 64) | 32 | 5.78 | 64 | 3.03 | 8.06 | 74.78 |

### Section 5.2, Table 4: local repair and reconstruction

`k=4096`, `n=16384`, `k0=64`. Local repair uses `p=64` erasures. Reconstruction uses `2p=128` erasures and `4096` available symbols.

| Code | mu | `(n0, k0)` | Local repair (ms) | Reconstruction (ms) |
|---|---:|---:|---:|---:|
| BCC | 128 | (160, 64) | 3.71 | 442.80 |
| 2D-RS | - | (128, 64) | 1.30 | 235.46 |

### Section 5.3, Table 5: BCC+WHIR-JB (`omega=16`) vs FRIDA

| k | Scheme | Repair (KiB) | Samples | Opening (B) | Transcript (KiB) | Download (KiB) | Prover (ms) | Verif. (ms) |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 64 | BCC+WHIR-JB | 0.75 | 1 | 491 | - | 3.59 | 21.08 | 0.71 |
| 64 | FRIDA | 1.00 | 1 | 627 | 5.03 | 5.78 | 0.60 | 0.10 |
| 256 | BCC+WHIR-JB | 0.75 | 4 | 492 | - | 13.55 | 82.87 | 2.38 |
| 256 | FRIDA | 4.00 | 1 | 957 | 14.46 | 15.57 | 2.86 | 0.20 |
| 1024 | BCC+WHIR-JB | 0.75 | 20 | 492 | - | 55.38 | 330.00 | 9.35 |
| 1024 | FRIDA | 16.00 | 2 | 1351 | 29.28 | 32.14 | 13.67 | 0.35 |
| 4096 | BCC+WHIR-JB | 0.75 | 104 | 491 | - | 232.75 | 1311.19 | 38.42 |
| 4096 | FRIDA | 64.00 | 7 | 1809 | 53.73 | 66.42 | 62.50 | 0.60 |

### Section 5.3, Table 6: choice of `omega` at `k=4096`

| Scheme | Repair (KiB) | Repair (ms) | Reconstruction, one machine (ms) | Reconstruction, one node per arc (ms) | Samples | Download (KiB) | Commitments | Prover (ms) | Verif. (ms) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| BCC, `omega=8` | 0.38 | 0.99 | 16.33 | 0.34 | 118 | 287.12 | 513 | 1217.09 | 45.47 |
| BCC, `omega=16` | 0.75 | 1.99 | 51.91 | 0.66 | 104 | 232.75 | 257 | 1311.19 | 38.42 |
| BCC, `omega=32` | 1.50 | 4.44 | 126.03 | 1.27 | 90 | 214.04 | 129 | 1520.15 | 35.19 |
| FRIDA | 64.00 | 169.76 | 12.10 | - | 7 | 66.42 | 1 | 62.50 | 0.60 |

### Section 5.3, Table 7: repair patterns at `k=4096`, `omega=16`

`mu_lost` counts lost arcs. For partial chains, it counts adjacent arcs that each lose part of their symbols. 1D-RS always downloads `64` KiB.

| Pattern | mu_lost | BCC download (KiB) | BCC time (ms) | 1D-RS time (ms) |
|---|---:|---:|---:|---:|
| Adjacent arcs, partial | 2 | 0.75 | 2.96 | 179.07 |
| Adjacent arcs, partial | 4 | 1.25 | 4.30 | 177.93 |
| Adjacent arcs, partial | 8 | 2.25 | 8.82 | 178.34 |
| Non-adjacent arcs | 1 | 0.75 | 2.19 | 176.78 |
| Non-adjacent arcs | 2 | 1.50 | 4.33 | 175.42 |
| Non-adjacent arcs | 4 | 3.00 | 8.39 | 173.71 |
| Non-adjacent arcs | 8 | 6.00 | 17.37 | 178.22 |
| Adjacent arcs | 2 | 254.00 | incomplete | 175.60 |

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

The following scripts reproduce earlier versions of the paper and are not needed for the current results: `bcc-rs2d-kzg.py`, `bcc-rs2d-kzg-10.py`, `bcc-whir-frida.py`, `report-bcc-whir-frida.py`, `communication-storage.py`, `bcc-whir-mu-test.py`, `report-bcc-whir-mu-test.py`, `run_kzg_k4096.sh`, `make_table2.py`, `run_whir_frida_omega8.py`, `run_whir_omega16.py`, `run_whir_omega32.py` (WHIR without the tuned parameters), `plot_k_scaling.py`, `plot_fig2_grid.py`, `run_table4.sh`, `run_table4_repair.sh`, and the two `table-4-*.patch` files (already applied to `benchmarks/kzg_reconstruction.rs`). `run_kzg_baselines.sh` (1D-RS+KZG), `run_chain_reconstruction.sh`, `run_bcc_reconstruction_phases.sh`, `run_matched_storage_reconstruction.sh`, `plot_kzg_tradeoff.py`, and `plot_repair_patterns.py` are additional experiments that the paper does not report.
