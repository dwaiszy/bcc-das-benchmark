#!/bin/bash
# Overlap-check cost of BCC+KZG with the 2*mu openings at r aggregated into one proof (consistency_overhead
# prints both the separate and the aggregated variant). The DAS and reconstruction runs are unchanged
# (results/kzg_all); this copies them to results/kzg_all_aggregated and re-runs only the overlap check.
# Then: KZG_RESULTS=kzg_all_aggregated python3 scripts/make_kzg_tables.py
set -e
cd "$(dirname "$0")/.."
O=results/kzg_all_aggregated; mkdir -p $O
cp results/kzg_all/das.jsonl results/kzg_all/recon.csv $O/
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001 DAS_BENCH_SAMPLE_SEED=0000000000000000000000000000000000000000000000000000000000000002
export RAYON_NUM_THREADS=1 DAS_PROPOSER_THREADS=1 DAS_BENCH_LIGHT_CLIENTS=1000 DAS_BENCH_FAILURE_PROBABILITY=1e-9
for mu in 4 8 16 64; do K=4096 MU=$mu BASELINE_RUNS=1 ./target/release/examples/consistency_overhead > $O/cons_mu$mu.txt 2>>$O/log; done
echo done
