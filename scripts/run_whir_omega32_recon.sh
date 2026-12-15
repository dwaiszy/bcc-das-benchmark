#!/bin/bash
# Section 5.3 repair/reconstruction: warm-up iteration in every loop, shared input seed, and one full untimed
# pass of the first setting (k=256) before measuring, so the first measured setting does not run on a cold CPU.
set -e
cd "$(dirname "$0")/.."
mkdir -p results/whir_omega32
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001
RAYON_NUM_THREADS=1 DAS_PROPOSER_THREADS=1 REPS=10 BENCH_KMU="256:8,256:8,1024:32,4096:128" ./target/release/examples/reconstruction \
  | awk -F, 'NR==1{print; next} {n++} n>4' > results/whir_omega32/recon.csv
