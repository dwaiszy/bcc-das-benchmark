#!/usr/bin/env bash
# Full reconstruction from exactly k=4096 selected inputs: BCC arc chain /
# alternate-arc layout vs global RS on the same positions (omega=16, rate 1/4).
set -euo pipefail
cd "${BCC_BENCH_REPO:-$HOME/bcc-das-benchmark}"
export RAYON_NUM_THREADS=1
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001
cargo build --release --example chain_reconstruction
mkdir -p results/chain_reconstruction
./target/release/examples/chain_reconstruction | tee results/chain_reconstruction/summary.csv
