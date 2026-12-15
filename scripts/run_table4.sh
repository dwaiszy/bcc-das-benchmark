#!/usr/bin/env bash
set -euo pipefail

cd "$HOME/bcc-das-benchmark"

fixed_patch="$HOME/Downloads/table-4-fixed-erasures.patch"
two_case_patch="$HOME/Downloads/table-4-repair-p-reconstruct-2p.patch"

# Apply each patch only if needed.
if ! git apply --reverse --check "$two_case_patch" 2>/dev/null; then
    if ! git apply --reverse --check "$fixed_patch" 2>/dev/null; then
        git apply "$fixed_patch"
    fi
    git apply "$two_case_patch"
fi

cargo build --release --example kzg_reconstruction

export RAYON_NUM_THREADS=1
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001
export KZG_ERASURE_P=128
unset KZG_FIXED_ERASURES

out="results/table4_p128_$(date +%Y%m%d_%H%M%S)"
mkdir -p "$out"

for mu in 4 16 64; do
    echo "Running mu=$mu"
    K=4096 MU="$mu" REPS=10 \
        ./target/release/examples/kzg_reconstruction > "$out/mu${mu}.csv"
done

echo "Results saved to $out"
