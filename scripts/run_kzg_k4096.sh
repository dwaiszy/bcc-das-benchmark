#!/bin/bash
# Section 5.2: BCC+KZG (mu=4) vs 2D-RS+KZG (128x128) at k=4096, n=16384, plus the BCC+KZG mu sweep (4, 16, 64).
# Writes results/kzg_k4096/{das.jsonl,cons_mu*.txt,recon.csv}. Build first: cargo build --release --examples
set -e
cd "$(dirname "$0")/.."
O=results/kzg_k4096; mkdir -p $O; rm -f $O/das.jsonl $O/recon.csv $O/cons_mu*.txt $O/log
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001 DAS_BENCH_SAMPLE_SEED=0000000000000000000000000000000000000000000000000000000000000002
export RAYON_NUM_THREADS=1 DAS_PROPOSER_THREADS=1 DAS_BENCH_LIGHT_CLIENTS=1000 DAS_BENCH_FAILURE_PROBABILITY=1e-9
DAS_BENCH_ONLY=bcc-kzg,rs2d-kzg DAS_BENCH_OMEGA=1024 DAS_BENCH_MU=4 DAS_BENCH_RUNS=10 DAS_BENCH_WARMUPS=1 ./target/release/examples/das_benchmark 2>>$O/log | grep '^{' >> $O/das.jsonl
for om in 256 64; do DAS_BENCH_ONLY=bcc-kzg DAS_BENCH_OMEGA=$om DAS_BENCH_MU=$((4096/om)) DAS_BENCH_RUNS=3 DAS_BENCH_WARMUPS=1 ./target/release/examples/das_benchmark 2>>$O/log | grep '^{' >> $O/das.jsonl; done
for mu in 4 16 64; do
  K=4096 MU=$mu BASELINE_RUNS=1 ./target/release/examples/consistency_overhead > $O/cons_mu$mu.txt 2>>$O/log
  K=4096 MU=$mu REPS=10 ./target/release/examples/kzg_reconstruction | grep -v '^k,' >> $O/recon.csv
done
echo done
