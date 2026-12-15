#!/bin/bash
# Section 5.2 with standard FK20 (Toeplitz step at the polynomial size; BCC computes proofs only on its arcs):
# BCC+KZG (mu = 4, 8, 16, 64), 2D-RS+KZG and 1D-RS+KZG at k=4096, n=16384 (rate 1/4), single thread.
# Writes results/kzg_all/{das.jsonl,cons_mu*.txt,recon.csv}. Then: python3 scripts/make_kzg_tables.py
# Build first: cargo build --release --examples
set -e
cd "$(dirname "$0")/.."
O=results/kzg_all; mkdir -p $O; rm -f $O/das.jsonl $O/recon.csv $O/cons_mu*.txt $O/log
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001 DAS_BENCH_SAMPLE_SEED=0000000000000000000000000000000000000000000000000000000000000002
export RAYON_NUM_THREADS=1 DAS_PROPOSER_THREADS=1 DAS_BENCH_LIGHT_CLIENTS=1000 DAS_BENCH_FAILURE_PROBABILITY=1e-9
DAS_BENCH_ONLY=bcc-kzg,rs2d-kzg,rs1d-kzg DAS_BENCH_OMEGA=1024 DAS_BENCH_MU=4 DAS_BENCH_RUNS=10 DAS_BENCH_WARMUPS=1 ./target/release/examples/das_benchmark 2>>$O/log | grep '^{' >> $O/das.jsonl
for mu in 8 16 64; do DAS_BENCH_ONLY=bcc-kzg DAS_BENCH_OMEGA=$((4096/mu)) DAS_BENCH_MU=$mu DAS_BENCH_RUNS=3 DAS_BENCH_WARMUPS=1 ./target/release/examples/das_benchmark 2>>$O/log | grep '^{' >> $O/das.jsonl; done
echo "k,mu,scheme,scenario,lost_symbols,downloaded_symbols,local_decodes,one_node_ms,per_node_ms,reps" > $O/recon.csv
for mu in 4 8 16 64; do
  K=4096 MU=$mu BASELINE_RUNS=1 ./target/release/examples/consistency_overhead > $O/cons_mu$mu.txt 2>>$O/log
  K=4096 MU=$mu REPS=10 ./target/release/examples/kzg_reconstruction | grep -v '^k,' >> $O/recon.csv
done
echo done
