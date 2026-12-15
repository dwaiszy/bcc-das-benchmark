#!/bin/bash
# Revision baselines at k=4096, n=16384 (rate 1/4), single thread:
#  - 1D-RS+KZG (PeerDAS-style, cells of one symbol): DAS benchmark, 1 warm-up + 10 runs
#  - local repair with the same lost symbols for BCC, 2D-RS (full rows and spread placement)
#    and 1D-RS, plus 2rho reconstruction, for mu = 4, 16, 64 (REPS=10)
#  - BCC+WHIR-JB download breakdown (sample proofs vs overlap check) at k=4096, omega=8
# Writes results/kzg_baselines/{das_rs1d.jsonl,recon.csv,whir_breakdown_k4096.txt}.
# Build first: cargo build --release --examples
set -e
cd "$(dirname "$0")/.."
O=results/kzg_baselines; mkdir -p $O; rm -f $O/das_rs1d.jsonl $O/recon.csv $O/log
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001 DAS_BENCH_SAMPLE_SEED=0000000000000000000000000000000000000000000000000000000000000002
export RAYON_NUM_THREADS=1 DAS_PROPOSER_THREADS=1 DAS_BENCH_LIGHT_CLIENTS=1000 DAS_BENCH_FAILURE_PROBABILITY=1e-9
DAS_BENCH_ONLY=rs1d-kzg DAS_BENCH_OMEGA=1024 DAS_BENCH_MU=4 DAS_BENCH_RUNS=10 DAS_BENCH_WARMUPS=1 ./target/release/examples/das_benchmark 2>>$O/log | grep '^{' >> $O/das_rs1d.jsonl
echo "k,mu,scheme,scenario,lost_symbols,downloaded_symbols,local_decodes,one_node_ms,per_node_ms,reps" > $O/recon.csv
for mu in 4 16 64; do
  K=4096 MU=$mu REPS=10 ./target/release/examples/kzg_reconstruction | grep -v '^k,' >> $O/recon.csv
done
DAS_BENCH_K=4096 DAS_BENCH_N=16384 DAS_BENCH_MU=512 CONS_REPS=1 DAS_BENCH_PCS_SOUNDNESS_BITS=80 \
  ./target/release/examples/whir_consistency > $O/whir_breakdown_k4096.txt 2>>$O/log
echo done
