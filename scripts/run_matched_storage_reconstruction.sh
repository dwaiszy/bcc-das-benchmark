#!/usr/bin/env bash
set -euo pipefail

repo=${BCC_BENCH_REPO:-"$HOME/bcc-das-benchmark"}
cd "$repo"

# Apply after run_matched_storage_repair.sh has installed the local benchmark.
apply_benchmark_patch() {
    git apply "$@" <<'BENCHMARK_PATCH'
--- a/benchmarks/kzg_reconstruction.rs
+++ b/benchmarks/kzg_reconstruction.rs
@@ -442,3 +442,90 @@
 
+fn time_matched_reconstruction(
+    expected: &[F],
+    repetitions: usize,
+    mut decode: impl FnMut() -> Vec<F>,
+) -> f64 {
+    let mut elapsed_ms = Vec::with_capacity(repetitions);
+    for repetition in 0..=repetitions {
+        let start = Instant::now();
+        let decoded = decode();
+        let elapsed = ms(start.elapsed());
+        if repetition > 0 {
+            elapsed_ms.push(elapsed);
+        }
+        assert_eq!(decoded.as_slice(), expected, "whole-codeword mismatch");
+    }
+    elapsed_ms.sort_by(f64::total_cmp);
+    (elapsed_ms[(repetitions - 1) / 2] + elapsed_ms[repetitions / 2]) / 2.0
+}
+
+fn run_matched_reconstruction(repetitions: usize) {
+    const K: usize = 4096;
+    const N: usize = 16384;
+    const MU: usize = 128;
+    const ROW_LEN: usize = 128;
+    const K0: usize = 64;
+    const P: usize = 64;
+    const ERASURES: usize = 2 * P;
+    assert!(repetitions > 0, "REPS must be positive");
+
+    let omega = K / MU;
+    let rho = N / MU - omega;
+    assert!(ERASURES <= 2 * rho);
+    let bcc = FftBlockCirculantCode::<F>::new(BcParams { mu: MU, omega, rho });
+    let rs2d = FftTwoDRsCode::<F>::new(ROW_LEN, K0);
+    assert_eq!((bcc.params().k(), bcc.params().n(), bcc.params().k0()), (K, N, K0));
+    assert_eq!((rs2d.k(), rs2d.n(), rs2d.k0()), (K, N, K0));
+    let domain = Radix2EvaluationDomain::<F>::new(ROW_LEN).unwrap();
+    let line = Line { offset: find_offset_outside_domain(&domain), domain, k0: K0 };
+    let message = block_circulant_codes::benchmark_config::MasterInput::generate(
+        K,
+        block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED"),
+    )
+    .embed::<F>();
+    let bcc_word = bcc.encode(&message).expect("BCC encoding failed");
+    let rs_word = rs2d.encode(&message).expect("2D-RS encoding failed");
+    let mut rng = StdRng::seed_from_u64(20261215);
+
+    println!("scheme,k,n,mu,k0,p,global_erasures,downloaded_symbols,trial,reconstruct_ms,reps,erased_indices");
+    for trial in 1..=10 {
+        let mut erased: Vec<_> = (0..N).collect();
+        erased.shuffle(&mut rng);
+        erased.truncate(ERASURES);
+        erased.sort_unstable();
+        let indices = erased.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
+        let mut bcc_input: Vec<_> = bcc_word.iter().copied().map(Some).collect();
+        let mut rs_input: Vec<_> = rs_word.iter().copied().map(Some).collect();
+        for &position in &erased {
+            bcc_input[position] = None;
+            rs_input[position] = None;
+        }
+
+        let mut schemes = ["BCC", "2D-RS"];
+        if trial % 2 == 0 {
+            schemes.reverse();
+        }
+        for scheme in schemes {
+            let (mu, downloaded, elapsed) = if scheme == "BCC" {
+                let elapsed = time_matched_reconstruction(&bcc_word, repetitions, || {
+                    decode_distributed_timed(&bcc, &bcc_input).expect("BCC reconstruction failed").0
+                });
+                ("128", bcc_input.iter().flatten().count(), elapsed)
+            } else {
+                let elapsed = time_matched_reconstruction(&rs_word, repetitions, || {
+                    rs2d_decode(ROW_LEN, &line, &rs_input).0
+                });
+                ("", rs_input.iter().flatten().count(), elapsed)
+            };
+            println!("{scheme},{K},{N},{mu},{K0},{P},{ERASURES},{downloaded},{trial},{elapsed:.6},{repetitions},{indices}");
+        }
+    }
+}
+
 fn main() {
+    if std::env::var("KZG_MATCHED_STORAGE_RECONSTRUCTION").as_deref() == Ok("1") {
+        let repetitions = std::env::var("REPS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
+        run_matched_reconstruction(repetitions);
+        return;
+    }
     if std::env::var("KZG_MATCHED_STORAGE_REPAIR").as_deref() == Ok("1") {
BENCHMARK_PATCH
}

if ! apply_benchmark_patch --reverse --check 2>/dev/null; then
    apply_benchmark_patch --check
    apply_benchmark_patch
fi

cargo build --release --example kzg_reconstruction

export RAYON_NUM_THREADS=1
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001
unset KZG_MATCHED_STORAGE_REPAIR KZG_EQUAL_LOCAL_RATE KZG_MATCHED_LOCAL_REPAIR KZG_ERASURE_P KZG_FIXED_ERASURES
mkdir -p results
out=$(mktemp -d "results/matched-storage-reconstruction-XXXXXXXX")

echo "Timing whole-codeword reconstruction after 128 shared random erasures"
KZG_MATCHED_STORAGE_RECONSTRUCTION=1 REPS=10 \
    ./target/release/examples/kzg_reconstruction > "$out/matched-storage-reconstruction.csv"

python3 - "$out" <<'VERIFY'
from collections import defaultdict
from pathlib import Path
from statistics import median
import csv
import math
import sys

out = Path(sys.argv[1])
schemes = {"BCC": "128", "2D-RS": ""}
paired = defaultdict(dict)
with (out / "matched-storage-reconstruction.csv").open(newline="") as source:
    for row in csv.DictReader(source):
        scheme, trial = row["scheme"], int(row["trial"])
        assert 1 <= trial <= 10 and scheme not in paired[trial]
        assert row["k"] == "4096" and row["n"] == "16384" and row["k0"] == "64"
        assert row["mu"] == schemes[scheme] and row["reps"] == "10"
        assert row["p"] == "64" and row["global_erasures"] == "128"
        downloaded = int(row["downloaded_symbols"])
        assert downloaded == 16384 - 128, f"Unexpected download count for {scheme} in trial {trial}"
        mask = frozenset(map(int, row["erased_indices"].split()))
        assert len(mask) == 128 and all(0 <= p < 16384 for p in mask)
        elapsed = float(row["reconstruct_ms"])
        assert math.isfinite(elapsed) and elapsed > 0
        paired[trial][scheme] = (mask, downloaded, elapsed)

assert set(paired) == set(range(1, 11)), "Expected ten paired trials"
seen = set()
timings = defaultdict(list)
counts = {}
for trial, result in paired.items():
    assert set(result) == set(schemes)
    assert result["BCC"][0] == result["2D-RS"][0], f"Erasure positions differ in trial {trial}"
    mask = result["BCC"][0]
    assert mask not in seen, "Repeated an erasure mask"
    seen.add(mask)
    for scheme, (_, downloaded, elapsed) in result.items():
        counts[scheme] = downloaded
        timings[scheme].append(elapsed)

with (out / "matched-storage-reconstruction-summary.csv").open("w", newline="") as target:
    summary = csv.writer(target)
    summary.writerow(["scheme", "k", "n", "mu", "k0", "local_erasures_p", "global_erasures_2p", "downloaded_symbols", "reconstruction_download_kib", "reconstruct_ms"])
    for scheme, mu in schemes.items():
        summary.writerow([scheme, 4096, 16384, mu, 64, 64, 128, counts[scheme], f"{counts[scheme]*32/1024:.2f}", f"{median(timings[scheme]):.6f}"])
VERIFY

echo "Verified shared erasure positions and download counts. Results saved to $repo/$out"
