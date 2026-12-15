#!/usr/bin/env bash
set -euo pipefail

repo=${BCC_BENCH_REPO:-"$HOME/bcc-das-benchmark"}
cd "$repo"

# Apply after the selective-reconstruction benchmark has been installed.
apply_benchmark_patch() {
    git apply "$@" <<'BENCHMARK_PATCH'
--- a/benchmarks/kzg_reconstruction.rs
+++ b/benchmarks/kzg_reconstruction.rs
@@ -460,4 +460,65 @@
 }
 
+fn decode_bcc_arc_set(bcc: &FftBlockCirculantCode<F>, received: &mut Vec<Option<F>>, parity: usize) {
+    for arc in (parity..bcc.params().mu).step_by(2) {
+        assert!(decode_local_arc(bcc, arc, received), "BCC arc {arc} decode failed");
+    }
+}
+
+fn time_bcc_reconstruction_phases(
+    bcc: &FftBlockCirculantCode<F>,
+    input: &[Option<F>],
+    expected: &[F],
+    first_parity: usize,
+    repetitions: usize,
+) -> (usize, usize, f64, f64, f64) {
+    let params = bcc.params();
+    let second_parity = 1 - first_parity;
+    let mut first_times = Vec::with_capacity(repetitions);
+    let mut second_times = Vec::with_capacity(repetitions);
+    let mut total_times = Vec::with_capacity(repetitions);
+    let mut reused_downloads = 0;
+    let mut reused_recovered = 0;
+
+    for repetition in 0..=repetitions {
+        let mut received = input.to_vec();
+        let start = Instant::now();
+        decode_bcc_arc_set(bcc, &mut received, first_parity);
+        let first = ms(start.elapsed());
+
+        if repetition == 0 {
+            for arc in (second_parity..params.mu).step_by(2) {
+                let next = (arc + 1) % params.mu;
+                assert!(params.parity_block(arc).iter().all(|&p| received[p].is_none()));
+                for p in params.info_block(arc).into_iter().chain(params.info_block(next)) {
+                    assert_eq!(received[p], Some(expected[p]), "missing decoded overlap");
+                    if input[p].is_some() {
+                        reused_downloads += 1;
+                    } else {
+                        reused_recovered += 1;
+                    }
+                }
+            }
+            assert_eq!(reused_downloads + reused_recovered, params.k());
+        }
+
+        let start = Instant::now();
+        decode_bcc_arc_set(bcc, &mut received, second_parity);
+        let second = ms(start.elapsed());
+        if repetition > 0 {
+            first_times.push(first);
+            second_times.push(second);
+            total_times.push(first + second);
+        }
+        assert!(received.iter().zip(expected).all(|(&symbol, &value)| symbol == Some(value)), "whole-codeword mismatch");
+    }
+
+    let median = |mut times: Vec<f64>| {
+        times.sort_by(f64::total_cmp);
+        (times[(repetitions - 1) / 2] + times[repetitions / 2]) / 2.0
+    };
+    (reused_downloads, reused_recovered, median(first_times), median(second_times), median(total_times))
+}
+
 fn run_matched_reconstruction(repetitions: usize) {
     const K: usize = 4096;
@@ -470,4 +531,6 @@
     assert!(repetitions > 0, "REPS must be positive");
     let selective = std::env::var("KZG_SELECTIVE_RECONSTRUCTION").as_deref() == Ok("1");
+    let phases = std::env::var("KZG_BCC_RECONSTRUCTION_PHASES").as_deref() == Ok("1");
+    assert!(!phases || selective, "phase reporting requires selective reconstruction");
 
     let omega = K / MU;
@@ -489,6 +552,10 @@
     let mut rng = StdRng::seed_from_u64(20261215);
 
-    let download_column = if selective { ",downloaded_indices" } else { "" };
-    println!("scheme,k,n,mu,k0,p,global_erasures,downloaded_symbols,trial,reconstruct_ms,reps,erased_indices{download_column}");
+    if phases {
+        println!("trial,k,n,mu,k0,global_erasures,first_arc_parity,first_arcs,first_download_symbols,first_decode_ms,second_arcs,second_download_symbols,second_shared_from_download,second_shared_recovered,second_decode_ms,total_decode_ms,reps,erased_indices");
+    } else {
+        let download_column = if selective { ",downloaded_indices" } else { "" };
+        println!("scheme,k,n,mu,k0,p,global_erasures,downloaded_symbols,trial,reconstruct_ms,reps,erased_indices{download_column}");
+    }
     for trial in 1..=10 {
         let mut erased: Vec<_> = (0..N).collect();
@@ -534,4 +601,14 @@
         };
 
+        if phases {
+            let parity = first_parity.expect("expected an alternating set of arcs");
+            let downloaded = bcc_input.iter().flatten().count();
+            let (reused_downloads, reused_recovered, first_ms, second_ms, total_ms) =
+                time_bcc_reconstruction_phases(&bcc, &bcc_input, &bcc_word, parity, repetitions);
+            let arc_count = MU / 2;
+            println!("{trial},{K},{N},{MU},{K0},{ERASURES},{parity},{arc_count},{downloaded},{first_ms:.6},{arc_count},0,{reused_downloads},{reused_recovered},{second_ms:.6},{total_ms:.6},{repetitions},{indices}");
+            continue;
+        }
+
         let mut schemes = ["BCC", "2D-RS"];
         if trial % 2 == 0 {
@@ -544,7 +621,5 @@
                         let mut recovered = bcc_input.clone();
                         for phase in [parity, 1 - parity] {
-                            for arc in (phase..MU).step_by(2) {
-                                assert!(decode_local_arc(&bcc, arc, &mut recovered), "BCC arc decode failed");
-                            }
+                            decode_bcc_arc_set(&bcc, &mut recovered, phase);
                         }
                         recovered.into_iter().map(|v| v.expect("unrecovered BCC symbol")).collect()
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
out=$(mktemp -d "results/bcc-reconstruction-phases-XXXXXXXX")

echo "Timing both BCC decoding phases after 128 random erasures"
KZG_MATCHED_STORAGE_RECONSTRUCTION=1 KZG_SELECTIVE_RECONSTRUCTION=1 KZG_BCC_RECONSTRUCTION_PHASES=1 REPS=10 \
    ./target/release/examples/kzg_reconstruction > "$out/bcc-reconstruction-phases.csv"

python3 - "$out" <<'VERIFY'
from pathlib import Path
from statistics import median
import csv
import math
import sys

out = Path(sys.argv[1])
with (out / "bcc-reconstruction-phases.csv").open(newline="") as source:
    rows = list(csv.DictReader(source))

assert len(rows) == 10 and {int(row["trial"]) for row in rows} == set(range(1, 11))
expected = {
    "k": "4096", "n": "16384", "mu": "128", "k0": "64", "global_erasures": "128",
    "first_arcs": "64", "first_download_symbols": "4096", "second_arcs": "64",
    "second_download_symbols": "0", "reps": "10",
}
seen = set()
for row in rows:
    assert all(row[key] == value for key, value in expected.items()), f"Unexpected setup or counts in trial {row['trial']}"
    assert row["first_arc_parity"] in {"0", "1"}
    mask = frozenset(map(int, row["erased_indices"].split()))
    assert len(mask) == 128 and all(0 <= p < 16384 for p in mask)
    assert mask not in seen, "Repeated an erasure mask"
    seen.add(mask)
    downloaded = int(row["second_shared_from_download"])
    recovered = int(row["second_shared_recovered"])
    assert downloaded >= 0 and recovered >= 0 and downloaded + recovered == 4096
    assert all(math.isfinite(float(row[key])) and float(row[key]) > 0
               for key in ("first_decode_ms", "second_decode_ms", "total_decode_ms"))

def med(key):
    return median(float(row[key]) for row in rows)

with (out / "bcc-reconstruction-phases-summary.csv").open("w", newline="") as target:
    summary = csv.writer(target)
    summary.writerow(["phase", "arc_decodes", "downloaded_symbols", "download_kib", "reused_shared_symbols",
                      "previously_downloaded_median", "previously_reconstructed_median", "decode_ms"])
    downloaded = med("second_shared_from_download")
    recovered = med("second_shared_recovered")
    summary.writerow(["Alternating arcs", 64, 4096, 128, 0, 0, 0, f"{med('first_decode_ms'):.6f}"])
    summary.writerow(["Remaining arcs", 64, 0, 0, 4096, downloaded, recovered, f"{med('second_decode_ms'):.6f}"])
    summary.writerow(["Total", 128, 4096, 128, 4096, downloaded, recovered, f"{med('total_decode_ms'):.6f}"])
VERIFY

echo "Verified both decoding phases. Results saved to $repo/$out"
