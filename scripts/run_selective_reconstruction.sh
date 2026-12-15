#!/usr/bin/env bash
set -euo pipefail

repo=${BCC_BENCH_REPO:-"$HOME/bcc-das-benchmark"}
cd "$repo"

# Apply after run_matched_storage_reconstruction.sh has installed the full-download benchmark.
apply_benchmark_patch() {
    git apply "$@" <<'BENCHMARK_PATCH'
--- a/benchmarks/kzg_reconstruction.rs
+++ b/benchmarks/kzg_reconstruction.rs
@@ -469,4 +469,5 @@
     const ERASURES: usize = 2 * P;
     assert!(repetitions > 0, "REPS must be positive");
+    let selective = std::env::var("KZG_SELECTIVE_RECONSTRUCTION").as_deref() == Ok("1");
 
     let omega = K / MU;
@@ -488,5 +489,6 @@
     let mut rng = StdRng::seed_from_u64(20261215);
 
-    println!("scheme,k,n,mu,k0,p,global_erasures,downloaded_symbols,trial,reconstruct_ms,reps,erased_indices");
+    let download_column = if selective { ",downloaded_indices" } else { "" };
+    println!("scheme,k,n,mu,k0,p,global_erasures,downloaded_symbols,trial,reconstruct_ms,reps,erased_indices{download_column}");
     for trial in 1..=10 {
         let mut erased: Vec<_> = (0..N).collect();
@@ -495,10 +497,40 @@
         erased.sort_unstable();
         let indices = erased.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
-        let mut bcc_input: Vec<_> = bcc_word.iter().copied().map(Some).collect();
-        let mut rs_input: Vec<_> = rs_word.iter().copied().map(Some).collect();
+        let mut unavailable = vec![false; N];
         for &position in &erased {
-            bcc_input[position] = None;
-            rs_input[position] = None;
-        }
+            unavailable[position] = true;
+        }
+
+        let (bcc_input, rs_input, first_parity) = if selective {
+            // Alternating arcs have disjoint supports and cover all data symbols.
+            let helpers: Vec<Vec<usize>> = (0..MU).map(|arc| {
+                bcc.params().local_support(arc).into_iter()
+                    .filter(|&p| !unavailable[p]).take(K0).collect()
+            }).collect();
+            let parity = (0..2).find(|&p| helpers.iter().skip(p).step_by(2).all(|h| h.len() == K0))
+                .expect("neither alternating set of BCC arcs is locally decodable");
+            let mut bcc_input = vec![None; N];
+            for &position in helpers.iter().skip(parity).step_by(2).flatten() {
+                assert!(bcc_input[position].replace(bcc_word[position]).is_none());
+            }
+
+            // Any K0 decodable rows supply K0 evaluations for every column.
+            let rows = (0..ROW_LEN).map(|row| {
+                (row * ROW_LEN..(row + 1) * ROW_LEN)
+                    .filter(|&p| !unavailable[p]).take(K0).collect::<Vec<_>>()
+            }).filter(|h| h.len() == K0).take(K0);
+            let mut rs_input = vec![None; N];
+            for position in rows.flatten() {
+                assert!(rs_input[position].replace(rs_word[position]).is_none());
+            }
+            assert_eq!(bcc_input.iter().flatten().count(), K);
+            assert_eq!(rs_input.iter().flatten().count(), K);
+            (bcc_input, rs_input, Some(parity))
+        } else {
+            let available_word = |word: &[F]| -> Vec<Option<F>> {
+                word.iter().zip(&unavailable).map(|(&value, &missing)| (!missing).then_some(value)).collect()
+            };
+            (available_word(&bcc_word), available_word(&rs_word), None)
+        };
 
         let mut schemes = ["BCC", "2D-RS"];
@@ -507,16 +539,34 @@
         }
         for scheme in schemes {
-            let (mu, downloaded, elapsed) = if scheme == "BCC" {
+            let (mu, supplied, elapsed) = if scheme == "BCC" {
                 let elapsed = time_matched_reconstruction(&bcc_word, repetitions, || {
-                    decode_distributed_timed(&bcc, &bcc_input).expect("BCC reconstruction failed").0
+                    if let Some(parity) = first_parity {
+                        let mut recovered = bcc_input.clone();
+                        for phase in [parity, 1 - parity] {
+                            for arc in (phase..MU).step_by(2) {
+                                assert!(decode_local_arc(&bcc, arc, &mut recovered), "BCC arc decode failed");
+                            }
+                        }
+                        recovered.into_iter().map(|v| v.expect("unrecovered BCC symbol")).collect()
+                    } else {
+                        decode_distributed_timed(&bcc, &bcc_input).expect("BCC reconstruction failed").0
+                    }
                 });
-                ("128", bcc_input.iter().flatten().count(), elapsed)
+                ("128", &bcc_input, elapsed)
             } else {
                 let elapsed = time_matched_reconstruction(&rs_word, repetitions, || {
                     rs2d_decode(ROW_LEN, &line, &rs_input).0
                 });
-                ("", rs_input.iter().flatten().count(), elapsed)
+                ("", &rs_input, elapsed)
             };
-            println!("{scheme},{K},{N},{mu},{K0},{P},{ERASURES},{downloaded},{trial},{elapsed:.6},{repetitions},{indices}");
+            let downloaded = supplied.iter().flatten().count();
+            let download_log = if selective {
+                let positions = supplied.iter().enumerate().filter(|(_, value)| value.is_some())
+                    .map(|(p, _)| p.to_string()).collect::<Vec<_>>().join(" ");
+                format!(",{positions}")
+            } else {
+                String::new()
+            };
+            println!("{scheme},{K},{N},{mu},{K0},{P},{ERASURES},{downloaded},{trial},{elapsed:.6},{repetitions},{indices}{download_log}");
         }
     }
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
out=$(mktemp -d "results/selective-reconstruction-XXXXXXXX")

echo "Timing reconstruction from selected symbols after 128 shared random erasures"
KZG_MATCHED_STORAGE_RECONSTRUCTION=1 KZG_SELECTIVE_RECONSTRUCTION=1 REPS=10 \
    ./target/release/examples/kzg_reconstruction > "$out/selective-reconstruction.csv"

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
with (out / "selective-reconstruction.csv").open(newline="") as source:
    for row in csv.DictReader(source):
        scheme, trial = row["scheme"], int(row["trial"])
        assert 1 <= trial <= 10 and scheme not in paired[trial]
        assert row["k"] == "4096" and row["n"] == "16384" and row["k0"] == "64"
        assert row["mu"] == schemes[scheme] and row["reps"] == "10"
        assert row["p"] == "64" and row["global_erasures"] == "128"
        downloaded = int(row["downloaded_symbols"])
        assert downloaded == 4096, f"Unexpected download count for {scheme} in trial {trial}"
        mask = frozenset(map(int, row["erased_indices"].split()))
        assert len(mask) == 128 and all(0 <= p < 16384 for p in mask)
        selected = tuple(map(int, row["downloaded_indices"].split()))
        assert len(selected) == len(set(selected)) == downloaded
        assert all(0 <= p < 16384 for p in selected) and not mask.intersection(selected)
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

with (out / "selective-reconstruction-summary.csv").open("w", newline="") as target:
    summary = csv.writer(target)
    summary.writerow(["scheme", "k", "n", "mu", "k0", "local_erasures_p", "global_erasures_2p", "downloaded_symbols", "reconstruction_download_kib", "reconstruct_ms"])
    for scheme, mu in schemes.items():
        summary.writerow([scheme, 4096, 16384, mu, 64, 64, 128, counts[scheme], f"{counts[scheme]*32/1024:.2f}", f"{median(timings[scheme]):.6f}"])
VERIFY

echo "Verified shared erasure positions and download counts. Results saved to $repo/$out"
