#!/usr/bin/env bash
set -euo pipefail

repo=${BCC_BENCH_REPO:-"$HOME/bcc-das-benchmark"}
cd "$repo"

# Add the matched-mask mode to the existing example. Apply the patch once.
apply_benchmark_patch() {
    git apply "$@" <<'BENCHMARK_PATCH'
--- a/benchmarks/kzg_reconstruction.rs
+++ b/benchmarks/kzg_reconstruction.rs
@@ -107,6 +107,137 @@
     }
     assert!(m.iter().all(|v| v.is_some()), "2D-RS decode failed");
     (m.into_iter().map(Option::unwrap).collect(), total, crit, decodes)
+}
+
+fn group_erasures(
+    mask: &[usize],
+    group_count: usize,
+    group_of: impl Fn(usize) -> usize,
+) -> Vec<Vec<usize>> {
+    let mut groups = vec![Vec::new(); group_count];
+    for &position in mask {
+        groups[group_of(position)].push(position);
+    }
+    groups
+}
+
+fn measure_repair(
+    codeword: &[F],
+    mask: &[usize],
+    reps: usize,
+    mut repair: impl FnMut(&mut Vec<Option<F>>) -> usize,
+) -> (f64, usize) {
+    let mut received: Vec<_> = codeword.iter().copied().map(Some).collect();
+    for &position in mask {
+        received[position] = None;
+    }
+    let mut times = Vec::with_capacity(reps + 1);
+    let mut decode_count = 0;
+    for _ in 0..=reps {
+        let mut attempt = received.clone();
+        let start = Instant::now();
+        decode_count = repair(&mut attempt);
+        times.push(ms(start.elapsed()));
+        for &position in mask {
+            assert_eq!(
+                attempt[position],
+                Some(codeword[position]),
+                "repair mismatch at {position}",
+            );
+        }
+    }
+    (med(times), decode_count)
+}
+
+fn run_matched_repairs(
+    bcc: &FftBlockCirculantCode<F>,
+    bcc_word: &[F],
+    rs_word: &[F],
+    line: &Line,
+    mu: usize,
+    reps: usize,
+) {
+    let n = bcc_word.len();
+    let k = n / 4;
+    let width = line.domain.size();
+    let period = n / mu;
+    assert_eq!(n, 16384, "matched repair workloads use k=4096");
+    assert!(reps > 0, "REPS must be positive");
+    let mut rng = StdRng::seed_from_u64(20261214);
+    let mut masks = vec![(n / 2..n / 2 + 64).collect::<Vec<_>>()];
+    for _ in 0..10 {
+        let mut positions: Vec<usize> = (0..n).collect();
+        positions.shuffle(&mut rng);
+        positions.truncate(128);
+        positions.sort_unstable();
+        assert!(!masks.contains(&positions), "duplicate erasure mask");
+        masks.push(positions);
+    }
+
+    println!("k,mu,scenario,trial,scheme,axis,lost_symbols,affected_rows,affected_columns,local_decodes,one_node_ms,reps,erased_indices");
+    for (trial, mask) in masks.iter().enumerate() {
+        let scenario = if trial == 0 { "single_local_64" } else { "random_128" };
+        let lost_symbols = mask.len();
+        let indices = mask.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
+        let arcs = group_erasures(mask, mu, |p| p / period);
+        let rows = group_erasures(mask, width, |p| p / width);
+        let columns = group_erasures(mask, width, |p| p % width);
+        let affected_rows = rows.iter().filter(|group| !group.is_empty()).count();
+        let affected_columns = columns.iter().filter(|group| !group.is_empty()).count();
+        if trial == 0 {
+            assert_eq!(affected_rows, 1, "64-erasure mask must fit in one row");
+            assert_eq!(arcs.iter().filter(|group| !group.is_empty()).count(), 1);
+        }
+
+        let (time, decodes) = measure_repair(bcc_word, mask, reps, |received| {
+            let mut decodes = 0;
+            for (arc, erased) in arcs.iter().enumerate() {
+                if erased.iter().any(|&p| received[p].is_none()) {
+                    assert!(decode_local_arc(bcc, arc, received), "BCC local decode failed");
+                    decodes += 1;
+                }
+            }
+            decodes
+        });
+        println!("{k},{mu},{scenario},{trial},BCC+KZG,arc,{lost_symbols},{affected_rows},{affected_columns},{decodes},{time:.3},{reps},{indices}");
+
+        for (axis, groups) in [("row", &rows), ("column", &columns)] {
+            if trial == 0 && axis == "column" {
+                continue;
+            }
+            assert!(
+                groups.iter().all(|group| group.len() <= width - line.k0),
+                "2D-RS line exceeds its erasure budget",
+            );
+            let (time, decodes) = measure_repair(rs_word, mask, reps, |received| {
+                let mut decodes = 0;
+                for (line_index, erased) in groups.iter().enumerate() {
+                    if erased.is_empty() {
+                        continue;
+                    }
+                    let input: Vec<_> = (0..width)
+                        .map(|i| {
+                            let p = if axis == "row" {
+                                line_index * width + i
+                            } else {
+                                i * width + line_index
+                            };
+                            received[p]
+                        })
+                        .collect();
+                    let repaired = fft_erasure_decode(&line.domain, line.k0, line.offset, &input)
+                        .expect("2D-RS local decode");
+                    for &p in erased {
+                        let i = if axis == "row" { p % width } else { p / width };
+                        received[p] = Some(repaired[i]);
+                    }
+                    decodes += 1;
+                }
+                decodes
+            });
+            println!("{k},{mu},{scenario},{trial},2D-RS+KZG,{axis},{lost_symbols},{affected_rows},{affected_columns},{decodes},{time:.3},{reps},{indices}");
+        }
+    }
 }
 
 fn main() {
@@ -160,6 +291,11 @@
     assert_eq!(cw.len(), n);
     assert_eq!(cw2.len(), n);
 
+    if std::env::var("KZG_MATCHED_LOCAL_REPAIR").as_deref() == Ok("1") {
+        run_matched_repairs(&bcc, &cw, &cw2, &line, mu, reps);
+        return;
+    }
+
     println!("k,mu,scheme,scenario,lost_symbols,downloaded_symbols,local_decodes,one_node_ms,per_node_ms,reps");
 
     // ---------------- local repair ----------------
BENCHMARK_PATCH
}

if ! apply_benchmark_patch --reverse --check 2>/dev/null; then
    apply_benchmark_patch --check
    apply_benchmark_patch
fi

cargo build --release --example kzg_reconstruction

export RAYON_NUM_THREADS=1
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001
unset KZG_ERASURE_P KZG_FIXED_ERASURES

mkdir -p results
out=$(mktemp -d "results/table4-matched-repair-XXXXXXXX")
for mu in 4 16 64; do
    echo "Running matched local repair for mu=$mu"
    KZG_MATCHED_LOCAL_REPAIR=1 K=4096 MU="$mu" REPS=10 \
        ./target/release/examples/kzg_reconstruction > "$out/mu${mu}.csv"
done

awk 'FNR == 1 && NR != 1 { next } { print }' \
    "$out/mu4.csv" "$out/mu16.csv" "$out/mu64.csv" > "$out/matched-local-repair.csv"

python3 - "$out/matched-local-repair.csv" <<'VERIFY'
import csv
import sys
from collections import defaultdict

with open(sys.argv[1], newline="") as source:
    trials = defaultdict(list)
    for row in csv.DictReader(source):
        trials[int(row["trial"])].append(row)

assert set(trials) == set(range(11)), "Expected a 64-erasure test and ten 128-erasure trials"
seen_masks = set()
for trial, rows in trials.items():
    expected_axes = {("BCC+KZG", "arc"), ("2D-RS+KZG", "row")}
    if trial:
        expected_axes.add(("2D-RS+KZG", "column"))
    expected_configs = {(mu, scheme, axis) for mu in ("4", "16", "64") for scheme, axis in expected_axes}
    assert len(rows) == len(expected_configs), f"Wrong number of results in trial {trial}"
    assert {(row["mu"], row["scheme"], row["axis"]) for row in rows} == expected_configs
    masks = {tuple(map(int, row["erased_indices"].split())) for row in rows}
    assert len(masks) == 1, f"Trial {trial} did not use one shared erasure mask"
    mask, = masks
    expected_count = 128 if trial else 64
    assert len(mask) == len(set(mask)) == expected_count
    assert mask not in seen_masks, f"Trial {trial} repeated an earlier erasure mask"
    seen_masks.add(mask)
    assert all(int(row["lost_symbols"]) == expected_count for row in rows)
    if trial == 0:
        assert all(row["local_decodes"] == "1" for row in rows)
VERIFY

echo "Verified the shared erasure masks. Results saved to $repo/$out/matched-local-repair.csv"
