#!/usr/bin/env bash
set -euo pipefail

repo=${BCC_BENCH_REPO:-"$HOME/bcc-das-benchmark"}
cd "$repo"

# Add the matched-storage workload to the existing benchmark example.
apply_benchmark_patch() {
    git apply "$@" <<'BENCHMARK_PATCH'
--- a/benchmarks/kzg_reconstruction.rs
+++ b/benchmarks/kzg_reconstruction.rs
@@ -341,3 +341,109 @@
 
+fn time_equal_storage_decode(
+    domain: &Radix2EvaluationDomain<F>,
+    helpers: &[(usize, F)],
+    erased: &[(usize, F)],
+    repetitions: usize,
+) -> f64 {
+    let mut received = vec![None; domain.size()];
+    for &(position, symbol) in helpers {
+        assert!(received[position].replace(symbol).is_none(), "duplicate helper position");
+    }
+    assert!(erased.iter().all(|&(position, _)| received[position].is_none()));
+
+    let offset = find_offset_outside_domain(domain);
+    let mut times = Vec::with_capacity(repetitions);
+    for repetition in 0..=repetitions {
+        let start = Instant::now();
+        let decoded = fft_erasure_decode(domain, helpers.len(), offset, &received)
+            .expect("local repair failed");
+        let elapsed = ms(start.elapsed());
+        if repetition > 0 {
+            times.push(elapsed);
+        }
+        for &(position, expected) in erased {
+            assert_eq!(decoded[position], expected, "repair mismatch at FFT index {position}");
+        }
+    }
+    times.sort_by(f64::total_cmp);
+    (times[(times.len() - 1) / 2] + times[times.len() / 2]) / 2.0
+}
+
+fn run_equal_storage_repair(repetitions: usize) {
+    const K: usize = 4096;
+    const N: usize = 16384;
+    const MU: usize = 128;
+    const K0: usize = 64;
+    const ROW_LEN: usize = 128;
+    const ALIGNED_BLOCK: usize = 64;
+    const MASKS: usize = 10;
+    assert!(repetitions > 0, "REPS must be positive");
+
+    let omega = K / MU;
+    let rho = N / MU - omega;
+    let bcc = FftBlockCirculantCode::<F>::new(BcParams { mu: MU, omega, rho });
+    let params = bcc.params();
+    let rs2d = FftTwoDRsCode::<F>::new(ROW_LEN, K0);
+    assert_eq!((params.k(), params.n(), params.k0()), (K, N, K0));
+    assert_eq!((rs2d.k(), rs2d.n(), rs2d.k0()), (K, N, K0));
+    assert_eq!(params.period(), ROW_LEN);
+
+    let message = block_circulant_codes::benchmark_config::MasterInput::generate(
+        K,
+        block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED"),
+    )
+    .embed::<F>();
+    let bcc_word = bcc.encode(&message).expect("BCC encoding failed");
+    let rs_word = rs2d.encode(&message).expect("2D-RS encoding failed");
+    let bcc_domain = Radix2EvaluationDomain::<F>::new(params.num_eval_points()).unwrap();
+    let rs_domain = Radix2EvaluationDomain::<F>::new(ROW_LEN).unwrap();
+
+    let block_start = ALIGNED_BLOCK * ROW_LEN;
+    let positions = block_start..block_start + ROW_LEN;
+    let arc_support = params.local_support(ALIGNED_BLOCK);
+    for p in positions.clone() {
+        assert!(arc_support.contains(&p), "selected position lies outside the BCC arc");
+        assert_eq!(bcc.eval_point(p), bcc_domain.element(bcc.domain_index(p)));
+    }
+
+    let mut rng = StdRng::seed_from_u64(20261214);
+    println!("scheme,k,n,mu,n0,k0,local_parity,fft_domain,trial,erased_symbols,helper_symbols,median_ms,reps,erased_indices,helper_indices");
+    for trial in 1..=MASKS {
+        let mut shuffled: Vec<_> = positions.clone().collect();
+        shuffled.shuffle(&mut rng);
+        let mut erased = shuffled[..K0].to_vec();
+        let mut helpers = shuffled[K0..].to_vec();
+        erased.sort_unstable();
+        helpers.sort_unstable();
+        let erased_indices = erased.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
+        let helper_indices = helpers.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
+
+        let mut configurations = [
+            ("BCC", "128", params.n0(), &bcc_domain, &bcc_word),
+            ("2D-RS", "", ROW_LEN, &rs_domain, &rs_word),
+        ];
+        if trial % 2 == 0 {
+            configurations.reverse();
+        }
+        for (scheme, mu, n0, domain, word) in configurations {
+            let local_symbols = |indices: &[usize]| -> Vec<_> {
+                indices.iter().map(|&p| {
+                    let fft_index = if scheme == "BCC" { bcc.domain_index(p) } else { p % ROW_LEN };
+                    (fft_index, word[p])
+                }).collect()
+            };
+            let elapsed = time_equal_storage_decode(
+                domain, &local_symbols(&helpers), &local_symbols(&erased), repetitions,
+            );
+            println!("{scheme},{K},{N},{mu},{n0},{K0},{},{},{trial},{K0},{K0},{elapsed:.6},{repetitions},{erased_indices},{helper_indices}", n0 - K0, domain.size());
+        }
+    }
+}
+
 fn main() {
+    if std::env::var("KZG_MATCHED_STORAGE_REPAIR").as_deref() == Ok("1") {
+        let repetitions = std::env::var("REPS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
+        run_equal_storage_repair(repetitions);
+        return;
+    }
     let reps: usize = std::env::var("REPS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
BENCHMARK_PATCH
}

if ! apply_benchmark_patch --reverse --check 2>/dev/null; then
    apply_benchmark_patch --check
    apply_benchmark_patch
fi

cargo build --release --example kzg_reconstruction

export RAYON_NUM_THREADS=1
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001
unset KZG_EQUAL_LOCAL_RATE KZG_MATCHED_LOCAL_REPAIR KZG_ERASURE_P KZG_FIXED_ERASURES
mkdir -p results
out=$(mktemp -d "results/matched-storage-repair-XXXXXXXX")

echo "Timing local repair at global rate 1/4 and local dimension 64"
KZG_MATCHED_STORAGE_REPAIR=1 REPS=10 ./target/release/examples/kzg_reconstruction > "$out/matched-storage-repair.csv"

python3 - "$out" <<'VERIFY'
from collections import defaultdict
from pathlib import Path
from statistics import median
import csv
import math
import sys

out = Path(sys.argv[1])
geometry = {"BCC": ("128", 160, 96, 256), "2D-RS": ("", 128, 64, 128)}
block = set(range(8192, 8320))
paired = defaultdict(dict)
with (out / "matched-storage-repair.csv").open(newline="") as source:
    for row in csv.DictReader(source):
        scheme, trial = row["scheme"], int(row["trial"])
        mu, n0, parity, fft = geometry[scheme]
        assert 1 <= trial <= 10 and scheme not in paired[trial]
        assert row["k"] == "4096" and row["n"] == "16384" and row["k0"] == "64"
        assert row["mu"] == mu and int(row["n0"]) == n0
        assert int(row["local_parity"]) == parity and int(row["fft_domain"]) == fft
        assert row["erased_symbols"] == row["helper_symbols"] == "64" and row["reps"] == "10"
        erased = frozenset(map(int, row["erased_indices"].split()))
        helpers = frozenset(map(int, row["helper_indices"].split()))
        assert len(erased) == len(helpers) == 64 and erased | helpers == block
        elapsed = float(row["median_ms"])
        assert math.isfinite(elapsed) and elapsed > 0
        paired[trial][scheme] = (erased, helpers, elapsed)

assert set(paired) == set(range(1, 11)), "Expected ten paired trials"
seen = set()
values = defaultdict(list)
for trial, result in paired.items():
    assert set(result) == set(geometry)
    assert result["BCC"][:2] == result["2D-RS"][:2], f"Erased or helper positions differ in trial {trial}"
    erased = result["BCC"][0]
    assert erased not in seen, "Repeated an erasure mask"
    seen.add(erased)
    for scheme, (_, _, elapsed) in result.items():
        values[scheme].append(elapsed)

with (out / "matched-storage-repair-summary.csv").open("w", newline="") as target:
    summary = csv.writer(target)
    summary.writerow(["scheme", "k", "n", "global_rate", "mu", "n0", "k0", "local_parity", "fft_domain", "erasures", "helpers", "repair_ms"])
    for scheme, (mu, n0, parity, fft) in geometry.items():
        summary.writerow([scheme, 4096, 16384, "1/4", mu, n0, 64, parity, fft, 64, 64, f"{median(values[scheme]):.6f}"])
VERIFY

echo "Verified the shared erasure and helper positions. Results saved to $repo/$out"
