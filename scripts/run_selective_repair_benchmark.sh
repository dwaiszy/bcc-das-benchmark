#!/usr/bin/env bash
set -euo pipefail

repo=${BCC_BENCH_REPO:-"$HOME/bcc-das-benchmark"}
cd "$repo"

export RAYON_NUM_THREADS=1
export DAS_BENCH_INPUT_SEED=0000000000000000000000000000000000000000000000000000000000000001

cargo build --release --example selective_repair

mkdir -p results
out=results/selective_repair_section53
mkdir -p "$out"

./target/release/examples/selective_repair > "$out/raw.csv"

python3 - "$out" <<'PY'
import csv, sys
from pathlib import Path
from statistics import median

out = Path(sys.argv[1])
with (out / "raw.csv").open(newline="") as f:
    reader = csv.DictReader(f)
    fields = list(reader.fieldnames)
    rows = list(reader)

fields += ["downloaded_positions", "reused_overlap_positions"]

def indices(row):
    return set(map(int, row["erased_positions"].split()))

for row in rows:
    erased = indices(row)
    scheme = row["scheme"]
    downloaded = set()
    reused = set()
    m = int(row["m"])

    if row["workload"] == "neighbouring-chain" and scheme == "BCC":
        start = 64 if m == 2 else (128 if m == 4 else 120)
        start = min(start, 256 - m)
        for arc in range(start, start + m):
            base = arc * 64
            parity_count = 32 if arc == start else 16
            downloaded.update(range(base + 16, base + 16 + parity_count))
        for arc in range(start + 1, start + m):
            reused.update(range(arc * 64, arc * 64 + 16))
    elif row["workload"] == "stored-blocks" and scheme == "BCC":
        lost = sorted({p // 64 for p in erased})
        for block in lost:
            prev = (block - 1) % 256
            nxt = (block + 1) % 256
            downloaded.update(range(prev * 64, prev * 64 + 16))
            downloaded.update(range(prev * 64 + 16, prev * 64 + 32))
            downloaded.update(range(nxt * 64, nxt * 64 + 16))
            reused.update(range(block * 64, block * 64 + 16))
    elif row["workload"] == "consecutive-stored-blocks" and scheme == "BCC":
        downloaded.update(p for p in range(16384) if p not in erased)
    elif scheme == "global-RS":
        downloaded.update(p for p in range(16384) if p not in erased)
        downloaded = set(sorted(downloaded)[:4096])

    row["downloaded_positions"] = " ".join(map(str, sorted(downloaded)))
    row["reused_overlap_positions"] = " ".join(map(str, sorted(reused)))

with (out / "raw.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

fields = [
    "workload","scheme","k","n","omega","mu","k0","rho","n0","m",
    "distinct_downloaded_symbols","payload_bytes","local_decodes",
    "decoding_rounds","median_decode_ms","complete"
]
with (out / "summary.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    for row in rows:
        w.writerow({
            name: row[name] for name in fields
        })

print(out / "raw.csv")
print(out / "summary.csv")
PY
