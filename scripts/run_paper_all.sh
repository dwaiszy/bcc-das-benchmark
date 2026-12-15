#!/bin/bash
# Re-runs every benchmark behind the paper's Sections 5.2 and 5.3 in ONE session, sequentially (single thread each),
# with the optimized openings: BCC+KZG aggregates the 2*mu overlap openings at r into one proof (consistency_overhead),
# BCC+WHIR commits to the mu quotients as one batched commitment (whir_consistency). WHIR: internal rate 1/8,
# folding = log2 k0. The previous results are copied to results/prev_<timestamp> first.
set -e
cd "$(dirname "$0")/.."
cargo build --release --examples
SNAP=results/prev_$(date +%Y%m%d_%H%M); mkdir -p $SNAP
for d in kzg_all kzg_all_aggregated whir_frida_omega8_tuned whir_omega16_tuned whir_omega32_tuned; do
    if [ -d results/$d ]; then cp -r results/$d $SNAP/; fi   # nothing to keep on a fresh clone
done
echo "[$(date +%T)] KZG DAS runs"; ./scripts/run_kzg_all.sh
echo "[$(date +%T)] KZG overlap check (aggregated opening)"; ./scripts/run_kzg_cons_agg.sh
echo "[$(date +%T)] WHIR omega=8 + FRIDA"; python3 scripts/run_whir_frida_omega8_tuned.py
echo "[$(date +%T)] WHIR omega=16"; python3 scripts/run_whir_omega16_tuned.py
echo "[$(date +%T)] WHIR omega=32"; python3 scripts/run_whir_omega32_tuned.py
echo "[$(date +%T)] repair/reconstruction"
./scripts/run_whir_frida_omega8_recon.sh; ./scripts/run_whir_omega16_recon.sh; ./scripts/run_whir_omega32_recon.sh
cp results/whir_frida_omega8/recon.csv results/whir_frida_omega8_tuned/recon.csv
cp results/whir_omega16/recon.csv results/whir_omega16_tuned/recon.csv
cp results/whir_omega32/recon.csv results/whir_omega32_tuned/recon.csv
echo "[$(date +%T)] tables"
KZG_RESULTS=kzg_all_aggregated python3 scripts/make_kzg_tables.py > /dev/null
WHIR_RESULTS_SUFFIX=_tuned python3 scripts/make_fig2_data.py > /dev/null
python3 - <<'PY'
import csv
rows=list(csv.DictReader(open("results/fixed_omega_vs_frida_tuned.csv")))
b=list(csv.DictReader(open("results/whir_omega16_tuned/omega16.csv")))
fr=[r for r in rows if r["series"]=="FRIDA"]; cols=list(rows[0].keys())
w=csv.DictWriter(open("results/fixed_omega16_vs_frida_tuned.csv","w",newline=""),fieldnames=cols,extrasaction="ignore"); w.writeheader(); w.writerows(b+fr)
PY
echo "[$(date +%T)] ALL DONE"
