# Section 5.3: builds results/fixed_omega_vs_frida.csv (Fig. 2 data, omega=8 vs FRIDA, plus the omega=16 rows)
# and results/whir_omega16/omega16.csv from the raw runs of the run_whir_* scripts. Medians over 10 runs.
# BCC prover = encode + commit + opening proofs for every position + overlap consistency check.
# BCC verification and download include the overlap consistency check, with the mu quotients
# committed in one batched WHIR commitment and opened at r by one proof (consistency_batched_*).
# FRIDA repair/reconstruction = RS decoding from k symbols (no locality), mean of the two RS timings.
import csv, os, statistics as st
R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")
F = lambda x, f: float(x[f])
med = lambda xs, fn: st.median(fn(x) for x in xs)
COLS = ["series", "omega", "k", "mu", "samples", "proof_bytes", "repair_symbols", "repair_ms", "reconstruct_ms",
        "reconstruct_one_node_ms", "per_client_kib", "prover_ms", "verify_ms"]

def load(d):
    return list(csv.DictReader(open(os.path.join(R, d, "raw.csv")))), list(csv.DictReader(open(os.path.join(R, d, "recon.csv"))))

def rc(rec, k, sc, col):
    return [float(r[col]) for r in rec if r["k"] == str(k) and r["scenario"] == sc][0]

def bcc_row(rows, rec, omega, k):
    b = [x for x in rows if x["scheme"] == "b" and x["k"] == str(k)]
    return {"series": f"BCC+WHIR-JB, arc size {omega}", "omega": omega, "k": k, "mu": k // omega,
            "samples": int(b[0]["q_min"]),
            "proof_bytes": round(med(b, lambda x: F(x, "scalar_opening_proof_bytes") / F(x, "q_min"))),
            "repair_symbols": 3 * omega,
            "repair_ms": round(rc(rec, k, "repair_one_arc_block", "bcc_seq_ms"), 2),
            "reconstruct_ms": round(rc(rec, k, "random_2rho_erasures", "bcc_dist_ms"), 2),
            "reconstruct_one_node_ms": round(rc(rec, k, "random_2rho_erasures", "bcc_seq_ms"), 2),
            "per_client_kib": round(med(b, lambda x: (F(x, "scalar_opening_total_lc_bytes") + F(x, "consistency_batched_extra_bytes")) / 1024), 1),
            "prover_ms": round(med(b, lambda x: F(x, "encode_ms") + F(x, "commit_ms") + F(x, "full_opening_full_opening_ms") + F(x, "consistency_batched_prover_total_ms")), 1),
            "verify_ms": round(med(b, lambda x: F(x, "scalar_opening_verify_ms") + F(x, "consistency_batched_verify_ms")), 2)}

def frida_row(rows, rec, k):
    f = [x for x in rows if x["scheme"] == "f" and x["k"] == str(k)]
    rs = round(st.mean([rc(rec, k, "repair_one_arc_block", "rs_ms"), rc(rec, k, "own_reception_threshold", "rs_ms")]), 2)
    return {"series": "FRIDA", "omega": "", "k": k, "mu": "", "samples": int(f[0]["q_min"]),
            "proof_bytes": round(med(f, lambda x: F(x, "opening_proof_bytes_mean") / F(x, "q_min"))),
            "repair_symbols": k, "repair_ms": rs, "reconstruct_ms": rs, "reconstruct_one_node_ms": rs,
            "per_client_kib": round(med(f, lambda x: F(x, "sample_set_audit_median_total_lc_bytes") / 1024), 1),
            "prover_ms": round(med(f, lambda x: F(x, "common_commit_and_prove_ms") + F(x, "full_opening_generation_ms")), 2),
            "verify_ms": round(med(f, lambda x: F(x, "lc_cold_verify_mean_ms")), 3)}

K = (64, 256, 1024, 4096)
SUF = os.environ.get("WHIR_RESULTS_SUFFIX", "")  # "_tuned": WHIR internal rate 1/8, one-step folding
rows8, rec8 = load("whir_frida_omega8" + SUF)
rows16, rec16 = load("whir_omega16" + SUF)
w8 = [bcc_row(rows8, rec8, 8, k) for k in K]
w16 = [bcc_row(rows16, rec16, 16, k) for k in K]
fr = [frida_row(rows8, rec8, k) for k in K]
# omega16.csv also records the number of runs and the header size (commitments) of each setting
w16x = []
for r in w16:
    b = [x for x in rows16 if x["scheme"] == "b" and x["k"] == str(r["k"])]
    w16x.append(dict(r, runs=len(b), hdr=round(med(b, lambda x: F(x, "header_bytes")))))
for path, data, cols in [(os.path.join(R, "whir_omega16" + SUF, "omega16.csv"), w16x, COLS + ["runs", "hdr"]),
                         (os.path.join(R, f"fixed_omega_vs_frida{SUF}.csv"), w8 + w16 + fr, COLS)]:
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=cols); w.writeheader(); w.writerows(data)
print(open(os.path.join(R, f"fixed_omega_vs_frida{SUF}.csv")).read())
