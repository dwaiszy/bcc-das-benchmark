# Section 5.2: builds results/kzg_k4096/table_values.json (Table 2 and the mu sweep) from the raw runs of
# scripts/run_kzg_k4096.sh. Medians over the non-warm-up runs. BCC rows add the overlap consistency check
# (consistency_overhead) to the prover time, verification time, download and header.
import json, os, re, statistics as st, csv
D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "kzg_k4096")
runs = [json.loads(l) for l in open(os.path.join(D, "das.jsonl"))]
rec = list(csv.reader(open(os.path.join(D, "recon.csv"))))
COM_BYTES = 48  # one compressed G1 element

def cons(mu):
    t = open(os.path.join(D, f"cons_mu{mu}.txt")).read()
    g = lambda name: float(re.search(name + r" ([0-9.]+)", t).group(1))
    return {"total_ms": g("total_ms"), "verify_ms": g("verify_batched_ms"), "extra_bytes": int(g("extra_bytes"))}

def recon(mu, scheme, scenario):
    # k,mu,scheme,scenario,lost_symbols,downloaded_symbols,local_decodes,one_node_ms,per_node_ms,reps
    r = [x for x in rec if x[1] == str(mu) and x[2] == scheme and x[3] == scenario][0]
    return int(r[5]), float(r[7])

out = {}
for scheme, mu, key, rec_name in [("bcc-kzg", 4, "BCC_4", "BCC+KZG"), ("bcc-kzg", 16, "BCC_16", "BCC+KZG"),
                                  ("bcc-kzg", 64, "BCC_64", "BCC+KZG"), ("rs2d-kzg", 4, "2D-RS_4", "2D-RS+KZG")]:
    rs = [x for x in runs if x["scheme"] == scheme and x["mu"] == mu and not x["warmup"]]
    m = lambda f: st.median(x[f] for x in rs)
    rep_dl, rep_ms = recon(mu, rec_name, "repair")
    _, rec_ms = recon(mu, rec_name, "reconstruct_2rho")
    v = {"q": m("sample_count"), "dl": m("light_client_download_bytes"), "hdr": m("header_bytes"),
         "com": m("commitment_count"), "prov": m("proposer_ms"), "ver": m("verify_ms"), "open": m("open_ms")}
    if scheme == "bcc-kzg":
        c = cons(mu)
        v["openshare"] = v["open"] / v["prov"]
        v["cons_pct"] = 100 * c["total_ms"] / v["prov"]
        v.update(dl=v["dl"] + c["extra_bytes"], hdr=v["hdr"] + mu * COM_BYTES, com=2 * mu,
                 prov=v["prov"] + c["total_ms"], ver=v["ver"] + c["verify_ms"])
    v.update(rep_dl=rep_dl, rep_ms=rep_ms, rec_ms=rec_ms)
    out[key] = v
json.dump(out, open(os.path.join(D, "table_values.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
