# Section 5.2: builds <results dir>/table_values.json from the raw runs of scripts/run_kzg_all.sh (KZG_RESULTS=kzg_all, default)
# or of scripts/run_kzg_cons_agg.sh (KZG_RESULTS=kzg_all_aggregated: aggregated openings of the overlap check).
# Medians over the non-warm-up runs. BCC rows add the overlap consistency check (consistency_overhead)
# to the prover time, verification time, download and commitment count.
# Repair bandwidth counts each downloaded symbol with its KZG proof (32 + 48 bytes).
import csv, json, os, re, statistics as st

D = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", os.environ.get("KZG_RESULTS", "kzg_all"))
runs = [json.loads(l) for l in open(os.path.join(D, "das.jsonl"))]
rec = list(csv.reader(open(os.path.join(D, "recon.csv"))))[1:]
COM_BYTES = 48      # one compressed G1 element
SYM_BYTES = 32 + 48  # one field element plus its KZG proof


def cons(mu):
    t = open(os.path.join(D, f"cons_mu{mu}.txt")).read()
    g = lambda name: float(re.search(name + r" ([0-9.]+)", t).group(1))
    if "agg_total_ms" in t:  # the 2*mu openings at r are aggregated into one proof
        return {"total_ms": g("agg_total_ms"), "verify_ms": g("verify_agg_ms"), "extra_bytes": int(g("extra_bytes_agg")),
                "sep_total_ms": g("total_ms"), "sep_verify_ms": g("verify_batched_ms"), "sep_extra_bytes": int(g("extra_bytes"))}
    return {"total_ms": g("total_ms"), "verify_ms": g("verify_batched_ms"), "extra_bytes": int(g("extra_bytes"))}


def recon(mu, scheme, scenario):
    # k,mu,scheme,scenario,lost_symbols,downloaded_symbols,local_decodes,one_node_ms,per_node_ms,reps
    r = [x for x in rec if x[1] == str(mu) and x[2] == scheme and x[3] == scenario][0]
    return {"lost": int(r[4]), "sym": int(r[5]), "kib": int(r[5]) * SYM_BYTES / 1024,
            "one_node_ms": float(r[7]), "per_node_ms": float(r[8])}


def das(scheme, mu):
    rs = [x for x in runs if x["scheme"] == scheme and x["mu"] == mu]
    m = lambda f: st.median(x[f] for x in rs)
    return {"runs": len(rs), "q": m("sample_count"), "dl_bytes": m("light_client_download_bytes"),
            "hdr_bytes": m("header_bytes"), "com": m("commitment_count"), "prov_ms": m("proposer_ms"),
            "open_ms": m("open_ms"), "ver_ms": m("verify_ms"), "local_k": rs[0]["local_k"], "local_n": rs[0]["local_n"]}


out = {}
for mu in (4, 8, 16, 64):
    v = das("bcc-kzg", mu)
    c = cons(mu)
    v["openshare"] = v["open_ms"] / v["prov_ms"]
    v["cons_pct"] = 100 * c["total_ms"] / (v["prov_ms"] + c["total_ms"])
    v.update(dl_bytes=v["dl_bytes"] + c["extra_bytes"], hdr_bytes=v["hdr_bytes"] + mu * COM_BYTES,
             com=2 * mu, prov_ms=v["prov_ms"] + c["total_ms"], ver_ms=v["ver_ms"] + c["verify_ms"])
    v["repair"] = recon(mu, "BCC+KZG", "repair")
    v["recon"] = recon(mu, "BCC+KZG", "reconstruct_2rho")
    out[f"BCC_{mu}"] = v
for scheme, key, name in (("rs2d-kzg", "2D-RS", "2D-RS+KZG"), ("rs1d-kzg", "1D-RS", "1D-RS+KZG")):
    v = das(scheme, 4)
    for mu in (4, 8, 16, 64):
        v[f"repair_{mu}"] = recon(mu, name, "repair")
        v[f"recon_{mu}"] = recon(mu, name, "reconstruct_2rho")
        if scheme == "rs2d-kzg":
            v[f"repair_spread_{mu}"] = recon(mu, name, "repair_spread")
    out[key] = v
for v in out.values():
    v["dl_kib"] = v["dl_bytes"] / 1024
    v["hdr_kib"] = v["hdr_bytes"] / 1024
json.dump(out, open(os.path.join(D, "table_values.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
