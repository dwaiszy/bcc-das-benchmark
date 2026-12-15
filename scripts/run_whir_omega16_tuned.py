# WHIR tuned: internal RS rate 1/8 (DAS_WHIR_LOG_INV_RATE=3), folding factor = log2(k0) = 5, so each arc polynomial folds in one step. BCC code unchanged (rate 1/4).
# Section 5.3 'Choice of omega'. Repair/reconstruction: scripts/run_whir_omega16_recon.sh
# omega=16 rerun: BCC+WHIR-JB with omega=16 (mu=k/16); FRIDA values are taken from results/whir_frida_omega8_tuned/raw.csv, k=64..4096, 1 warm-up + 10 runs, single thread.
# Every run is a fresh process (encoding, commitments, Merkle trees recomputed); both provers compute all openings.
# Then repair/reconstruction (REPS=10). Raw outputs only; the paper CSV is built afterwards.
import os, subprocess, csv, sys
ROOT=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT=os.path.join(ROOT,"results/whir_omega16_tuned"); os.makedirs(OUT,exist_ok=True)
BCC=ROOT+"/target/release/examples/whir_consistency"; FR=ROOT+"/target/release/examples/frida_benchmark"
COMMON={"DAS_BENCH_LIGHT_CLIENTS":"1000","DAS_BENCH_FAILURE_PROBABILITY":"1e-9","DAS_PROPOSER_THREADS":"1",
 "DAS_BENCH_INPUT_SEED":"0"*63+"1","DAS_BENCH_SAMPLE_SEED":"0"*63+"2","DAS_BENCH_PCS_SOUNDNESS_BITS":"80","RAYON_NUM_THREADS":"1","DAS_WHIR_LOG_INV_RATE":"3","DAS_WHIR_FOLD":"5","DAS_WHIR_INITIAL_FOLD":"5"}
def parse(out):
    row={}
    for line in out.splitlines():
        p=line.split()
        if not p: continue
        pre=p[0]+"_" if "=" not in p[0] else ""
        for t in (p[1:] if pre else p):
            if "=" in t:
                k,v=t.split("=",1); row.setdefault(pre+k,v)
    return row
def run(cmd,extra):
    env=os.environ.copy(); env.update(COMMON); env.update(extra)
    return parse(subprocess.run([cmd],env=env,capture_output=True,text=True,check=True,cwd=ROOT).stdout)
rows=[]
for k in (64,256,1024,4096):
    be={"DAS_BENCH_K":str(k),"DAS_BENCH_N":str(4*k),"DAS_BENCH_MU":str(k//16),"CONS_REPS":"1","BCC_PRECOMPUTE_ALL_OPENINGS":"1"}
    fe={"DAS_BENCH_LOGICAL_SYMBOLS":str(k),"FRIDA_PROFILE":"frida-matched-rate","FRIDA_PCS_SOUNDNESS_BITS":"80","FRIDA_FRI_QUERIES":"118","FRIDA_PRECOMPUTE_ALL_OPENINGS":"1"}
    run(BCC,be)
    for r in range(1,11):
        x=run(BCC,be); x.update(scheme="b",k=k,run=r); rows.append(x)
    print("done k",k,flush=True)
keys=sorted({kk for r in rows for kk in r})
with open(OUT+"/raw.csv","w",newline="") as h:
    w=csv.DictWriter(h,fieldnames=keys); w.writeheader(); w.writerows(rows)
print("done",flush=True)
