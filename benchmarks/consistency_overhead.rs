//! Overhead of the quotient consistency check (Construction 2) on BCC+KZG,
//! measured next to the existing BCC+KZG pipeline at the Table 3 parameters.

use std::time::{Duration, Instant};

use ark_bls12_381::Fr;
use ark_ff::{Field, One, PrimeField, Zero};
use ark_poly::{DenseUVPolynomial, Polynomial};
use ark_poly_commit::PCCommitmentState;
use ark_poly_commit::kzg10::Randomness;
use ark_serialize::CanonicalSerialize;
use block_circulant_codes::benchmark_config::{MasterInput, MasterSampleSet, MatchedParameters};
use block_circulant_codes::das::bcc_kzg;
use block_circulant_codes::das::core::BlockId;
use block_circulant_codes::pcs::{ArcPcs, KzgLocalCodeScheme, UniPoly};
use block_circulant_codes::{BcParams, FftBlockCirculantCode};
use sha2::{Digest, Sha256};

fn ms(d: Duration) -> f64 {
    d.as_secs_f64() * 1e3
}
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}
/// Fiat-Shamir challenge for the aggregated opening: hashes the commitments and the claimed values,
/// so that gamma is derived after both are fixed.
fn agg_challenge(
    comms: &[ark_poly_commit::kzg10::Commitment<ark_bls12_381::Bls12_381>],
    values: &[Fr],
) -> Result<Fr, Box<dyn std::error::Error>> {
    let mut h = Sha256::new();
    let mut buf = Vec::new();
    for c in comms {
        buf.clear();
        c.0.serialize_compressed(&mut buf)?;
        h.update(&buf);
    }
    for v in values {
        buf.clear();
        v.serialize_compressed(&mut buf)?;
        h.update(&buf);
    }
    h.update(b"agg");
    Ok(Fr::from_le_bytes_mod_order(&h.finalize()))
}
fn env(name: &str, default: usize) -> usize {
    std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(default)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mu_env = env("MU", 4);
    let p = MatchedParameters::rate_one_quarter_with_mu(env("K", 4096) / mu_env, mu_env);
    let params = BcParams { mu: p.mu, omega: p.omega, rho: p.rho };
    let (mu, omega, k0) = (p.mu, p.omega, p.bcc_k0);
    let q = p.bcc_sample_count();
    let baseline_runs = env("BASELINE_RUNS", 1);
    let cons_runs = env("CONS_RUNS", 30);
    let verify_runs = env("VERIFY_RUNS", 200);
    println!("mu={mu} omega={omega} rho={} k0={k0} n0={} k={} n={} Q={q}", p.rho, p.bcc_n0, p.k, p.n);

    let a = bcc_kzg::setup(params, q, 1)?;
    // Same deterministic SRS as bcc_kzg::setup (ark_std::test_rng), used for openings at r.
    let scheme = KzgLocalCodeScheme::setup_peerdas(k0 - 1, 1, params.num_eval_points(), &mut ark_std::test_rng())
        .map_err(|e| format!("{e:?}"))?;
    let code = FftBlockCirculantCode::<Fr>::new(params);
    let message = MasterInput::generate(p.k, block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED")).embed::<Fr>();
    let samples = MasterSampleSet::generate_with_replacement(p.n, q, block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_SAMPLE_SEED"));

    // ---------- baseline BCC+KZG (as in Table 3) ----------
    let mut prop = Vec::new();
    let mut block = None;
    for _ in 0..baseline_runs {
        let t = Instant::now();
        let b = a.proposer.prepare(BlockId::new([1; 32]), &message)?;
        prop.push(ms(t.elapsed()));
        block = Some(b);
    }
    let b = block.unwrap();
    let plan = a.verifier.v1_from_indices(&b.header, samples.indices())?;
    let responses = b.dispersal.respond(&plan)?;
    let mut ver = Vec::new();
    for _ in 0..verify_runs {
        let t = Instant::now();
        a.verifier.v2(&b.header, &plan, &responses)?;
        ver.push(ms(t.elapsed()));
    }
    let base_meas = a.verifier.proof_measurements(&b.header, &responses)?;
    let base_prop = median(prop);
    let base_ver = median(ver);

    // ---------- consistency check ----------
    let polys: Vec<UniPoly> = code
        .local_polynomials(&message)?
        .into_iter()
        .map(UniPoly::from_coefficients_vec)
        .collect();
    let rand0 = Randomness::<Fr, UniPoly>::empty();
    // c_{i+1} = h^omega for the coset holding the shared data symbols of arcs i, i+1.
    let cs: Vec<Fr> = (0..mu)
        .map(|i| code.eval_point(((i + 1) % mu) * params.period()).pow([omega as u64]))
        .collect();

    let (mut t_quot, mut t_comq, mut t_hash, mut t_open, mut t_agg) = (vec![], vec![], vec![], vec![], vec![]);
    let mut out = None;
    for _ in 0..cons_runs {
        // q_i = (f_i - f_{i+1}) / (X^omega - c); deg(f_i - f_{i+1}) < 2 omega.
        let t = Instant::now();
        let quots: Vec<UniPoly> = (0..mu)
            .map(|i| {
                let d = &polys[i] - &polys[(i + 1) % mu];
                let mut c = d.coeffs.clone();
                c.resize(k0, Fr::zero());
                let (lo, hi) = c.split_at(omega);
                assert!(lo.iter().zip(hi).all(|(l, h)| *l + cs[i] * h == Fr::zero()), "nonzero remainder");
                UniPoly::from_coefficients_slice(hi)
            })
            .collect();
        t_quot.push(ms(t.elapsed()));

        let t = Instant::now();
        let com_q: Vec<_> = quots.iter().map(|qq| scheme.commit(qq).0).collect();
        t_comq.push(ms(t.elapsed()));

        let t = Instant::now();
        let mut h = Sha256::new();
        let mut buf = Vec::new();
        for c in b.header.local_commitments().iter().chain(&com_q) {
            buf.clear();
            c.0.serialize_compressed(&mut buf)?;
            h.update(&buf);
        }
        let r = Fr::from_le_bytes_mod_order(&h.finalize());
        t_hash.push(ms(t.elapsed()));

        let t = Instant::now();
        let ys: Vec<Fr> = polys.iter().map(|f| f.evaluate(&r)).collect();
        let zs: Vec<Fr> = quots.iter().map(|g| g.evaluate(&r)).collect();
        let pf: Vec<_> = polys.iter().map(|f| scheme.open(f, r, &rand0)).collect();
        let pq: Vec<_> = quots.iter().map(|g| scheme.open(g, r, &rand0)).collect();
        t_open.push(ms(t.elapsed()));

        // Aggregated opening: all 2 mu polynomials are opened at the same point r, so one opening of
        // sum_j gamma^j p_j replaces the 2 mu separate proofs (KZG is homomorphic).
        let t = Instant::now();
        let ys2: Vec<Fr> = polys.iter().map(|f| f.evaluate(&r)).collect();
        let zs2: Vec<Fr> = quots.iter().map(|g| g.evaluate(&r)).collect();
        let comms: Vec<_> = b.header.local_commitments().iter().cloned().chain(com_q.iter().cloned()).collect();
        let vals: Vec<Fr> = ys2.iter().chain(&zs2).cloned().collect();
        let gamma = agg_challenge(&comms, &vals)?;
        let mut comb = vec![Fr::zero(); k0];
        let mut pw = Fr::one();
        for pol in polys.iter().chain(quots.iter()) {
            for (c, x) in comb.iter_mut().zip(&pol.coeffs) {
                *c += pw * x;
            }
            pw *= gamma;
        }
        let comb = UniPoly::from_coefficients_vec(comb);
        let pagg = scheme.open(&comb, r, &rand0);
        t_agg.push(ms(t.elapsed()));
        out = Some((com_q, r, ys, zs, pf, pq, pagg));
    }
    let (com_q, r, ys, zs, pf, pq, pagg) = out.unwrap();
    // sanity: the header commitments are commitments to f_i under the same SRS
    for (i, f) in polys.iter().enumerate() {
        assert_eq!(scheme.commit(f).0, b.header.local_commitments()[i], "SRS mismatch");
    }

    // verifier: recompute r, check 2 mu openings at r and mu identities
    let pcs = a.proposer.pcs();
    let mut t_vb = vec![];
    let mut t_vs = vec![];
    let mut t_va = vec![];
    for _ in 0..verify_runs {
        let t = Instant::now();
        let mut h = Sha256::new();
        let mut buf = Vec::new();
        for c in b.header.local_commitments().iter().chain(&com_q) {
            buf.clear();
            c.0.serialize_compressed(&mut buf)?;
            h.update(&buf);
        }
        let r2 = Fr::from_le_bytes_mod_order(&h.finalize());
        assert_eq!(r2, r);
        let mut entries = Vec::with_capacity(2 * mu);
        for i in 0..mu {
            entries.push((&b.header.local_commitments()[i], r, ys[i], &pf[i]));
            entries.push((&com_q[i], r, zs[i], &pq[i]));
        }
        pcs.verify_batch(&entries)?;
        for i in 0..mu {
            let zr = r.pow([omega as u64]) - cs[i];
            assert_eq!(ys[i] - ys[(i + 1) % mu], zr * zs[i], "identity");
        }
        t_vb.push(ms(t.elapsed()));

        let t = Instant::now();
        for (c, x, y, pr) in &entries {
            pcs.verify(c, *x, *y, pr)?;
        }
        t_vs.push(ms(t.elapsed()));

        // aggregated: recompute r and gamma, derive the combined commitment and value, one opening check
        let t = Instant::now();
        let mut h = Sha256::new();
        let mut buf = Vec::new();
        for c in b.header.local_commitments().iter().chain(&com_q) {
            buf.clear();
            c.0.serialize_compressed(&mut buf)?;
            h.update(&buf);
        }
        let r3 = Fr::from_le_bytes_mod_order(&h.finalize());
        assert_eq!(r3, r);
        let comms: Vec<_> = b.header.local_commitments().iter().cloned().chain(com_q.iter().cloned()).collect();
        let vals: Vec<Fr> = ys.iter().chain(&zs).cloned().collect();
        let gamma = agg_challenge(&comms, &vals)?;
        let mut ws = Vec::with_capacity(2 * mu);
        let mut pw = Fr::one();
        for _ in 0..2 * mu {
            ws.push(pw);
            pw *= gamma;
        }
        let cagg = pcs.derive_commitment(&comms, &ws)?;
        let vagg: Fr = ws.iter().zip(&vals).map(|(w, v)| *w * v).sum();
        pcs.verify(&cagg, r, vagg, &pagg)?;
        for i in 0..mu {
            let zr = r.pow([omega as u64]) - cs[i];
            assert_eq!(ys[i] - ys[(i + 1) % mu], zr * zs[i], "identity");
        }
        t_va.push(ms(t.elapsed()));
    }

    // sizes (compressed BLS12-381: G1 48 B, Fr 32 B)
    let g1 = pcs.commitment_bytes(&com_q[0]);
    let fr = Fr::zero().compressed_size();
    let prf = pcs.proof_bytes(&pf[0]);
    let extra = mu * g1 + 2 * mu * fr + 2 * mu * prf;
    let extra_agg = mu * g1 + 2 * mu * fr + prf;

    let (quot, comq, hsh, open) = (median(t_quot), median(t_comq), median(t_hash), median(t_open));
    let cons_prop = quot + comq + hsh + open;
    let (vb, vs, va) = (median(t_vb), median(t_vs), median(t_va));
    let agg_open = median(t_agg);
    let agg_total = quot + comq + hsh + agg_open;
    println!("\n== baseline BCC+KZG (this machine) ==");
    println!("proposer_ms {base_prop:.2}  lc_verify_ms {base_ver:.3}");
    println!("header_bytes {}  lc_download_bytes {}", base_meas.header_bytes, base_meas.light_client_download_bytes);
    println!("\n== consistency check overhead (medians) ==");
    println!("quotients_ms {quot:.3}  commit_q_ms {comq:.3}  hash_r_ms {hsh:.4}  open_at_r_ms {open:.3}  total_ms {cons_prop:.3}");
    println!("verify_batched_ms {vb:.3}  verify_unbatched_ms {vs:.3}");
    println!("extra_bytes {extra} (= {mu} x com^q {g1}B + {} x value {fr}B + {} x proof {prf}B)", 2 * mu, 2 * mu);
    println!("\n== aggregated opening at r (one proof for the 2 mu openings) ==");
    println!("agg_open_ms {agg_open:.3}  agg_total_ms {agg_total:.3}  verify_agg_ms {va:.3}");
    println!("extra_bytes_agg {extra_agg} (= {mu} x com^q {g1}B + {} x value {fr}B + 1 x proof {prf}B)", 2 * mu);
    println!("\n== updated BCC+KZG ==");
    println!("proposer_ms {:.2}  (+{:.3}%)", base_prop + cons_prop, 100.0 * cons_prop / base_prop);
    println!("lc_verify_ms {:.3} (batched)  {:.3} (unbatched)", base_ver + vb, base_ver + vs);
    println!("commitments {} -> {}", mu, 2 * mu);
    println!("header_bytes {} -> {}", base_meas.header_bytes, base_meas.header_bytes + extra);
    println!("lc_download_bytes {} -> {}", base_meas.light_client_download_bytes, base_meas.light_client_download_bytes + extra);
    Ok(())
}
