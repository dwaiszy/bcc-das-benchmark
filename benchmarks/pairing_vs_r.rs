//! BCC+KZG: cost of checking the consistency of the shared data symbols
//! (a) with openings at r = H(com, com^q)  vs.  (b) with the pairing check
//!     e(com_i - com_{i+1}, [1]_2) = e(com^q_i, [Z_{i+1}(tau)]_2).
//! Same data, same SRS (same beta), same machine. k = MU * OMEGA, rate 1/4.

use std::time::{Duration, Instant};

use ark_bls12_381::{Bls12_381, Fr, G1Projective as G1, G2Projective as G2};
use ark_ec::pairing::{Pairing, PairingOutput};
use ark_ec::{CurveGroup, VariableBaseMSM};
use ark_ff::{Field, PrimeField, UniformRand, Zero};
use ark_poly::{DenseUVPolynomial, Polynomial};
use ark_poly_commit::PCCommitmentState;
use ark_poly_commit::kzg10::Randomness;
use ark_serialize::CanonicalSerialize;
use block_circulant_codes::benchmark_config::{MasterInput, MatchedParameters};
use block_circulant_codes::pcs::kzg::KzgArcPcs;
use block_circulant_codes::pcs::{ArcPcs, KzgLocalCodeScheme, UniPoly};
use block_circulant_codes::{BcParams, FftBlockCirculantCode};
use sha2::{Digest, Sha256};

type G2Prep = <Bls12_381 as Pairing>::G2Prepared;

fn ms(d: Duration) -> f64 {
    d.as_secs_f64() * 1e3
}
fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}
fn env(name: &str, default: usize) -> usize {
    std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(default)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mu = env("MU", 4);
    let omega = env("OMEGA", 1024);
    let prop_runs = env("PROP_RUNS", 20);
    let verify_runs = env("VERIFY_RUNS", 200);
    let p = MatchedParameters::rate_one_quarter_with_mu(omega, mu);
    let params = BcParams { mu: p.mu, omega: p.omega, rho: p.rho };
    let k0 = p.bcc_k0;
    println!("mu={mu} omega={omega} k0={k0} n0={} k={} n={}", p.bcc_n0, p.k, p.n);

    // Same deterministic SRS everywhere (beta is the first draw of test_rng).
    let scheme = KzgLocalCodeScheme::setup_peerdas(k0 - 1, 1, params.num_eval_points(), &mut ark_std::test_rng())
        .map_err(|e| format!("{e:?}"))?;
    let scheme_w = KzgLocalCodeScheme::setup_peerdas(k0 - 1, omega, 2, &mut ark_std::test_rng())
        .map_err(|e| format!("{e:?}"))?;
    let pcs = KzgArcPcs::setup_fk20(k0 - 1, params.num_eval_points(), &mut ark_std::test_rng())?;
    let code = FftBlockCirculantCode::<Fr>::new(params);
    let message = MasterInput::generate(p.k, [3; 32]).embed::<Fr>();
    let polys: Vec<UniPoly> = code
        .local_polynomials(&message)?
        .into_iter()
        .map(UniPoly::from_coefficients_vec)
        .collect();
    let coms: Vec<_> = polys.iter().map(|f| scheme.commit(f).0).collect();
    for (i, f) in polys.iter().enumerate() {
        assert_eq!(scheme_w.commit(f).0, coms[i], "SRS mismatch");
        assert_eq!(pcs.commit(&f.coeffs)?.0, coms[i], "SRS mismatch");
    }
    let rand0 = Randomness::<Fr, UniPoly>::empty();
    // Z_{i+1}(X) = X^omega - c_i for the coset of the shared data symbols of arcs i, i+1.
    let cs: Vec<Fr> = (0..mu)
        .map(|i| code.eval_point(((i + 1) % mu) * params.period()).pow([omega as u64]))
        .collect();

    // ---------------- proposer (common part: quotients + com^q) ----------------
    let (mut t_quot, mut t_comq, mut t_hash, mut t_open) = (vec![], vec![], vec![], vec![]);
    let mut out = None;
    for _ in 0..prop_runs {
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

        // (a) only: r and openings at r
        let t = Instant::now();
        let mut h = Sha256::new();
        let mut buf = Vec::new();
        for c in coms.iter().chain(&com_q) {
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
        out = Some((com_q, r, ys, zs, pf, pq));
    }
    let (com_q, r, ys, zs, pf, pq) = out.unwrap();

    // ---------------- verifier (a): openings at r ----------------
    let (mut t_ra, mut t_ru) = (vec![], vec![]);
    for _ in 0..verify_runs {
        let t = Instant::now();
        let mut h = Sha256::new();
        let mut buf = Vec::new();
        for c in coms.iter().chain(&com_q) {
            buf.clear();
            c.0.serialize_compressed(&mut buf)?;
            h.update(&buf);
        }
        let r2 = Fr::from_le_bytes_mod_order(&h.finalize());
        assert_eq!(r2, r);
        let mut entries = Vec::with_capacity(2 * mu);
        for i in 0..mu {
            entries.push((&coms[i], r, ys[i], &pf[i]));
            entries.push((&com_q[i], r, zs[i], &pq[i]));
        }
        pcs.verify_batch(&entries)?;
        let zr = r.pow([omega as u64]);
        for i in 0..mu {
            assert_eq!(ys[i] - ys[(i + 1) % mu], (zr - cs[i]) * zs[i], "identity");
        }
        t_ra.push(ms(t.elapsed()));

        let t = Instant::now();
        for (c, x, y, pr) in &entries {
            pcs.verify(c, *x, *y, pr)?;
        }
        for i in 0..mu {
            assert_eq!(ys[i] - ys[(i + 1) % mu], (zr - cs[i]) * zs[i], "identity");
        }
        t_ru.push(ms(t.elapsed()));
    }

    // ---------------- verifier (b): pairing check ----------------
    let h1 = scheme_w.g2_one();
    let h_tau_w = scheme_w.g2_beta_pow_coset(); // [tau^omega]_2
    // One-time precomputation per parameter set: [Z_{i+1}(tau)]_2.
    let t = Instant::now();
    let zh: Vec<G2Prep> = (0..mu)
        .map(|i| (G2::from(h_tau_w) - G2::from(h1) * cs[i]).into_affine().into())
        .collect();
    let pre_coset = ms(t.elapsed());
    // Generic evaluation points: [Z_{i+1}(tau)]_2 is an MSM of omega+1 G2 powers per arc.
    let mut rng = ark_std::rand::thread_rng();
    let bases: Vec<_> = (0..=omega).map(|_| G2::rand(&mut rng).into_affine()).collect();
    let scal: Vec<Fr> = (0..=omega).map(|_| Fr::rand(&mut rng)).collect();
    let t = Instant::now();
    for _ in 0..mu {
        let _ = G2::msm(&bases, &scal).unwrap();
    }
    let pre_generic = ms(t.elapsed());
    let h1p: G2Prep = h1.into();
    let h_tau_wp: G2Prep = h_tau_w.into();

    let g1 = |c: &ark_poly_commit::kzg10::Commitment<Bls12_381>| G1::from(c.0);
    let diffs: Vec<G1> = (0..mu).map(|i| g1(&coms[i]) - g1(&coms[(i + 1) % mu])).collect();
    let qs: Vec<G1> = com_q.iter().map(g1).collect();

    let pairing_batched = |qs: &[G1], rng: &mut ark_std::rand::rngs::ThreadRng| -> bool {
        let rho: Vec<Fr> = (0..mu).map(|_| Fr::rand(rng)).collect();
        let diffs_a = G1::normalize_batch(&diffs);
        let a = G1::msm(&diffs_a, &rho).unwrap();
        let mut left: Vec<_> = qs.iter().zip(&rho).map(|(q, r)| *q * r).collect();
        left.push(-a);
        let left = G1::normalize_batch(&left);
        let mut right = zh.clone();
        right.push(h1p.clone());
        Bls12_381::multi_pairing(left, right) == PairingOutput::zero()
    };
    let pairing_unbatched = |qs: &[G1]| -> bool {
        (0..mu).all(|i| {
            Bls12_381::multi_pairing(
                [diffs[i].into_affine(), (-qs[i]).into_affine()],
                [h1p.clone(), zh[i].clone()],
            ) == PairingOutput::zero()
        })
    };
    // Coset points only: Z_{i+1} = X^omega - c_i lets all arcs share [tau^omega]_2 (2 pairings).
    let pairing_two = |qs: &[G1], rng: &mut ark_std::rand::rngs::ThreadRng| -> bool {
        let rho: Vec<Fr> = (0..mu).map(|_| Fr::rand(rng)).collect();
        let qa = G1::normalize_batch(qs);
        let s = G1::msm(&qa, &rho).unwrap();
        let w: Vec<G1> = (0..mu).map(|i| qs[i] * cs[i] + diffs[i]).collect();
        let wa = G1::normalize_batch(&w);
        let tt = G1::msm(&wa, &rho).unwrap();
        Bls12_381::multi_pairing(
            [s.into_affine(), (-tt).into_affine()],
            [h_tau_wp.clone(), h1p.clone()],
        ) == PairingOutput::zero()
    };
    // sanity: accepts honest, rejects a tampered com^q
    let mut bad = qs.clone();
    bad[0] += G1::from(coms[0].0);
    assert!(pairing_batched(&qs, &mut rng) && pairing_unbatched(&qs) && pairing_two(&qs, &mut rng));
    assert!(!pairing_batched(&bad, &mut rng) && !pairing_unbatched(&bad) && !pairing_two(&bad, &mut rng));

    let (mut t_pb, mut t_pu, mut t_p2) = (vec![], vec![], vec![]);
    for _ in 0..verify_runs {
        let t = Instant::now();
        assert!(pairing_batched(&qs, &mut rng));
        t_pb.push(ms(t.elapsed()));
        let t = Instant::now();
        assert!(pairing_unbatched(&qs));
        t_pu.push(ms(t.elapsed()));
        let t = Instant::now();
        assert!(pairing_two(&qs, &mut rng));
        t_p2.push(ms(t.elapsed()));
    }

    // ---------------- sizes ----------------
    let g1b = pcs.commitment_bytes(&com_q[0]);
    let frb = Fr::zero().compressed_size();
    let prfb = pcs.proof_bytes(&pf[0]);
    let bytes_r = mu * g1b + 2 * mu * frb + 2 * mu * prfb;
    let bytes_p = mu * g1b;

    let (quot, comq, hsh, open) = (median(t_quot), median(t_comq), median(t_hash), median(t_open));
    println!("\n== proposer (median of {prop_runs}) ==");
    println!("common: quotients_ms {quot:.3}  commit_q_ms {comq:.3}");
    println!("(a) r      : hash_ms {hsh:.4}  open_at_r_ms {open:.3}  total_ms {:.3}", quot + comq + hsh + open);
    println!("(b) pairing: total_ms {:.3}", quot + comq);
    println!("\n== light-client verifier, per block (median of {verify_runs}) ==");
    println!("(a) r      : batched_ms {:.3}  unbatched_ms {:.3}", median(t_ra), median(t_ru));
    println!(
        "(b) pairing: batched({} pairings)_ms {:.3}  unbatched({} pairings)_ms {:.3}  coset-only(2 pairings)_ms {:.3}",
        mu + 1,
        median(t_pb),
        2 * mu,
        median(t_pu),
        median(t_p2)
    );
    println!("(b) one-time [Z(tau)]_2: coset_ms {pre_coset:.3}  generic_points_ms {pre_generic:.3} ({mu} G2 MSMs of size {})", omega + 1);
    println!("\n== extra bytes in the commitment ==");
    println!("(a) r      : {bytes_r} (= {mu} com^q + {} values + {} proofs)", 2 * mu, 2 * mu);
    println!("(b) pairing: {bytes_p} (= {mu} com^q)");
    println!("\n== G2 elements needed in the SRS ==");
    println!("(a) r      : [1]_2, [tau]_2");
    println!("(b) pairing: [tau^0..tau^{omega}]_2 for generic points ({} elements); [1]_2, [tau^{omega}]_2 for coset points", omega + 1);
    Ok(())
}
