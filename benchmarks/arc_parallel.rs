//! Arc-wise block building for BCC+WHIR-JB: the work of ONE party that builds
//! arc i from only the data it needs, vs the same work done by a single proposer.
//!
//! Party i holds data blocks i, i+1, i+2 (3*omega symbols) and computes:
//!   encode arc i (interpolate f_i + parity), WHIR-commit f_i,
//!   interpolate f_{i+1}, quotient q_i, WHIR-commit q_i,
//!   [one exchange of commitments to derive r]
//!   WHIR-open f_i and q_i at r.
//! Medians over REPS; per-party time is reported as max/median over arcs.

use std::time::Instant;

use ark_ff::{Field, UniformRand, Zero};
use ark_poly::univariate::DensePolynomial;
use ark_poly::{DenseUVPolynomial, Polynomial};
use block_circulant_codes::das::bcc_whir::{parameters, whir_max_degree};
use block_circulant_codes::pcs::whir::{WhirField as F, WhirLocalCodeScheme};
use block_circulant_codes::{BcParams, FftBlockCirculantCode};
use rand::rngs::StdRng;
use rand::SeedableRng;

fn med(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

/// Optional override of the (k, mu) pairs, e.g. BENCH_KMU="64:8,256:32,1024:128,4096:1024".
fn kmu_pairs(default: &[(usize, usize)]) -> Vec<(usize, usize)> {
    match std::env::var("BENCH_KMU") {
        Ok(s) if !s.trim().is_empty() => s
            .split(',')
            .map(|p| {
                let (k, m) = p.trim().split_once(':').expect("BENCH_KMU entries must be k:mu");
                (k.parse().expect("k"), m.parse().expect("mu"))
            })
            .collect(),
        _ => default.to_vec(),
    }
}

fn main() {
    let reps: usize = std::env::var("REPS").ok().and_then(|v| v.parse().ok()).unwrap_or(5);
    println!("k,mu,omega,k0,party_input_symbols,party_input_kib,party_pre_r_ms_max,party_pre_r_ms_median,party_open_ms_max,party_total_ms_max,single_proposer_total_ms");
    for (k, mu) in kmu_pairs(&[(64usize, 32usize), (256, 32), (1024, 64), (4096, 64), (4096, 4)]) {
        let n = 4 * k;
        let omega = k / mu;
        let rho = n / mu - omega;
        let params = BcParams { mu, omega, rho };
        let code = FftBlockCirculantCode::<F>::new(params);
        let pcs = WhirLocalCodeScheme::try_setup(whir_max_degree(params), &parameters()).unwrap();
        let mut rng = StdRng::seed_from_u64(11);
        let msg: Vec<F> = (0..k).map(|_| F::rand(&mut rng)).collect();
        let block = |b: usize| &msg[(b % mu) * omega..(b % mu) * omega + omega];
        let reference = code.local_polynomials(&msg).unwrap();
        let c_shared: Vec<F> = (0..mu)
            .map(|i| code.eval_point(((i + 1) % mu) * (omega + rho)).pow([omega as u64]))
            .collect();

        let (mut pre_max, mut pre_med, mut open_max, mut tot_max, mut single) = (vec![], vec![], vec![], vec![], vec![]);
        for _ in 0..reps {
            // Phase A (before r): each party independently.
            let mut pre = Vec::with_capacity(mu);
            let mut states = Vec::with_capacity(mu);
            for i in 0..mu {
                let t = Instant::now();
                let (coeffs, parity) = code.encode_arc_from_blocks(i, block(i), block(i + 1));
                std::hint::black_box(&parity);
                let f = DensePolynomial::from_coefficients_vec(coeffs);
                let (cf, sf) = pcs.commit(&f);
                let next = DensePolynomial::from_coefficients_vec(
                    code.interpolate_arc_from_blocks((i + 1) % mu, block(i + 1), block(i + 2)),
                );
                let d = &f - &next;
                let mut c = d.coeffs.clone();
                c.resize(2 * omega, F::zero());
                let (lo, hi) = c.split_at(omega);
                assert!(lo.iter().zip(hi).all(|(l, h)| *l + c_shared[i] * h == F::zero()));
                let q = DensePolynomial::from_coefficients_slice(hi);
                let (cq, sq) = pcs.commit(&q);
                pre.push(t.elapsed().as_secs_f64() * 1e3);
                assert_eq!(f.coeffs, reference[i], "arc polynomial mismatch");
                states.push((f, cf, sf, q, cq, sq));
            }
            // Exchange commitments, derive r (cost negligible, excluded).
            let mut h = blake3::Hasher::new();
            for s in &states {
                h.update(&s.1.transcript_bytes());
            }
            for s in &states {
                h.update(&s.4.transcript_bytes());
            }
            let r = F::rand(&mut StdRng::from_seed(*h.finalize().as_bytes()));
            // Phase B (after r): each party opens its f_i and q_i at r.
            let mut opens = Vec::with_capacity(mu);
            for s in &states {
                let t = Instant::now();
                let y = s.0.evaluate(&r);
                let z = s.3.evaluate(&r);
                pcs.open_all_with_evaluations_checked_timed(&s.2, &[r], &[y]).unwrap();
                pcs.open_all_with_evaluations_checked_timed(&s.5, &[r], &[z]).unwrap();
                opens.push(t.elapsed().as_secs_f64() * 1e3);
            }
            let pmax = pre.iter().cloned().fold(0.0, f64::max);
            let omax = opens.iter().cloned().fold(0.0, f64::max);
            pre_max.push(pmax);
            pre_med.push(med(pre.clone()));
            open_max.push(omax);
            tot_max.push(pmax + omax);
            single.push(pre.iter().sum::<f64>() + opens.iter().sum::<f64>());
        }
        println!(
            "{k},{mu},{omega},{},{},{:.3},{:.4},{:.4},{:.4},{:.4},{:.4}",
            params.k0(), 3 * omega, (3 * omega * 16) as f64 / 1024.0,
            med(pre_max), med(pre_med), med(open_max), med(tot_max), med(single)
        );
    }
}
