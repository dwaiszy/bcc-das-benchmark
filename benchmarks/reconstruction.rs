//! Repair and reconstruction: BCC (Table 4 geometry) vs a 1D RS code of the
//! same length and rate (the code FRIDA uses), both over the WHIR field.
//!
//! Scenarios (medians over REPS runs):
//!  repair    one lost arc block (the omega+rho symbols listed for arc i).
//!            BCC: local repair from arcs i-1 and i (3*omega symbols).
//!            RS : global decode from k surviving symbols.
//!  random    2*rho random erasures (= n - t_BCC), same pattern for both codes.
//!  burst     2*rho erasures concentrated on arcs i, i+1 (needs Phase 2), same pattern.
//!  threshold each code at its own reception threshold: BCC n-2rho, RS k symbols.

use std::time::{Duration, Instant};

use ark_ff::Zero;
use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};
use block_circulant_codes::fft::bcc::decoder::{decode_distributed_timed, decode_local_arc};
use block_circulant_codes::fft::rs::{fft_erasure_decode, find_offset_outside_domain};
use block_circulant_codes::pcs::whir::WhirField as F;
use block_circulant_codes::{BcParams, FftBlockCirculantCode};
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::SeedableRng;

const SYMBOL_BYTES: usize = 16; // Goldilocks^2 element

fn ms(d: Duration) -> f64 {
    d.as_secs_f64() * 1e3
}
fn med(mut v: Vec<f64>) -> f64 {
    // the first entry of every timing loop is an untimed warm-up iteration
    v.remove(0);
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

struct Rs {
    domain: Radix2EvaluationDomain<F>,
    k: usize,
    offset: F,
}
impl Rs {
    fn new(k: usize, n: usize) -> Self {
        let domain = Radix2EvaluationDomain::<F>::new(n).unwrap();
        assert_eq!(domain.size(), n);
        let offset = find_offset_outside_domain(&domain);
        Self { domain, k, offset }
    }
    fn encode(&self, msg: &[F]) -> Vec<F> {
        let mut c = msg.to_vec();
        c.resize(self.domain.size(), F::zero());
        self.domain.fft(&c)
    }
    /// Returns decode time.
    fn decode(&self, received: &[Option<F>], expect: &[F]) -> Duration {
        let t = Instant::now();
        let out = fft_erasure_decode(&self.domain, self.k, self.offset, received).expect("RS decode");
        let dt = t.elapsed();
        assert_eq!(out, expect, "RS decode mismatch");
        dt
    }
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
    let reps: usize = std::env::var("REPS").ok().and_then(|v| v.parse().ok()).unwrap_or(20);
    println!("k,mu,omega,rho,n0,scenario,bcc_symbols,rs_symbols,bcc_kib,rs_kib,bcc_seq_ms,bcc_dist_ms,bcc_rounds,bcc_local_decodes,bcc_max_symbols_per_node,rs_ms");
    for (k, mu) in kmu_pairs(&[(64usize, 32usize), (256, 32), (1024, 64), (4096, 64)]) {
        let n = 4 * k;
        let omega = k / mu;
        let rho = n / mu - omega;
        let params = BcParams { mu, omega, rho };
        let period = omega + rho;
        let code = FftBlockCirculantCode::<F>::new(params);
        let rs = Rs::new(k, n);
        let mut rng = StdRng::seed_from_u64(7);
        let msg: Vec<F> = block_circulant_codes::benchmark_config::MasterInput::generate(k, block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED")).embed::<F>();
        let cw = code.encode(&msg).unwrap();
        let rs_cw = rs.encode(&msg);
        let lost = mu / 2; // arc whose block is lost
        let block: Vec<usize> = (lost * period..(lost + 1) * period).collect();

        let row = |name: &str, bs: usize, rsym: usize, bseq: f64, bdist: f64, rounds: usize, ld: usize, maxs: usize, rms: f64| {
            println!(
                "{k},{mu},{omega},{rho},{},{name},{bs},{rsym},{:.3},{:.3},{bseq:.4},{bdist:.4},{rounds},{ld},{maxs},{rms:.4}",
                params.n0(), (bs * SYMBOL_BYTES) as f64 / 1024.0, (rsym * SYMBOL_BYTES) as f64 / 1024.0
            );
        };

        // ---- repair one lost arc block ----
        {
            let prev = (lost + mu - 1) % mu;
            let next = (lost + 1) % mu;
            // Download: info(prev) + omega symbols of parity(prev) + info(next) = 3*omega.
            let mut keep: Vec<usize> = Vec::new();
            keep.extend(prev * period..prev * period + omega);
            keep.extend(prev * period + omega..prev * period + 2 * omega.min(rho));
            keep.extend(next * period..next * period + omega);
            let (mut seq, mut dist) = (vec![], vec![]);
            for _ in 0..=reps {
                let mut recv = vec![None; n];
                for &p in &keep {
                    recv[p] = Some(cw[p]);
                }
                let t = Instant::now();
                assert!(decode_local_arc(&code, prev, &mut recv)); // recovers info(lost)
                assert!(decode_local_arc(&code, lost, &mut recv)); // recovers parity(lost)
                let dt = t.elapsed();
                for &p in &block {
                    assert_eq!(recv[p], Some(cw[p]), "BCC repair mismatch");
                }
                seq.push(ms(dt));
                dist.push(ms(dt)); // the two steps depend on each other
            }
            // RS: download any k surviving symbols, decode globally.
            let mut surv: Vec<usize> = (0..n).filter(|p| !block.contains(p)).collect();
            let mut rms = vec![];
            for _ in 0..=reps {
                surv.shuffle(&mut rng);
                let mut recv = vec![None; n];
                for &p in &surv[..k] {
                    recv[p] = Some(rs_cw[p]);
                }
                rms.push(ms(rs.decode(&recv, &rs_cw)));
            }
            row("repair_one_arc_block", keep.len(), k, med(seq), med(dist), 2, 2, 2 * omega, med(rms));
        }

        // ---- full reconstruction with a shared erasure pattern ----
        let mut run_shared = |name: &str, erased: &[usize], rng: &mut StdRng| {
            let _ = rng;
            let mut recv_b = cw.iter().map(|&x| Some(x)).collect::<Vec<_>>();
            let mut recv_r = rs_cw.iter().map(|&x| Some(x)).collect::<Vec<_>>();
            for &p in erased {
                recv_b[p] = None;
                recv_r[p] = None;
            }
            let (mut seq, mut dist, mut rms) = (vec![], vec![], vec![]);
            let mut last = None;
            for _ in 0..=reps {
                let (out, t) = decode_distributed_timed(&code, &recv_b).expect("BCC decode");
                assert_eq!(out, cw, "BCC decode mismatch");
                seq.push(ms(t.sequential));
                dist.push(ms(t.critical_path));
                last = Some(t);
                rms.push(ms(rs.decode(&recv_r, &rs_cw)));
            }
            let t = last.unwrap();
            row(name, n - erased.len(), n - erased.len(), med(seq), med(dist), t.rounds, t.local_decodes, t.max_symbols_per_node, med(rms));
        };

        let mut all: Vec<usize> = (0..n).collect();
        all.shuffle(&mut rng);
        let random: Vec<usize> = all[..2 * rho].to_vec();
        run_shared("random_2rho_erasures", &random, &mut rng);

        // burst: parity(i) [rho - omega/2], info(i+1) [omega], parity(i+1) [rho - omega/2]
        let i = lost;
        let j = (i + 1) % mu;
        let a = rho - omega / 2;
        let mut burst: Vec<usize> = (i * period + omega..i * period + omega + a).collect();
        burst.extend(j * period..j * period + omega);
        burst.extend(j * period + omega..j * period + omega + a);
        assert!(burst.len() <= 2 * rho);
        run_shared("burst_2rho_erasures_phase2", &burst, &mut rng);

        // ---- each code at its own reception threshold ----
        {
            let mut recv_r = vec![None; n];
            all.shuffle(&mut rng);
            for &p in &all[..k] {
                recv_r[p] = Some(rs_cw[p]);
            }
            let mut rms = vec![];
            for _ in 0..=reps {
                rms.push(ms(rs.decode(&recv_r, &rs_cw)));
            }
            let mut recv_b = cw.iter().map(|&x| Some(x)).collect::<Vec<_>>();
            for &p in &random {
                recv_b[p] = None;
            }
            let (mut seq, mut dist) = (vec![], vec![]);
            let mut last = None;
            for _ in 0..=reps {
                let (out, t) = decode_distributed_timed(&code, &recv_b).expect("BCC decode");
                assert_eq!(out, cw);
                seq.push(ms(t.sequential));
                dist.push(ms(t.critical_path));
                last = Some(t);
            }
            let t = last.unwrap();
            row("own_reception_threshold", n - 2 * rho, k, med(seq), med(dist), t.rounds, t.local_decodes, t.max_symbols_per_node, med(rms));
        }
    }
}
