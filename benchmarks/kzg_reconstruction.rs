//! Local repair and 2rho reconstruction for the KZG setting (Table 3):
//! BCC[mu=4] vs 2D-RS[n0=128, k0=64] over the BLS12-381 scalar field, k=4096, n=16384.
//!
//! Scenarios (medians over REPS runs, single thread):
//!  repair  the same 4096 symbols are lost in both codes:
//!          BCC  : the block (omega+rho symbols) of one arc; repaired from 3*omega symbols
//!                 of the neighbouring arcs with two local decodes (as in reconstruction.rs).
//!          2D-RS: 32 full rows (4096 symbols); every column has lost 32 symbols, so each of
//!                 the n0 columns is repaired from k0 of its surviving symbols.
//!  random  2*rho random erasures, the same positions in both codes.
//!          BCC  : distributed decoder of SVHD25 (sequential = one node, critical path = one node per arc).
//!          2D-RS: iterative row/column decoder (one node = sum of all line decodes,
//!                 one node per line = per pass, the slowest line decode, summed over passes).
use std::time::{Duration, Instant};

use ark_bls12_381::Fr as F;
use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};
use block_circulant_codes::fft::bcc::decoder::{decode_distributed_timed, decode_local_arc};
use block_circulant_codes::fft::rs::{fft_erasure_decode, find_offset_outside_domain};
use block_circulant_codes::fft::FftTwoDRsCode;
use block_circulant_codes::{BcParams, FftBlockCirculantCode};
use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::SeedableRng;

fn ms(d: Duration) -> f64 {
    d.as_secs_f64() * 1e3
}
fn med(mut v: Vec<f64>) -> f64 {
    // the first entry of every timing loop is an untimed warm-up iteration
    v.remove(0);
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    v[v.len() / 2]
}

struct Line {
    domain: Radix2EvaluationDomain<F>,
    k0: usize,
    offset: F,
}
impl Line {
    fn decode(&self, v: &[Option<F>]) -> (Vec<F>, Duration) {
        let t = Instant::now();
        let out = fft_erasure_decode(&self.domain, self.k0, self.offset, v).expect("line decode");
        (out, t.elapsed())
    }
}

/// Iterative 2D-RS decoding with per-line timing. Returns (codeword, one-node time, per-line critical path, line decodes).
fn rs2d_decode(n0: usize, line: &Line, recv: &[Option<F>]) -> (Vec<F>, f64, f64, usize) {
    let max_er = n0 - line.k0;
    let mut m = recv.to_vec();
    let (mut total, mut crit, mut decodes) = (0.0, 0.0, 0usize);
    loop {
        let mut progressed = false;
        // row pass
        let mut pass_max = 0.0f64;
        for r in 0..n0 {
            let row = &m[r * n0..(r + 1) * n0];
            let e = row.iter().filter(|v| v.is_none()).count();
            if e == 0 || e > max_er {
                continue;
            }
            let (out, dt) = line.decode(row);
            for (c, v) in out.into_iter().enumerate() {
                m[r * n0 + c] = Some(v);
            }
            total += ms(dt);
            pass_max = pass_max.max(ms(dt));
            decodes += 1;
            progressed = true;
        }
        crit += pass_max;
        // column pass
        let mut pass_max = 0.0f64;
        for c in 0..n0 {
            let col: Vec<Option<F>> = (0..n0).map(|r| m[r * n0 + c]).collect();
            let e = col.iter().filter(|v| v.is_none()).count();
            if e == 0 || e > max_er {
                continue;
            }
            let (out, dt) = line.decode(&col);
            for (r, v) in out.into_iter().enumerate() {
                m[r * n0 + c] = Some(v);
            }
            total += ms(dt);
            pass_max = pass_max.max(ms(dt));
            decodes += 1;
            progressed = true;
        }
        crit += pass_max;
        if !progressed {
            break;
        }
    }
    assert!(m.iter().all(|v| v.is_some()), "2D-RS decode failed");
    (m.into_iter().map(Option::unwrap).collect(), total, crit, decodes)
}

fn main() {
    let reps: usize = std::env::var("REPS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
    let k: usize = std::env::var("K").ok().and_then(|v| v.parse().ok()).unwrap_or(4096);
    let n = 4 * k;
    let mu: usize = std::env::var("MU").ok().and_then(|v| v.parse().ok()).unwrap_or(4);
    let omega = k / mu;
    let rho = n / mu - omega;
    let period = omega + rho;
    let params = BcParams { mu, omega, rho };
    let bcc = FftBlockCirculantCode::<F>::new(params);
    let n0 = n.isqrt();
    assert_eq!(n0 * n0, n);
    let k0 = n0 / 2;
    let rs2d = FftTwoDRsCode::<F>::new(n0, k0);
    let domain = Radix2EvaluationDomain::<F>::new(n0).unwrap();
    let line = Line { offset: find_offset_outside_domain(&domain), domain, k0 };

    let mut rng = StdRng::seed_from_u64(7);
    let msg: Vec<F> = block_circulant_codes::benchmark_config::MasterInput::generate(k, block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED")).embed::<F>();
    let cw = bcc.encode(&msg).unwrap();
    let cw2 = rs2d.encode(&msg).unwrap();
    assert_eq!(cw.len(), n);
    assert_eq!(cw2.len(), n);

    println!("k,mu,scheme,scenario,lost_symbols,downloaded_symbols,local_decodes,one_node_ms,per_node_ms,reps");

    // ---------------- repair: 4096 lost symbols ----------------
    {
        let lost = mu / 2;
        let block: Vec<usize> = (lost * period..(lost + 1) * period).collect();
        let prev = (lost + mu - 1) % mu;
        let next = (lost + 1) % mu;
        let mut keep: Vec<usize> = Vec::new();
        keep.extend(prev * period..prev * period + omega);
        keep.extend(prev * period + omega..prev * period + 2 * omega.min(rho));
        keep.extend(next * period..next * period + omega);
        let mut t = vec![];
        for _ in 0..=reps {
            let mut recv = vec![None; n];
            for &p in &keep {
                recv[p] = Some(cw[p]);
            }
            let s = Instant::now();
            assert!(decode_local_arc(&bcc, prev, &mut recv));
            assert!(decode_local_arc(&bcc, lost, &mut recv));
            t.push(ms(s.elapsed()));
            for &p in &block {
                assert_eq!(recv[p], Some(cw[p]), "BCC repair mismatch");
            }
        }
        // the two local decodes depend on each other, so one node = per node
        let m = med(t);
        println!("{k},{mu},BCC+KZG,repair,{},{},2,{m:.3},{m:.3},{reps}", block.len(), keep.len());

        // 2D-RS: lose rows 0..32 (4096 symbols); repair each column from k0 surviving rows.
        let lost_rows = block.len() / n0;
        let surv_rows: Vec<usize> = (lost_rows..n0).collect();
        let (mut one, mut per) = (vec![], vec![]);
        for _ in 0..=reps {
            let (mut tot, mut mx) = (0.0f64, 0.0f64);
            for c in 0..n0 {
                let mut col = vec![None; n0];
                for &r in &surv_rows[..k0] {
                    col[r] = Some(cw2[r * n0 + c]);
                }
                let (out, dt) = line.decode(&col);
                for r in 0..lost_rows {
                    assert_eq!(out[r], cw2[r * n0 + c], "2D-RS repair mismatch");
                }
                tot += ms(dt);
                mx = mx.max(ms(dt));
            }
            one.push(tot);
            per.push(mx);
        }
        println!("{k},{mu},2D-RS+KZG,repair,{},{},{n0},{:.3},{:.3},{reps}", lost_rows * n0, n0 * k0, med(one), med(per));
    }

    // ---------------- reconstruction: 2rho random erasures ----------------
    {
        let mut all: Vec<usize> = (0..n).collect();
        all.shuffle(&mut rng);
        let erased: Vec<usize> = all[..2 * rho].to_vec();
        let mut rb: Vec<Option<F>> = cw.iter().map(|&x| Some(x)).collect();
        let mut rr: Vec<Option<F>> = cw2.iter().map(|&x| Some(x)).collect();
        for &p in &erased {
            rb[p] = None;
            rr[p] = None;
        }
        let (mut one, mut per) = (vec![], vec![]);
        let mut ld = 0;
        for _ in 0..=reps {
            let (out, t) = decode_distributed_timed(&bcc, &rb).expect("BCC decode");
            assert_eq!(out, cw, "BCC decode mismatch");
            one.push(ms(t.sequential));
            per.push(ms(t.critical_path));
            ld = t.local_decodes;
        }
        println!("{k},{mu},BCC+KZG,reconstruct_2rho,{},{},{ld},{:.3},{:.3},{reps}", 2 * rho, n - 2 * rho, med(one), med(per));
        let (mut one, mut per) = (vec![], vec![]);
        let mut ld = 0;
        for _ in 0..=reps {
            let (out, tot, crit, d) = rs2d_decode(n0, &line, &rr);
            assert_eq!(out, cw2, "2D-RS decode mismatch");
            one.push(tot);
            per.push(crit);
            ld = d;
        }
        println!("{k},{mu},2D-RS+KZG,reconstruct_2rho,{},{},{ld},{:.3},{:.3},{reps}", 2 * rho, n - 2 * rho, med(one), med(per));
    }
}
