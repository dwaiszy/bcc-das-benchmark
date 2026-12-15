//! Full reconstruction from exactly k selected inputs.
//!
//! BCC (k=4096, omega=16, rho=48, mu=256) decodes the whole codeword by a
//! chain of neighbouring arcs: arc 0 is decoded from 32 of its parity
//! symbols, each arc i in 1..mu-2 reuses the omega shared data symbols
//! recovered by arc i-1 and needs 16 parity symbols of its own, and the last
//! arc already knows both of its data blocks. Total inputs:
//! 32 + 16 (mu - 2) = 16 mu = k. No data symbol is given as input.
//!
//! Global RS (n=16384, k=4096) decodes from the same 4096 positions.

use std::time::{Duration, Instant};

use ark_ff::Zero;
use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};
use block_circulant_codes::benchmark_config::MasterInput;
use block_circulant_codes::fft::bcc::decoder::{decode_distributed_timed, decode_local_arc};
use block_circulant_codes::fft::rs::{fft_erasure_decode, find_offset_outside_domain};
use block_circulant_codes::pcs::whir::WhirField as F;
use block_circulant_codes::{BcParams, FftBlockCirculantCode};

const K: usize = 4096;
const N: usize = 16384;
const MU: usize = 256;
const OMEGA: usize = 16;
const RHO: usize = 48;
const SYMBOL_BYTES: usize = 16;
const REPS: usize = 10;

fn ms(d: Duration) -> f64 {
    d.as_secs_f64() * 1e3
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    (v[(v.len() - 1) / 2] + v[v.len() / 2]) / 2.0
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let message = MasterInput::generate(
        K,
        block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED"),
    )
    .embed::<F>();
    let bcc = FftBlockCirculantCode::<F>::new(BcParams { mu: MU, omega: OMEGA, rho: RHO });
    let params = *bcc.params();
    assert_eq!(params.k(), K);
    assert_eq!(params.n(), N);
    let bcc_word = bcc.encode(&message)?;

    // Selected inputs: parity symbols only.
    let mut selected = Vec::new();
    selected.extend(params.parity_block(0).into_iter().take(2 * OMEGA));
    for arc in 1..MU - 1 {
        selected.extend(params.parity_block(arc).into_iter().take(OMEGA));
    }
    selected.sort_unstable();
    assert_eq!(selected.len(), K, "chain inputs must equal k");

    let mut received = vec![None; N];
    for &p in &selected {
        received[p] = Some(bcc_word[p]);
    }

    // (1) BCC chain with the known schedule arc 0, 1, ..., mu-1.
    let mut chain_times = Vec::new();
    let mut chain_complete = true;
    let mut chain_decodes = 0;
    for rep in 0..=REPS {
        let mut state = received.clone();
        let started = Instant::now();
        let mut decodes = 0;
        for arc in 0..MU {
            if decode_local_arc(&bcc, arc, &mut state) {
                decodes += 1;
            }
        }
        let t = ms(started.elapsed());
        let ok = state.iter().zip(&bcc_word).all(|(g, e)| *g == Some(*e));
        chain_complete &= ok;
        chain_decodes = decodes;
        if rep > 0 {
            chain_times.push(t);
        }
    }

    // (2) BCC generic round-based decoder (schedule discovered at run time).
    let mut dist_wall = Vec::new();
    let mut dist_seq = Vec::new();
    let mut dist_rounds = 0;
    let mut dist_decodes = 0;
    let mut dist_complete = true;
    for rep in 0..=REPS {
        let started = Instant::now();
        let result = decode_distributed_timed(&bcc, &received);
        let t = ms(started.elapsed());
        match result {
            Ok((word, timing)) => {
                dist_complete &= word == bcc_word;
                dist_rounds = timing.rounds;
                dist_decodes = timing.local_decodes;
                if rep > 0 {
                    dist_wall.push(t);
                    dist_seq.push(ms(timing.sequential));
                }
            }
            Err(_) => {
                dist_complete = false;
                if rep > 0 {
                    dist_wall.push(t);
                    dist_seq.push(f64::NAN);
                }
            }
        }
    }

    // (2b) Alternate layout, same budget: 32 parity symbols of every even
    // arc. Round 1 decodes the mu/2 even arcs independently (recovering all
    // data); the odd arcs' parity is then re-encoded.
    let mut alt_received = vec![None; N];
    let mut alt_count = 0;
    for arc in (0..MU).step_by(2) {
        for p in params.parity_block(arc).into_iter().take(2 * OMEGA) {
            alt_received[p] = Some(bcc_word[p]);
            alt_count += 1;
        }
    }
    assert_eq!(alt_count, K);
    let mut alt_data_times = Vec::new();
    let mut alt_full_times = Vec::new();
    let mut alt_encode_times = Vec::new();
    let mut alt_max_arc = Vec::new();
    let mut alt_complete = true;
    for rep in 0..=REPS {
        let mut state = alt_received.clone();
        let started = Instant::now();
        let mut slowest = Duration::ZERO;
        for arc in (0..MU).step_by(2) {
            let t = Instant::now();
            assert!(decode_local_arc(&bcc, arc, &mut state));
            slowest = slowest.max(t.elapsed());
        }
        let data_t = ms(started.elapsed());
        // Data symbols are all known now; finish with the odd arcs.
        let t2 = Instant::now();
        for arc in (1..MU).step_by(2) {
            assert!(decode_local_arc(&bcc, arc, &mut state));
        }
        let full_t = ms(started.elapsed());
        let _odd_t = ms(t2.elapsed());
        alt_complete &= state.iter().zip(&bcc_word).all(|(g, e)| *g == Some(*e));
        // Alternative finish: re-encode the whole codeword from the data.
        let data: Vec<F> = (0..MU)
            .flat_map(|b| params.info_block(b))
            .map(|p| state[p].unwrap())
            .collect();
        let t3 = Instant::now();
        let re = bcc.encode(&data)?;
        let enc_t = ms(t3.elapsed());
        alt_complete &= re == bcc_word;
        if rep > 0 {
            alt_data_times.push(data_t);
            alt_full_times.push(full_t);
            alt_encode_times.push(enc_t);
            alt_max_arc.push(ms(slowest));
        }
    }

    // (3) Global RS from the same 4096 positions.
    let domain = Radix2EvaluationDomain::<F>::new(N).unwrap();
    let offset = find_offset_outside_domain(&domain);
    let mut coeffs = message.clone();
    coeffs.resize(N, F::zero());
    let rs_word = domain.fft(&coeffs);
    let mut rs_received = vec![None; N];
    for &p in &selected {
        rs_received[p] = Some(rs_word[p]);
    }
    let mut rs_times = Vec::new();
    let mut rs_complete = true;
    for rep in 0..=REPS {
        let started = Instant::now();
        let decoded = fft_erasure_decode(&domain, K, offset, &rs_received);
        let t = ms(started.elapsed());
        rs_complete &= decoded.as_ref().is_some_and(|w| *w == rs_word);
        if rep > 0 {
            rs_times.push(t);
        }
    }

    println!("method,inputs,input_kib,local_decodes,rounds,median_ms,median_decode_sum_ms,complete");
    let kib = (K * SYMBOL_BYTES) as f64 / 1024.0;
    println!(
        "BCC-chain,{K},{kib:.2},{chain_decodes},{MU},{:.3},{:.3},{chain_complete}",
        median(chain_times.clone()),
        median(chain_times)
    );
    println!(
        "BCC-distributed,{K},{kib:.2},{dist_decodes},{dist_rounds},{:.3},{:.3},{dist_complete}",
        median(dist_wall),
        median(dist_seq)
    );
    println!(
        "BCC-alternate-data,{K},{kib:.2},{},1,{:.3},{:.3},{alt_complete}",
        MU / 2,
        median(alt_data_times.clone()),
        median(alt_data_times.clone())
    );
    println!(
        "BCC-alternate-full-decode,{K},{kib:.2},{MU},2,{:.3},{:.3},{alt_complete}",
        median(alt_full_times.clone()),
        median(alt_full_times)
    );
    let enc = median(alt_encode_times);
    println!(
        "BCC-alternate-data+encode,{K},{kib:.2},{},1,{:.3},{:.3},{alt_complete}",
        MU / 2,
        median(alt_data_times.clone()) + enc,
        enc
    );
    println!(
        "BCC-alternate-slowest-arc,{K},{kib:.2},1,1,{:.3},{:.3},{alt_complete}",
        median(alt_max_arc.clone()),
        median(alt_max_arc)
    );
    println!(
        "global-RS,{K},{kib:.2},1,1,{:.3},{:.3},{rs_complete}",
        median(rs_times.clone()),
        median(rs_times)
    );
    Ok(())
}
