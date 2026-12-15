//! Constructed selective-repair benchmark for BCC versus a standalone 1D RS code.

use std::time::{Duration, Instant};

use ark_ff::Zero;
use ark_poly::{EvaluationDomain, Radix2EvaluationDomain};
use block_circulant_codes::benchmark_config::MasterInput;
use block_circulant_codes::fft::bcc::decoder::{decode_local_arc, decode_distributed_timed};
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

fn ms(duration: Duration) -> f64 {
    duration.as_secs_f64() * 1e3
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    (values[(values.len() - 1) / 2] + values[values.len() / 2]) / 2.0
}

struct Rs {
    domain: Radix2EvaluationDomain<F>,
    offset: F,
}

impl Rs {
    fn new() -> Self {
        let domain = Radix2EvaluationDomain::<F>::new(N).unwrap();
        let offset = find_offset_outside_domain(&domain);
        Self { domain, offset }
    }

    fn encode(&self, message: &[F]) -> Vec<F> {
        let mut coefficients = message.to_vec();
        coefficients.resize(N, F::zero());
        self.domain.fft(&coefficients)
    }

    fn fetch_and_decode(
        &self,
        original: &[F],
        erased: &[usize],
    ) -> (Option<Vec<F>>, usize, Duration) {
        let mut received = vec![None; N];
        let mut fetches = 0;
        let erased_set: Vec<bool> = {
            let mut out = vec![false; N];
            for &position in erased {
                out[position] = true;
            }
            out
        };
        for position in 0..N {
            if !erased_set[position] && fetches < K {
                received[position] = Some(original[position]);
                fetches += 1;
            }
        }
        let started = Instant::now();
        let decoded = fft_erasure_decode(&self.domain, K, self.offset, &received);
        let elapsed = started.elapsed();
        (decoded, fetches, elapsed)
    }
}

fn fetch(
    cache: &mut [Option<F>],
    downloaded: &mut Vec<usize>,
    bcc_word: &[F],
    positions: impl Iterator<Item = usize>,
) {
    for position in positions {
        if cache[position].is_none() {
            cache[position] = Some(bcc_word[position]);
            downloaded.push(position);
        }
    }
}

fn repair_neighbouring_chain(
    bcc: &FftBlockCirculantCode<F>,
    original: &[F],
    m: usize,
) -> (Vec<usize>, Vec<usize>, Vec<usize>, usize, bool) {
    let mut start = 64usize;
    if m == 8 {
        start = 120;
    } else if m == 4 {
        start = 128;
    }
    start = start.min(MU - m);

    let mut cache = vec![None; N];
    let mut downloaded = Vec::new();
    let mut recovered_overlap = Vec::new();
    let mut erasures = Vec::new();
    let mut local_decodes = 0;

    for arc in start..start + m {
        let data = bcc.params().info_block(arc);
        erasures.extend(data);
        if arc == start {
            let parity = bcc.params().parity_block(arc);
            for &position in parity.iter().take(32) {
                fetch(&mut cache, &mut downloaded, original, std::iter::once(position));
            }
            for &position in parity.iter().skip(32) {
                erasures.push(position);
            }
        } else {
            let parity = bcc.params().parity_block(arc);
            for &position in parity.iter().take(16) {
                fetch(&mut cache, &mut downloaded, original, std::iter::once(position));
            }
            for &position in parity.iter().skip(16) {
                erasures.push(position);
            }
        }
        if arc > start {
            for &position in &bcc.params().info_block(arc) {
                if cache[position].is_some() {
                    recovered_overlap.push(position);
                }
            }
        }
        if decode_local_arc(bcc, arc, &mut cache) {
            local_decodes += 1;
        }
    }
    // The overlap after the final selected arc is also chain data.
    erasures.extend(bcc.params().info_block((start + m) % MU));
    erasures.sort_unstable();
    erasures.dedup();

    let requested: Vec<usize> = erasures.clone();
    let complete = requested
        .iter()
        .all(|&position| cache[position] == Some(original[position]));
    (downloaded, recovered_overlap, requested, local_decodes, complete)
}

fn repair_stored_blocks(
    bcc: &FftBlockCirculantCode<F>,
    original: &[F],
    block_indices: &[usize],
) -> (Vec<usize>, Vec<usize>, usize, bool) {
    let mut cache = vec![None; N];
    let mut downloaded = Vec::new();
    let mut requested = Vec::new();
    let mut local_decodes = 0;

    for &block in block_indices {
        requested.extend(bcc.params().info_block(block));
        requested.extend(bcc.params().parity_block(block));

        let previous = (block + MU - 1) % MU;
        let next = (block + 1) % MU;

        let prev_info = bcc.params().info_block(previous);
        let prev_parity = bcc.params().parity_block(previous);
        let next_info = bcc.params().info_block(next);
        fetch(&mut cache, &mut downloaded, original, prev_info.into_iter());
        fetch(&mut cache, &mut downloaded, original, prev_parity.into_iter().take(16));
        fetch(&mut cache, &mut downloaded, original, next_info.into_iter());

        if decode_local_arc(bcc, previous, &mut cache) {
            local_decodes += 1;
        }
        if decode_local_arc(bcc, block, &mut cache) {
            local_decodes += 1;
        }
    }

    requested.sort_unstable();
    requested.dedup();
    let complete = requested
        .iter()
        .all(|&position| cache[position] == Some(original[position]));
    (downloaded, requested, local_decodes, complete)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let message = MasterInput::generate(
        K,
        block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED"),
    )
        .embed::<F>();
    let bcc = FftBlockCirculantCode::<F>::new(BcParams {
        mu: MU,
        omega: OMEGA,
        rho: RHO,
    });
    let bcc_word = bcc.encode(&message)?;
    let rs = Rs::new();
    let rs_word = rs.encode(&message);

    println!("workload,scheme,k,n,omega,mu,k0,rho,n0,m,erased_positions,distinct_downloaded_symbols,payload_bytes,local_decodes,decoding_rounds,median_decode_ms,complete");

    for &m in &[2usize, 4, 8] {
        let (bcc_downloaded, _, chain_requested, bcc_decodes, bcc_complete) =
            repair_neighbouring_chain(&bcc, &bcc_word, m);
        let erasures = chain_requested;

        let mut bcc_times = Vec::new();
        for repetition in 0..=REPS {
            let mut cache = vec![None; N];
            let mut downloaded = Vec::new();
            let mut start = 64usize;
            if m == 8 { start = 120; } else if m == 4 { start = 128; }
            start = start.min(MU - m);
            let started = Instant::now();
            for arc in start..start + m {
                let parity = bcc.params().parity_block(arc);
                let count = if arc == start { 32 } else { 16 };
                for &position in parity.iter().take(count) {
                    if cache[position].is_none() {
                        cache[position] = Some(bcc_word[position]);
                        downloaded.push(position);
                    }
                }
                let _ = decode_local_arc(&bcc, arc, &mut cache);
            }
            let elapsed = ms(started.elapsed());
            if repetition > 0 { bcc_times.push(elapsed); }
        }

        let mut rs_times = Vec::new();
        for _ in 0..=REPS {
            let (decoded, _, elapsed) = rs.fetch_and_decode(&rs_word, &erasures);
            assert!(decoded.is_some(), "global RS decode failed");
            let decoded = decoded.unwrap();
            for &position in &erasures {
                assert_eq!(decoded[position], rs_word[position], "global RS repair mismatch");
            }
            rs_times.push(ms(elapsed));
        }
        rs_times.remove(0);

        let bcc_erased = erasures
            .iter()
            .map(|p| p.to_string())
            .collect::<Vec<_>>()
            .join(" ");
        println!(
            "neighbouring-chain,{},{},{},16,256,32,48,80,{},\"{}\",{},{},{},{},{},{}",
            "BCC", K, N, m, bcc_erased, bcc_downloaded.len(),
            bcc_downloaded.len() * SYMBOL_BYTES, m, bcc_decodes,
            median(bcc_times), bcc_complete
        );
        println!(
            "neighbouring-chain,{},{},{},16,256,32,48,80,{},\"{}\",{},{},{},{},{},true",
            "global-RS", K, N, m, bcc_erased, K,
            K * SYMBOL_BYTES, 1, 1, median(rs_times)
        );
    }

    let separated = [
        vec![32],
        vec![32, 56],
        vec![32, 56, 80, 104],
        vec![32, 56, 80, 104, 128, 152, 176, 200],
    ];
    for block_indices in separated {
        let m = block_indices.len();
        let (bcc_downloaded, erased, bcc_decodes, bcc_complete) =
            repair_stored_blocks(&bcc, &bcc_word, &block_indices);

        let mut bcc_times = Vec::new();
        let mut rs_times = Vec::new();
        for repetition in 0..=REPS {
            let mut cache = vec![None; N];
            let mut downloaded = Vec::new();
            for &block in &block_indices {
                let previous = (block + MU - 1) % MU;
                let next = (block + 1) % MU;
                fetch(&mut cache, &mut downloaded, &bcc_word, bcc.params().info_block(previous).into_iter());
                fetch(&mut cache, &mut downloaded, &bcc_word, bcc.params().parity_block(previous).into_iter().take(16));
                fetch(&mut cache, &mut downloaded, &bcc_word, bcc.params().info_block(next).into_iter());
            }
            let started = Instant::now();
            for &block in &block_indices {
                let previous = (block + MU - 1) % MU;
                let _ = decode_local_arc(&bcc, previous, &mut cache);
                let _ = decode_local_arc(&bcc, block, &mut cache);
            }
            let elapsed = ms(started.elapsed());
            if repetition > 0 { bcc_times.push(elapsed); }

            let (decoded, fetches, rs_elapsed) = rs.fetch_and_decode(&rs_word, &erased);
            assert_eq!(fetches, K);
            assert!(decoded.is_some(), "global RS decode failed");
            let decoded = decoded.unwrap();
            for &position in &erased {
                assert_eq!(decoded[position], rs_word[position], "global RS repair mismatch");
            }
            if repetition > 0 { rs_times.push(ms(rs_elapsed)); }
        }

        let erasure_log = erased.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
        println!(
            "stored-blocks,{},{},{},16,256,32,48,80,{},\"{}\",{},{},{},{},{},{}",
            "BCC", K, N, m, erasure_log, bcc_downloaded.len(),
            bcc_downloaded.len() * SYMBOL_BYTES, 2 * m, bcc_decodes,
            median(bcc_times), bcc_complete
        );
        println!(
            "stored-blocks,{},{},{},16,256,32,48,80,{},\"{}\",{},{},{},{},{},true",
            "global-RS", K, N, m, erasure_log, K,
            K * SYMBOL_BYTES, 1, 1, median(rs_times)
        );
    }

    // Recovery-limit case: two consecutive completely lost blocks.
    let consecutive = vec![128, 129];
    let mut erased = Vec::new();
    for &block in &consecutive {
        erased.extend(bcc.params().info_block(block));
        erased.extend(bcc.params().parity_block(block));
    }
    erased.sort_unstable();

    let mut all_available = vec![None; N];
    let mut downloaded_all = Vec::new();
    for position in 0..N {
        if !erased.contains(&position) {
            all_available[position] = Some(bcc_word[position]);
            downloaded_all.push(position);
        }
    }
    let mut bcc_times = Vec::new();
    let mut bcc_rounds = 0usize;
    let mut bcc_local_decodes = 0usize;
    let mut bcc_complete = false;
    for repetition in 0..=REPS {
        let started = Instant::now();
        let result = decode_distributed_timed(&bcc, &all_available);
        let elapsed = ms(started.elapsed());
        if let Ok((word, timing)) = result {
            bcc_complete = word.iter().zip(&bcc_word).all(|(&got, &expected)| got == expected);
            bcc_rounds = timing.rounds;
            bcc_local_decodes = timing.local_decodes;
        }
        if repetition > 0 {
            bcc_times.push(elapsed);
        }
    }

    let mut rs_times = Vec::new();
    let mut rs_complete = true;
    for _ in 0..=REPS {
        let (decoded, _, elapsed) = rs.fetch_and_decode(&rs_word, &erased);
        rs_complete &= decoded
            .as_ref()
            .is_some_and(|word| word.iter().zip(&rs_word).all(|(&got, &expected)| got == expected));
        rs_times.push(ms(elapsed));
    }
    rs_times.remove(0);

    let erasure_log = erased.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
    println!(
        "consecutive-stored-blocks,{},{},{},16,256,32,48,80,2,\"{}\",{},{},{},{},{},{}",
        "BCC", K, N, erasure_log, downloaded_all.len(),
        downloaded_all.len() * SYMBOL_BYTES, bcc_rounds, bcc_local_decodes,
        median(bcc_times), bcc_complete
    );
    println!(
        "consecutive-stored-blocks,{},{},{},16,256,32,48,80,2,\"{}\",{},{},{},{},{},{}",
        "global-RS", K, N, erasure_log, K,
        K * SYMBOL_BYTES, 1, 1, median(rs_times), rs_complete
    );

    Ok(())
}
