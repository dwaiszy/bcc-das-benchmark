//! Local repair and 2rho reconstruction for the KZG setting (Table 3):
//! BCC[mu=4] vs 2D-RS[n0=128, k0=64] over the BLS12-381 scalar field, k=4096, n=16384.
//!
//! Set KZG_ERASURE_P=128 to erase p symbols for local repair and 2p for
//! reconstruction, with the same p at every arc count. For reconstruction,
//! downloaded_symbols counts the symbols supplied to a node starting with none.
//! The main repair comparison uses the same contiguous positions in all
//! schemes, and reconstruction uses the same shuffled positions.
//!
//! Default scenarios (medians over REPS runs, single thread):
//!  repair  the same 4096 symbols are lost in both codes:
//!          BCC  : the block (omega+rho symbols) of one arc; repaired from 3*omega symbols
//!                 of the neighbouring arcs with two local decodes (as in reconstruction.rs).
//!          2D-RS: 32 full rows (4096 symbols); every column has lost 32 symbols, so each of
//!                 the n0 columns is repaired from k0 of its surviving symbols.
//!          2D-RS (rows, spread): the same number of lost symbols, placed so that every
//!                 affected row loses n0-k0 symbols and is repaired from its own k0
//!                 survivors (the most favourable placement for 2D-RS).
//!          1D-RS: the same lost positions; one RS code has no local repair, so a node
//!                 decodes the length-n codeword from k symbols.
//!  random  2*rho random erasures, the same positions in all codes.
//!          BCC  : distributed decoder of SVHD25 (sequential = one node, critical path = one node per arc).
//!          2D-RS: iterative row/column decoder (one node = sum of all line decodes,
//!                 one node per line = per pass, the slowest line decode, summed over passes).
use std::time::{Duration, Instant};

use ark_bls12_381::Fr as F;
use ark_ff::Zero;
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

fn group_erasures(
    mask: &[usize],
    group_count: usize,
    group_of: impl Fn(usize) -> usize,
) -> Vec<Vec<usize>> {
    let mut groups = vec![Vec::new(); group_count];
    for &position in mask {
        groups[group_of(position)].push(position);
    }
    groups
}

fn measure_repair(
    codeword: &[F],
    mask: &[usize],
    reps: usize,
    mut repair: impl FnMut(&mut Vec<Option<F>>) -> usize,
) -> (f64, usize) {
    let mut received: Vec<_> = codeword.iter().copied().map(Some).collect();
    for &position in mask {
        received[position] = None;
    }
    let mut times = Vec::with_capacity(reps + 1);
    let mut decode_count = 0;
    for _ in 0..=reps {
        let mut attempt = received.clone();
        let start = Instant::now();
        decode_count = repair(&mut attempt);
        times.push(ms(start.elapsed()));
        for &position in mask {
            assert_eq!(
                attempt[position],
                Some(codeword[position]),
                "repair mismatch at {position}",
            );
        }
    }
    (med(times), decode_count)
}

fn run_matched_repairs(
    bcc: &FftBlockCirculantCode<F>,
    bcc_word: &[F],
    rs_word: &[F],
    line: &Line,
    mu: usize,
    reps: usize,
) {
    let n = bcc_word.len();
    let k = n / 4;
    let width = line.domain.size();
    let period = n / mu;
    assert_eq!(n, 16384, "matched repair workloads use k=4096");
    assert!(reps > 0, "REPS must be positive");
    let mut rng = StdRng::seed_from_u64(20261214);
    let mut masks = vec![(n / 2..n / 2 + 64).collect::<Vec<_>>()];
    for _ in 0..10 {
        let mut positions: Vec<usize> = (0..n).collect();
        positions.shuffle(&mut rng);
        positions.truncate(128);
        positions.sort_unstable();
        assert!(!masks.contains(&positions), "duplicate erasure mask");
        masks.push(positions);
    }

    println!("k,mu,scenario,trial,scheme,axis,lost_symbols,affected_rows,affected_columns,local_decodes,one_node_ms,reps,erased_indices");
    for (trial, mask) in masks.iter().enumerate() {
        let scenario = if trial == 0 { "single_local_64" } else { "random_128" };
        let lost_symbols = mask.len();
        let indices = mask.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
        let arcs = group_erasures(mask, mu, |p| p / period);
        let rows = group_erasures(mask, width, |p| p / width);
        let columns = group_erasures(mask, width, |p| p % width);
        let affected_rows = rows.iter().filter(|group| !group.is_empty()).count();
        let affected_columns = columns.iter().filter(|group| !group.is_empty()).count();
        if trial == 0 {
            assert_eq!(affected_rows, 1, "64-erasure mask must fit in one row");
            assert_eq!(arcs.iter().filter(|group| !group.is_empty()).count(), 1);
        }

        let (time, decodes) = measure_repair(bcc_word, mask, reps, |received| {
            let mut decodes = 0;
            for (arc, erased) in arcs.iter().enumerate() {
                if erased.iter().any(|&p| received[p].is_none()) {
                    assert!(decode_local_arc(bcc, arc, received), "BCC local decode failed");
                    decodes += 1;
                }
            }
            decodes
        });
        println!("{k},{mu},{scenario},{trial},BCC+KZG,arc,{lost_symbols},{affected_rows},{affected_columns},{decodes},{time:.3},{reps},{indices}");

        for (axis, groups) in [("row", &rows), ("column", &columns)] {
            if trial == 0 && axis == "column" {
                continue;
            }
            assert!(
                groups.iter().all(|group| group.len() <= width - line.k0),
                "2D-RS line exceeds its erasure budget",
            );
            let (time, decodes) = measure_repair(rs_word, mask, reps, |received| {
                let mut decodes = 0;
                for (line_index, erased) in groups.iter().enumerate() {
                    if erased.is_empty() {
                        continue;
                    }
                    let input: Vec<_> = (0..width)
                        .map(|i| {
                            let p = if axis == "row" {
                                line_index * width + i
                            } else {
                                i * width + line_index
                            };
                            received[p]
                        })
                        .collect();
                    let repaired = fft_erasure_decode(&line.domain, line.k0, line.offset, &input)
                        .expect("2D-RS local decode");
                    for &p in erased {
                        let i = if axis == "row" { p % width } else { p / width };
                        received[p] = Some(repaired[i]);
                    }
                    decodes += 1;
                }
                decodes
            });
            println!("{k},{mu},{scenario},{trial},2D-RS+KZG,{axis},{lost_symbols},{affected_rows},{affected_columns},{decodes},{time:.3},{reps},{indices}");
        }
    }
}

fn time_equal_storage_decode(
    domain: &Radix2EvaluationDomain<F>,
    helpers: &[(usize, F)],
    erased: &[(usize, F)],
    repetitions: usize,
) -> f64 {
    let mut received = vec![None; domain.size()];
    for &(position, symbol) in helpers {
        assert!(received[position].replace(symbol).is_none(), "duplicate helper position");
    }
    assert!(erased.iter().all(|&(position, _)| received[position].is_none()));

    let offset = find_offset_outside_domain(domain);
    let mut times = Vec::with_capacity(repetitions);
    for repetition in 0..=repetitions {
        let start = Instant::now();
        let decoded = fft_erasure_decode(domain, helpers.len(), offset, &received)
            .expect("local repair failed");
        let elapsed = ms(start.elapsed());
        if repetition > 0 {
            times.push(elapsed);
        }
        for &(position, expected) in erased {
            assert_eq!(decoded[position], expected, "repair mismatch at FFT index {position}");
        }
    }
    times.sort_by(f64::total_cmp);
    (times[(times.len() - 1) / 2] + times[times.len() / 2]) / 2.0
}

fn run_equal_storage_repair(repetitions: usize) {
    const K: usize = 4096;
    const N: usize = 16384;
    const MU: usize = 128;
    const K0: usize = 64;
    const ROW_LEN: usize = 128;
    const ALIGNED_BLOCK: usize = 64;
    const MASKS: usize = 10;
    assert!(repetitions > 0, "REPS must be positive");

    let omega = K / MU;
    let rho = N / MU - omega;
    let bcc = FftBlockCirculantCode::<F>::new(BcParams { mu: MU, omega, rho });
    let params = bcc.params();
    let rs2d = FftTwoDRsCode::<F>::new(ROW_LEN, K0);
    assert_eq!((params.k(), params.n(), params.k0()), (K, N, K0));
    assert_eq!((rs2d.k(), rs2d.n(), rs2d.k0()), (K, N, K0));
    assert_eq!(params.period(), ROW_LEN);

    let message = block_circulant_codes::benchmark_config::MasterInput::generate(
        K,
        block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED"),
    )
    .embed::<F>();
    let bcc_word = bcc.encode(&message).expect("BCC encoding failed");
    let rs_word = rs2d.encode(&message).expect("2D-RS encoding failed");
    let bcc_domain = Radix2EvaluationDomain::<F>::new(params.num_eval_points()).unwrap();
    let rs_domain = Radix2EvaluationDomain::<F>::new(ROW_LEN).unwrap();

    let block_start = ALIGNED_BLOCK * ROW_LEN;
    let positions = block_start..block_start + ROW_LEN;
    let arc_support = params.local_support(ALIGNED_BLOCK);
    for p in positions.clone() {
        assert!(arc_support.contains(&p), "selected position lies outside the BCC arc");
        assert_eq!(bcc.eval_point(p), bcc_domain.element(bcc.domain_index(p)));
    }

    let mut rng = StdRng::seed_from_u64(20261214);
    println!("scheme,k,n,mu,n0,k0,local_parity,fft_domain,trial,erased_symbols,helper_symbols,median_ms,reps,erased_indices,helper_indices");
    for trial in 1..=MASKS {
        let mut shuffled: Vec<_> = positions.clone().collect();
        shuffled.shuffle(&mut rng);
        let mut erased = shuffled[..K0].to_vec();
        let mut helpers = shuffled[K0..].to_vec();
        erased.sort_unstable();
        helpers.sort_unstable();
        let erased_indices = erased.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
        let helper_indices = helpers.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");

        let mut configurations = [
            ("BCC", "128", params.n0(), &bcc_domain, &bcc_word),
            ("2D-RS", "", ROW_LEN, &rs_domain, &rs_word),
        ];
        if trial % 2 == 0 {
            configurations.reverse();
        }
        for (scheme, mu, n0, domain, word) in configurations {
            let local_symbols = |indices: &[usize]| -> Vec<_> {
                indices.iter().map(|&p| {
                    let fft_index = if scheme == "BCC" { bcc.domain_index(p) } else { p % ROW_LEN };
                    (fft_index, word[p])
                }).collect()
            };
            let elapsed = time_equal_storage_decode(
                domain, &local_symbols(&helpers), &local_symbols(&erased), repetitions,
            );
            println!("{scheme},{K},{N},{mu},{n0},{K0},{},{},{trial},{K0},{K0},{elapsed:.6},{repetitions},{erased_indices},{helper_indices}", n0 - K0, domain.size());
        }
    }
}

fn time_matched_reconstruction(
    expected: &[F],
    repetitions: usize,
    mut decode: impl FnMut() -> Vec<F>,
) -> f64 {
    let mut elapsed_ms = Vec::with_capacity(repetitions);
    for repetition in 0..=repetitions {
        let start = Instant::now();
        let decoded = decode();
        let elapsed = ms(start.elapsed());
        if repetition > 0 {
            elapsed_ms.push(elapsed);
        }
        assert_eq!(decoded.as_slice(), expected, "whole-codeword mismatch");
    }
    elapsed_ms.sort_by(f64::total_cmp);
    (elapsed_ms[(repetitions - 1) / 2] + elapsed_ms[repetitions / 2]) / 2.0
}

fn decode_bcc_arc_set(bcc: &FftBlockCirculantCode<F>, received: &mut Vec<Option<F>>, parity: usize) {
    for arc in (parity..bcc.params().mu).step_by(2) {
        assert!(decode_local_arc(bcc, arc, received), "BCC arc {arc} decode failed");
    }
}

fn time_bcc_reconstruction_phases(
    bcc: &FftBlockCirculantCode<F>,
    input: &[Option<F>],
    expected: &[F],
    first_parity: usize,
    repetitions: usize,
) -> (usize, usize, f64, f64, f64) {
    let params = bcc.params();
    let second_parity = 1 - first_parity;
    let mut first_times = Vec::with_capacity(repetitions);
    let mut second_times = Vec::with_capacity(repetitions);
    let mut total_times = Vec::with_capacity(repetitions);
    let mut reused_downloads = 0;
    let mut reused_recovered = 0;

    for repetition in 0..=repetitions {
        let mut received = input.to_vec();
        let start = Instant::now();
        decode_bcc_arc_set(bcc, &mut received, first_parity);
        let first = ms(start.elapsed());

        if repetition == 0 {
            for arc in (second_parity..params.mu).step_by(2) {
                let next = (arc + 1) % params.mu;
                assert!(params.parity_block(arc).iter().all(|&p| received[p].is_none()));
                for p in params.info_block(arc).into_iter().chain(params.info_block(next)) {
                    assert_eq!(received[p], Some(expected[p]), "missing decoded overlap");
                    if input[p].is_some() {
                        reused_downloads += 1;
                    } else {
                        reused_recovered += 1;
                    }
                }
            }
            assert_eq!(reused_downloads + reused_recovered, params.k());
        }

        let start = Instant::now();
        decode_bcc_arc_set(bcc, &mut received, second_parity);
        let second = ms(start.elapsed());
        if repetition > 0 {
            first_times.push(first);
            second_times.push(second);
            total_times.push(first + second);
        }
        assert!(received.iter().zip(expected).all(|(&symbol, &value)| symbol == Some(value)), "whole-codeword mismatch");
    }

    let median = |mut times: Vec<f64>| {
        times.sort_by(f64::total_cmp);
        (times[(repetitions - 1) / 2] + times[repetitions / 2]) / 2.0
    };
    (reused_downloads, reused_recovered, median(first_times), median(second_times), median(total_times))
}

fn run_matched_reconstruction(repetitions: usize) {
    const K: usize = 4096;
    const N: usize = 16384;
    const MU: usize = 128;
    const ROW_LEN: usize = 128;
    const K0: usize = 64;
    const P: usize = 64;
    const ERASURES: usize = 2 * P;
    assert!(repetitions > 0, "REPS must be positive");
    let selective = std::env::var("KZG_SELECTIVE_RECONSTRUCTION").as_deref() == Ok("1");
    let phases = std::env::var("KZG_BCC_RECONSTRUCTION_PHASES").as_deref() == Ok("1");
    assert!(!phases || selective, "phase reporting requires selective reconstruction");

    let omega = K / MU;
    let rho = N / MU - omega;
    assert!(ERASURES <= 2 * rho);
    let bcc = FftBlockCirculantCode::<F>::new(BcParams { mu: MU, omega, rho });
    let rs2d = FftTwoDRsCode::<F>::new(ROW_LEN, K0);
    assert_eq!((bcc.params().k(), bcc.params().n(), bcc.params().k0()), (K, N, K0));
    assert_eq!((rs2d.k(), rs2d.n(), rs2d.k0()), (K, N, K0));
    let domain = Radix2EvaluationDomain::<F>::new(ROW_LEN).unwrap();
    let line = Line { offset: find_offset_outside_domain(&domain), domain, k0: K0 };
    let message = block_circulant_codes::benchmark_config::MasterInput::generate(
        K,
        block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED"),
    )
    .embed::<F>();
    let bcc_word = bcc.encode(&message).expect("BCC encoding failed");
    let rs_word = rs2d.encode(&message).expect("2D-RS encoding failed");
    let mut rng = StdRng::seed_from_u64(20261215);

    if phases {
        println!("trial,k,n,mu,k0,global_erasures,first_arc_parity,first_arcs,first_download_symbols,first_decode_ms,second_arcs,second_download_symbols,second_shared_from_download,second_shared_recovered,second_decode_ms,total_decode_ms,reps,erased_indices");
    } else {
        let download_column = if selective { ",downloaded_indices" } else { "" };
        println!("scheme,k,n,mu,k0,p,global_erasures,downloaded_symbols,trial,reconstruct_ms,reps,erased_indices{download_column}");
    }
    for trial in 1..=10 {
        let mut erased: Vec<_> = (0..N).collect();
        erased.shuffle(&mut rng);
        erased.truncate(ERASURES);
        erased.sort_unstable();
        let indices = erased.iter().map(|p| p.to_string()).collect::<Vec<_>>().join(" ");
        let mut unavailable = vec![false; N];
        for &position in &erased {
            unavailable[position] = true;
        }

        let (bcc_input, rs_input, first_parity) = if selective {
            // Alternating arcs have disjoint supports and cover all data symbols.
            let helpers: Vec<Vec<usize>> = (0..MU).map(|arc| {
                bcc.params().local_support(arc).into_iter()
                    .filter(|&p| !unavailable[p]).take(K0).collect()
            }).collect();
            let parity = (0..2).find(|&p| helpers.iter().skip(p).step_by(2).all(|h| h.len() == K0))
                .expect("neither alternating set of BCC arcs is locally decodable");
            let mut bcc_input = vec![None; N];
            for &position in helpers.iter().skip(parity).step_by(2).flatten() {
                assert!(bcc_input[position].replace(bcc_word[position]).is_none());
            }

            // Any K0 decodable rows supply K0 evaluations for every column.
            let rows = (0..ROW_LEN).map(|row| {
                (row * ROW_LEN..(row + 1) * ROW_LEN)
                    .filter(|&p| !unavailable[p]).take(K0).collect::<Vec<_>>()
            }).filter(|h| h.len() == K0).take(K0);
            let mut rs_input = vec![None; N];
            for position in rows.flatten() {
                assert!(rs_input[position].replace(rs_word[position]).is_none());
            }
            assert_eq!(bcc_input.iter().flatten().count(), K);
            assert_eq!(rs_input.iter().flatten().count(), K);
            (bcc_input, rs_input, Some(parity))
        } else {
            let available_word = |word: &[F]| -> Vec<Option<F>> {
                word.iter().zip(&unavailable).map(|(&value, &missing)| (!missing).then_some(value)).collect()
            };
            (available_word(&bcc_word), available_word(&rs_word), None)
        };

        if phases {
            let parity = first_parity.expect("expected an alternating set of arcs");
            let downloaded = bcc_input.iter().flatten().count();
            let (reused_downloads, reused_recovered, first_ms, second_ms, total_ms) =
                time_bcc_reconstruction_phases(&bcc, &bcc_input, &bcc_word, parity, repetitions);
            let arc_count = MU / 2;
            println!("{trial},{K},{N},{MU},{K0},{ERASURES},{parity},{arc_count},{downloaded},{first_ms:.6},{arc_count},0,{reused_downloads},{reused_recovered},{second_ms:.6},{total_ms:.6},{repetitions},{indices}");
            continue;
        }

        let mut schemes = ["BCC", "2D-RS"];
        if trial % 2 == 0 {
            schemes.reverse();
        }
        for scheme in schemes {
            let (mu, supplied, elapsed) = if scheme == "BCC" {
                let elapsed = time_matched_reconstruction(&bcc_word, repetitions, || {
                    if let Some(parity) = first_parity {
                        let mut recovered = bcc_input.clone();
                        for phase in [parity, 1 - parity] {
                            decode_bcc_arc_set(&bcc, &mut recovered, phase);
                        }
                        recovered.into_iter().map(|v| v.expect("unrecovered BCC symbol")).collect()
                    } else {
                        decode_distributed_timed(&bcc, &bcc_input).expect("BCC reconstruction failed").0
                    }
                });
                ("128", &bcc_input, elapsed)
            } else {
                let elapsed = time_matched_reconstruction(&rs_word, repetitions, || {
                    rs2d_decode(ROW_LEN, &line, &rs_input).0
                });
                ("", &rs_input, elapsed)
            };
            let downloaded = supplied.iter().flatten().count();
            let download_log = if selective {
                let positions = supplied.iter().enumerate().filter(|(_, value)| value.is_some())
                    .map(|(p, _)| p.to_string()).collect::<Vec<_>>().join(" ");
                format!(",{positions}")
            } else {
                String::new()
            };
            println!("{scheme},{K},{N},{mu},{K0},{P},{ERASURES},{downloaded},{trial},{elapsed:.6},{repetitions},{indices}{download_log}");
        }
    }
}

fn main() {
    if std::env::var("KZG_MATCHED_STORAGE_RECONSTRUCTION").as_deref() == Ok("1") {
        let repetitions = std::env::var("REPS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
        run_matched_reconstruction(repetitions);
        return;
    }
    if std::env::var("KZG_MATCHED_STORAGE_REPAIR").as_deref() == Ok("1") {
        let repetitions = std::env::var("REPS").ok().and_then(|v| v.parse().ok()).unwrap_or(10);
        run_equal_storage_repair(repetitions);
        return;
    }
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
    let erasure_p = std::env::var("KZG_ERASURE_P")
        .ok()
        .map(|value| value.parse::<usize>().expect("invalid KZG_ERASURE_P"));
    let fixed_erasures = std::env::var("KZG_FIXED_ERASURES")
        .ok()
        .map(|value| value.parse::<usize>().expect("invalid KZG_FIXED_ERASURES"));
    assert!(erasure_p.is_none() || fixed_erasures.is_none(), "set only one erasure override");
    let fixed_repair_erasures = erasure_p.or(fixed_erasures);
    if let Some(count) = fixed_repair_erasures {
        assert!(count > 0 && count % n0 == 0, "repair requires whole 2D-RS rows");
        assert!(count <= period, "repair must fit in one BCC arc block");
    }
    assert!(erasure_p.unwrap_or(0) <= rho, "p must fit within the BCC local redundancy");
    let reconstruction_erasures = erasure_p.map(|p| 2 * p).or(fixed_erasures).unwrap_or(2 * rho);
    assert!(reconstruction_erasures <= 2 * rho, "too many erasures for BCC reconstruction");
    let rs2d = FftTwoDRsCode::<F>::new(n0, k0);
    let domain = Radix2EvaluationDomain::<F>::new(n0).unwrap();
    let line = Line { offset: find_offset_outside_domain(&domain), domain, k0 };

    let mut rng = StdRng::seed_from_u64(7);
    let msg: Vec<F> = block_circulant_codes::benchmark_config::MasterInput::generate(k, block_circulant_codes::benchmark_config::configured_seed("DAS_BENCH_INPUT_SEED")).embed::<F>();
    let cw = bcc.encode(&msg).unwrap();
    let cw2 = rs2d.encode(&msg).unwrap();
    // 1D-RS: one RS code over the size-n domain, message = evaluations on the size-k domain.
    let dom_k = Radix2EvaluationDomain::<F>::new(k).unwrap();
    let dom_n = Radix2EvaluationDomain::<F>::new(n).unwrap();
    let line1d = Line { offset: find_offset_outside_domain(&dom_n), domain: dom_n, k0: k };
    let cw1 = {
        let mut c = dom_k.ifft(&msg);
        c.resize(n, F::zero());
        dom_n.fft(&c)
    };
    assert_eq!(cw.len(), n);
    assert_eq!(cw2.len(), n);

    if std::env::var("KZG_MATCHED_LOCAL_REPAIR").as_deref() == Ok("1") {
        run_matched_repairs(&bcc, &cw, &cw2, &line, mu, reps);
        return;
    }

    println!("k,mu,scheme,scenario,lost_symbols,downloaded_symbols,local_decodes,one_node_ms,per_node_ms,reps");

    // ---------------- local repair ----------------
    {
        let lost = mu / 2;
        let first_erased = lost * period;
        let block = first_erased..first_erased + fixed_repair_erasures.unwrap_or(period);
        let prev = (lost + mu - 1) % mu;
        let next = (lost + 1) % mu;
        let needs_previous_arc = block.len() > rho;
        let mut keep: Vec<usize> = Vec::new();
        if needs_previous_arc {
            keep.extend(prev * period..prev * period + 2 * omega);
            keep.extend(next * period..next * period + omega);
        } else {
            // A partial loss within this arc can be repaired with its own
            // received symbols, including the overlap with the next arc.
            keep.extend(
                (block.end..first_erased + period)
                    .chain(next * period..next * period + omega)
                    .take(2 * omega),
            );
            assert_eq!(keep.len(), 2 * omega);
        }
        assert!(keep.iter().all(|p| !block.contains(p)));
        let mut t = vec![];
        for _ in 0..=reps {
            let mut recv = vec![None; n];
            for &p in &keep {
                recv[p] = Some(cw[p]);
            }
            let s = Instant::now();
            if needs_previous_arc {
                assert!(decode_local_arc(&bcc, prev, &mut recv));
            }
            assert!(decode_local_arc(&bcc, lost, &mut recv));
            t.push(ms(s.elapsed()));
            for p in block.clone() {
                assert_eq!(recv[p], Some(cw[p]), "BCC repair mismatch");
            }
        }
        // If there are two decodes, they depend on each other.
        let decodes = if needs_previous_arc { 2 } else { 1 };
        let m = med(t);
        println!("{k},{mu},BCC+KZG,repair,{},{},{decodes},{m:.3},{m:.3},{reps}", block.len(), keep.len());

        // In fixed mode the same contiguous erasures cover full 2D-RS rows.
        // Repair each column from k0 symbols in unaffected rows.
        let lost_rows = block.len() / n0;
        let first_lost_row = fixed_repair_erasures.map_or(0, |_| {
            assert_eq!(first_erased % n0, 0, "repair mask must start on a row boundary");
            first_erased / n0
        });
        let erased_rows = first_lost_row..first_lost_row + lost_rows;
        let surv_rows: Vec<usize> = (0..n0).filter(|r| !erased_rows.contains(r)).collect();
        let (mut one, mut per) = (vec![], vec![]);
        for _ in 0..=reps {
            let (mut tot, mut mx) = (0.0f64, 0.0f64);
            for c in 0..n0 {
                let mut col = vec![None; n0];
                for &r in &surv_rows[..k0] {
                    col[r] = Some(cw2[r * n0 + c]);
                }
                let (out, dt) = line.decode(&col);
                for r in erased_rows.clone() {
                    assert_eq!(out[r], cw2[r * n0 + c], "2D-RS repair mismatch");
                }
                tot += ms(dt);
                mx = mx.max(ms(dt));
            }
            one.push(tot);
            per.push(mx);
        }
        println!("{k},{mu},2D-RS+KZG,repair,{},{},{n0},{:.3},{:.3},{reps}", lost_rows * n0, n0 * k0, med(one), med(per));

        // 2D-RS, favourable placement: the same number of lost symbols spread over
        // block.len()/(n0-k0) rows, each losing its last n0-k0 symbols; each such row
        // is repaired from its own first k0 symbols.
        let per_row = n0 - k0;
        let rows = block.len().div_ceil(per_row);
        let (mut one, mut per) = (vec![], vec![]);
        for _ in 0..=reps {
            let (mut tot, mut mx) = (0.0f64, 0.0f64);
            for r in 0..rows {
                let mut row = vec![None; n0];
                for c in 0..k0 {
                    row[c] = Some(cw2[r * n0 + c]);
                }
                let (out, dt) = line.decode(&row);
                for c in k0..n0 {
                    assert_eq!(out[c], cw2[r * n0 + c], "2D-RS row repair mismatch");
                }
                tot += ms(dt);
                mx = mx.max(ms(dt));
            }
            one.push(tot);
            per.push(mx);
        }
        println!("{k},{mu},2D-RS+KZG,repair_spread,{},{},{rows},{:.3},{:.3},{reps}", rows * per_row, rows * k0, med(one), med(per));

        // 1D-RS: lose the same positions; decode the whole codeword from k surviving symbols.
        let surv: Vec<usize> = (0..n).filter(|i| !block.contains(i)).take(k).collect();
        let mut t = vec![];
        for _ in 0..=reps {
            let mut recv = vec![None; n];
            for &i in &surv {
                recv[i] = Some(cw1[i]);
            }
            let (out, dt) = line1d.decode(&recv);
            for i in block.clone() {
                assert_eq!(out[i], cw1[i], "1D-RS repair mismatch");
            }
            t.push(ms(dt));
        }
        let m = med(t);
        println!("{k},{mu},1D-RS+KZG,repair,{},{k},1,{m:.3},{m:.3},{reps}", block.len());
    }

    // ---------------- reconstruction: random erasures ----------------
    {
        let erasure_count = reconstruction_erasures;
        let scenario = match (erasure_p, fixed_erasures) {
            (Some(_), _) => "reconstruct_2p",
            (_, Some(_)) => "reconstruct_fixed",
            _ => "reconstruct_2rho",
        };
        let mut all: Vec<usize> = (0..n).collect();
        all.shuffle(&mut rng);
        let erased = &all[..erasure_count];
        let mut rb: Vec<Option<F>> = cw.iter().map(|&x| Some(x)).collect();
        let mut rr: Vec<Option<F>> = cw2.iter().map(|&x| Some(x)).collect();
        for &p in erased {
            rb[p] = None;
            rr[p] = None;
        }
        let bcc_downloads = rb.iter().flatten().count();
        let rs2d_downloads = rr.iter().flatten().count();
        let (mut one, mut per) = (vec![], vec![]);
        let mut ld = 0;
        for _ in 0..=reps {
            let (out, t) = decode_distributed_timed(&bcc, &rb).expect("BCC decode");
            assert_eq!(out, cw, "BCC decode mismatch");
            one.push(ms(t.sequential));
            per.push(ms(t.critical_path));
            ld = t.local_decodes;
        }
        println!("{k},{mu},BCC+KZG,{scenario},{erasure_count},{bcc_downloads},{ld},{:.3},{:.3},{reps}", med(one), med(per));
        let (mut one, mut per) = (vec![], vec![]);
        let mut ld = 0;
        for _ in 0..=reps {
            let (out, tot, crit, d) = rs2d_decode(n0, &line, &rr);
            assert_eq!(out, cw2, "2D-RS decode mismatch");
            one.push(tot);
            per.push(crit);
            ld = d;
        }
        println!("{k},{mu},2D-RS+KZG,{scenario},{erasure_count},{rs2d_downloads},{ld},{:.3},{:.3},{reps}", med(one), med(per));

        // 1D-RS: one decode of the length-n code with the same erasure mask.
        let mut r1: Vec<Option<F>> = cw1.iter().map(|&x| Some(x)).collect();
        for &p in erased {
            r1[p] = None;
        }
        let rs1d_downloads = r1.iter().flatten().count();
        let mut t = vec![];
        for _ in 0..=reps {
            let (out, dt) = line1d.decode(&r1);
            assert_eq!(out, cw1, "1D-RS decode mismatch");
            t.push(ms(dt));
        }
        let m = med(t);
        println!("{k},{mu},1D-RS+KZG,{scenario},{erasure_count},{rs1d_downloads},1,{m:.3},{m:.3},{reps}");
    }
}
