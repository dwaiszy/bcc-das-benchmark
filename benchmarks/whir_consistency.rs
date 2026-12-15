//! Scalar-opening benchmark for BCC+WHIR-JB, plus the Construction 2 consistency check.
//!
//! Each sampled BCC position is verified by one WHIR proof
//! independently. This is used for the paper's Table 4.

use std::collections::BTreeSet;
use std::error::Error;
use std::time::Instant;

use ark_poly::DenseUVPolynomial;
use rayon::ThreadPoolBuilder;
use block_circulant_codes::benchmark_config::{
    configured_failure_probability, configured_light_client_count, configured_seed,
    minimum_sample_count_for_epsilon, MasterInput, MasterSampleSet,
};
use block_circulant_codes::das::bcc_whir::{parameters, whir_max_degree};
use block_circulant_codes::das::core::ErasureCode;
use block_circulant_codes::das::erasure_code::BccCode;
use block_circulant_codes::pcs::whir::{WhirBatchScheme, WhirCommitment, WhirField, WhirLocalCodeScheme, WhirProof};
use block_circulant_codes::BcParams;

fn env_usize(name: &str, default: usize) -> usize {
    std::env::var(name).ok().and_then(|x| x.parse().ok()).unwrap_or(default)
}

fn params_for(k: usize, n: usize) -> Result<BcParams, Box<dyn Error>> {
    let mu = env_usize("DAS_BENCH_MU", 32);
    if mu < 2 || mu % 2 != 0 || k % mu != 0 || n != 4 * k || k == 0 {
        return Err("mu must be 32 or 64 and divide k; geometry must satisfy n=4k".into());
    }
    let omega = k / mu;
    let rho = n / mu - omega;
    let params = BcParams { mu, omega, rho };
    let code = BccCode::<WhirField>::new(params)?;
    if code.message_len() != k || code.codeword_len() != n {
        return Err("derived BCC geometry does not match requested k,n".into());
    }
    Ok(params)
}

fn main() -> Result<(), Box<dyn Error>> {
    println!("skipped_point=(16,64)");
    println!("skipped_reason=\"invalid for the requested fixed mu values because k/mu is not an integer\"");

    let k = env_usize("DAS_BENCH_K", 64);
    let n = env_usize("DAS_BENCH_N", 4 * k);
    let params = params_for(k, n)?;
    let code = BccCode::<WhirField>::new(params)?;
    let mu = params.mu;
    let omega = params.omega;
    let rho = params.rho;
    let ell = configured_light_client_count();
    let epsilon = configured_failure_probability();
    let t = code.reception_threshold();
    let q = std::env::var("DAS_BENCH_Q").ok().and_then(|v| v.parse().ok()).unwrap_or_else(|| minimum_sample_count_for_epsilon(n, t, ell, epsilon));
    let input = MasterInput::generate(k, configured_seed("DAS_BENCH_INPUT_SEED"));
    let message = input.embed::<WhirField>();
    let pcs = WhirLocalCodeScheme::try_setup(whir_max_degree(params), &parameters())?;
    let pool = ThreadPoolBuilder::new().num_threads(1).build()?;

    let polynomials = code.polynomialize(&message)?;
    let encode_started = Instant::now();
    let encoded = pool.install(|| code.encode_polynomials(&polynomials))?;
    let encode_ms = encode_started.elapsed().as_secs_f64() * 1000.0;

    let commit_started = Instant::now();
    let committed = pool.install(|| {
        polynomials
            .local_polynomials()
            .iter()
            .map(|coefficients| {
                let polynomial = ark_poly::univariate::DensePolynomial::from_coefficients_vec(
                    coefficients.to_vec(),
                );
                pcs.commit(&polynomial)
            })
            .collect::<Vec<(WhirCommitment, block_circulant_codes::pcs::whir::WhirState)>>()
    });
    let commit_ms = commit_started.elapsed().as_secs_f64() * 1000.0;
    let commitments: Vec<_> = committed.iter().map(|x| &x.0).collect();
    let states: Vec<_> = committed.iter().map(|x| &x.1).collect();

    let sample_set = MasterSampleSet::generate_with_replacement(
        n, q, configured_seed("DAS_BENCH_SAMPLE_SEED"),
    );
    let indices = sample_set.indices();
    let d = indices
        .iter()
        .map(|&global| params.canonical_local_code(global))
        .collect::<BTreeSet<_>>()
        .len();

    let header_bytes = 32 + commitments.iter().map(|c| c.compressed_size()).sum::<usize>();
    println!("schema=bcc-whir-jb-scalar-opening-v1");
    println!("k={k}");
    println!("n={n}");
    println!("mu={mu}");
    println!("omega={omega}");
    println!("rho={rho}");
    println!("k0={}", params.k0());
    println!("n0={}", params.n0());
    println!("distance={}", 2 * rho + 1);
    println!("reconstruction_threshold={t}");
    println!("q_min={q}");
    println!("epsilon_das={epsilon:.12e}");
    println!("light_clients={ell}");
    println!("local_rate={}/{}", params.k0(), params.n0());
    println!("global_rate=1/4");
    println!("whir_local_domain_size={}", 1usize << whir_max_degree(params).next_power_of_two().ilog2());
    println!("number_of_commitments={mu}");
    println!("field=Goldilocks2");
    println!("field_domain_valid=true");
    println!("encode_ms={encode_ms:.6}");
    println!("commit_ms={commit_ms:.6}");
    println!("empirical_distinct_arcs={d}");
    println!("header_bytes={header_bytes}");
    println!("compression_level={}", WhirProof::compression_level());

    let opening_started = Instant::now();
    let mut proofs = Vec::with_capacity(q);
    for &global in indices {
        let arc = params.canonical_local_code(global);
        let claim = encoded.local_codes()[arc].claims()[global % params.period()];
        let point = claim.point();
        let value = claim.value();
        let (proof, _timing) = pcs.open_all_with_evaluations_checked_timed(
            states[arc], &[point], &[value],
        )?;
        proofs.push((arc, point, value, proof));
    }
    let opening_ms = opening_started.elapsed().as_secs_f64() * 1000.0;

    let verify_started = Instant::now();
    for (arc, point, value, proof) in &proofs {
        pcs.verify_all_checked(commitments[*arc], &[*point], &[*value], proof)?;
    }
    let verify_ms = verify_started.elapsed().as_secs_f64() * 1000.0;

    let proof_bytes: usize = proofs.iter().map(|x| x.3.compressed_size()).sum();
    let uncompressed_proof_bytes: usize = proofs.iter().map(|x| x.3.uncompressed_size()).sum();
    let values_bytes = q * 16;
    let metadata_bytes = q * 8;
    let total_bytes = header_bytes + proof_bytes + values_bytes + metadata_bytes;
    println!(
        "scalar_opening q={} d={} proof_transcripts={} proof_bytes={} uncompressed_proof_bytes={} proof_bytes_per_claim={:.6} proof_bytes_per_touched_arc={:.6} total_lc_bytes={} opening_ms={:.6} verify_ms={:.6} verify_ms_per_claim={:.9} verify_ms_per_transcript={:.9} values_bytes={} metadata_bytes={} header_bytes={} total_network_bytes={}",
        q, d, proofs.len(), proof_bytes, uncompressed_proof_bytes,
        proof_bytes as f64 / q as f64, proof_bytes as f64 / d as f64,
        total_bytes, opening_ms, verify_ms, verify_ms / q as f64,
        verify_ms / proofs.len() as f64, values_bytes, metadata_bytes, header_bytes,
        total_bytes * ell,
    );


    // Optional: the proposer precomputes an opening proof for every encoded position, using the
    // commitment state built in this run (no proof or tree is reused from another run).
    if matches!(std::env::var("BCC_PRECOMPUTE_ALL_OPENINGS").as_deref(), Ok("1" | "true" | "yes")) {
        let full_started = Instant::now();
        let mut full_proof_bytes = 0usize;
        for global in 0..n {
            let arc = params.canonical_local_code(global);
            let claim = encoded.local_codes()[arc].claims()[global % params.period()];
            let (proof, _timing) = pcs.open_all_with_evaluations_checked_timed(
                states[arc], &[claim.point()], &[claim.value()],
            )?;
            full_proof_bytes += proof.compressed_size();
        }
        let full_ms = full_started.elapsed().as_secs_f64() * 1000.0;
        println!("full_opening positions={n} full_opening_ms={full_ms:.6} full_opening_proof_bytes={full_proof_bytes}");
    }

    // ---------------- Construction 2: quotient consistency check ----------------
    use ark_ff::{Field, UniformRand, Zero};
    use rand::SeedableRng;
    let reps = env_usize("CONS_REPS", 20);
    let k0 = params.k0();
    let polys: Vec<ark_poly::univariate::DensePolynomial<WhirField>> = polynomials
        .local_polynomials()
        .iter()
        .map(|c| ark_poly::univariate::DensePolynomial::from_coefficients_vec(c.to_vec()))
        .collect();
    // c_{i+1} = h^omega: the shared data symbols of arcs i and i+1 are the last omega
    // symbols of arc i, on one coset of H_omega.
    let cs: Vec<WhirField> = (0..mu)
        .map(|i| encoded.local_codes()[i].claims()[omega + rho].point().pow([omega as u64]))
        .collect();
    let (mut t_quot, mut t_comq, mut t_hash, mut t_open, mut t_ver) = (vec![], vec![], vec![], vec![], vec![]);
    let mut sizes = (0usize, 0usize, 0usize);
    for _ in 0..reps {
        let t0 = Instant::now();
        let quots: Vec<_> = (0..mu).map(|i| {
            let d = &polys[i] - &polys[(i + 1) % mu];
            let mut c = d.coeffs.clone();
            c.resize(k0, WhirField::zero());
            let (lo, hi) = c.split_at(omega);
            assert!(lo.iter().zip(hi).all(|(l, h)| *l + cs[i] * h == WhirField::zero()), "nonzero remainder");
            ark_poly::univariate::DensePolynomial::from_coefficients_slice(hi)
        }).collect();
        let quot_ms = t0.elapsed().as_secs_f64() * 1e3;

        let t0 = Instant::now();
        let qcom: Vec<_> = pool.install(|| quots.iter().map(|g| pcs.commit(g)).collect());
        let comq_ms = t0.elapsed().as_secs_f64() * 1e3;

        let derive_r = |qs: &[&WhirCommitment]| {
            let mut h = blake3::Hasher::new();
            for c in commitments.iter().copied().chain(qs.iter().copied()) {
                h.update(&c.transcript_bytes());
            }
            let mut rng = rand::rngs::StdRng::from_seed(*h.finalize().as_bytes());
            WhirField::rand(&mut rng)
        };
        let qrefs: Vec<&WhirCommitment> = qcom.iter().map(|x| &x.0).collect();
        let t0 = Instant::now();
        let r = derive_r(&qrefs);
        let hash_ms = t0.elapsed().as_secs_f64() * 1e3;

        let t0 = Instant::now();
        let ys: Vec<WhirField> = polys.iter().map(|f| ark_poly::Polynomial::evaluate(f, &r)).collect();
        let zs: Vec<WhirField> = quots.iter().map(|g| ark_poly::Polynomial::evaluate(g, &r)).collect();
        let mut pf = Vec::with_capacity(mu);
        let mut pq = Vec::with_capacity(mu);
        for i in 0..mu {
            pf.push(pcs.open_all_with_evaluations_checked_timed(states[i], &[r], &[ys[i]])?.0);
            pq.push(pcs.open_all_with_evaluations_checked_timed(&qcom[i].1, &[r], &[zs[i]])?.0);
        }
        let open_ms = t0.elapsed().as_secs_f64() * 1e3;

        let t0 = Instant::now();
        let r2 = derive_r(&qrefs);
        assert_eq!(r2, r);
        for i in 0..mu {
            pcs.verify_all_checked(commitments[i], &[r], &[ys[i]], &pf[i])?;
            pcs.verify_all_checked(qrefs[i], &[r], &[zs[i]], &pq[i])?;
            let zr = r.pow([omega as u64]) - cs[i];
            assert_eq!(ys[i] - ys[(i + 1) % mu], zr * zs[i], "consistency identity");
        }
        let ver_ms = t0.elapsed().as_secs_f64() * 1e3;

        t_quot.push(quot_ms); t_comq.push(comq_ms); t_hash.push(hash_ms); t_open.push(open_ms); t_ver.push(ver_ms);
        sizes = (
            qrefs.iter().map(|c| c.compressed_size()).sum(),
            2 * mu * 16,
            pf.iter().chain(&pq).map(|p| p.compressed_size()).sum(),
        );
    }
    let med = |mut v: Vec<f64>| { v.sort_by(|a, b| a.partial_cmp(b).unwrap()); v[v.len() / 2] };
    let (qm, cm, hm, om, vm) = (med(t_quot), med(t_comq), med(t_hash), med(t_open), med(t_ver));
    println!(
        "consistency reps={reps} quotient_ms={qm:.6} commit_q_ms={cm:.6} hash_ms={hm:.6} open_at_r_ms={om:.6} prover_total_ms={:.6} verify_ms={vm:.6} com_q_bytes={} values_bytes={} proof_bytes={} extra_bytes={}",
        qm + cm + hm + om, sizes.0, sizes.1, sizes.2, sizes.0 + sizes.1 + sizes.2
    );

    // ---------- Same check, with the mu quotients committed in ONE batched WHIR commitment ----------
    // The quotients exist only for this check, so they can share one Merkle tree (WHIR batch_size = mu)
    // and be opened at r by a single WHIR proof. The arc polynomials f_i keep their own commitments
    // (needed for per-arc sampling and repair) and are still opened at r one by one.
    let bscheme = WhirBatchScheme::try_setup(whir_max_degree(params), &parameters(), mu)?;
    let (mut b_quot, mut b_comq, mut b_hash, mut b_open, mut b_ver) = (vec![], vec![], vec![], vec![], vec![]);
    let mut bsizes = (0usize, 0usize, 0usize, 0usize);
    for _ in 0..reps {
        let t0 = Instant::now();
        let quots: Vec<_> = (0..mu).map(|i| {
            let d = &polys[i] - &polys[(i + 1) % mu];
            let mut c = d.coeffs.clone();
            c.resize(k0, WhirField::zero());
            let (lo, hi) = c.split_at(omega);
            assert!(lo.iter().zip(hi).all(|(l, h)| *l + cs[i] * h == WhirField::zero()), "nonzero remainder");
            ark_poly::univariate::DensePolynomial::from_coefficients_slice(hi)
        }).collect();
        let quot_ms = t0.elapsed().as_secs_f64() * 1e3;

        let t0 = Instant::now();
        let (qcom, qstate) = pool.install(|| bscheme.commit(&quots))?;
        let comq_ms = t0.elapsed().as_secs_f64() * 1e3;

        let derive_r = |q: &WhirCommitment| {
            let mut h = blake3::Hasher::new();
            for c in commitments.iter().copied().chain(std::iter::once(q)) {
                h.update(&c.transcript_bytes());
            }
            let mut rng = rand::rngs::StdRng::from_seed(*h.finalize().as_bytes());
            WhirField::rand(&mut rng)
        };
        let t0 = Instant::now();
        let r = derive_r(&qcom);
        let hash_ms = t0.elapsed().as_secs_f64() * 1e3;

        let t0 = Instant::now();
        let ys: Vec<WhirField> = polys.iter().map(|f| ark_poly::Polynomial::evaluate(f, &r)).collect();
        let zs: Vec<WhirField> = quots.iter().map(|g| ark_poly::Polynomial::evaluate(g, &r)).collect();
        let mut pf = Vec::with_capacity(mu);
        for i in 0..mu {
            pf.push(pcs.open_all_with_evaluations_checked_timed(states[i], &[r], &[ys[i]])?.0);
        }
        let pq = bscheme.open_at(&qstate, r, &zs)?;
        let open_ms = t0.elapsed().as_secs_f64() * 1e3;

        let t0 = Instant::now();
        assert_eq!(derive_r(&qcom), r);
        for i in 0..mu {
            pcs.verify_all_checked(commitments[i], &[r], &[ys[i]], &pf[i])?;
        }
        bscheme.verify_at(&qcom, r, &zs, &pq)?;
        for i in 0..mu {
            let zr = r.pow([omega as u64]) - cs[i];
            assert_eq!(ys[i] - ys[(i + 1) % mu], zr * zs[i], "consistency identity");
        }
        let ver_ms = t0.elapsed().as_secs_f64() * 1e3;

        b_quot.push(quot_ms); b_comq.push(comq_ms); b_hash.push(hash_ms); b_open.push(open_ms); b_ver.push(ver_ms);
        bsizes = (
            qcom.compressed_size(),
            2 * mu * 16,
            pf.iter().map(|p| p.compressed_size()).sum(),
            pq.compressed_size(),
        );
    }
    let (qm, cm, hm, om, vm) = (med(b_quot), med(b_comq), med(b_hash), med(b_open), med(b_ver));
    println!(
        "consistency_batched reps={reps} quotient_ms={qm:.6} commit_q_ms={cm:.6} hash_ms={hm:.6} open_at_r_ms={om:.6} prover_total_ms={:.6} verify_ms={vm:.6} com_q_bytes={} values_bytes={} proof_f_bytes={} proof_q_bytes={} proof_bytes={} extra_bytes={}",
        qm + cm + hm + om, bsizes.0, bsizes.1, bsizes.2, bsizes.3, bsizes.2 + bsizes.3,
        bsizes.0 + bsizes.1 + bsizes.2 + bsizes.3
    );
    Ok(())
}
