//! Correctness tests for the KZG opening modules.

#[cfg(test)]
mod tests {
    use super::super::*;
    use crate::pcs::ArcPcs;
    use ark_bls12_381::Fr;
    use ark_ff::UniformRand;
    use ark_poly::{DenseUVPolynomial, Polynomial};
    use ark_serialize::CanonicalSerialize;
    use ark_std::test_rng;

    #[test]
    fn fk20_coset_openings_verify_at_every_domain_point() {
        use crate::pcs::OpeningPoint;
        let mut rng = test_rng();
        // (max_degree, domain, coset): whole-domain, two cosets, BCC-like omega cosets.
        for (deg, n, coset) in [(7, 32, None), (7, 16, Some(8)), (15, 64, Some(8)), (63, 128, None)] {
            let pcs = match coset {
                None => KzgArcPcs::setup_fk20(deg, n, &mut test_rng()).unwrap(),
                Some(c) => KzgArcPcs::setup_fk20_cosets(deg, n, c, &mut test_rng()).unwrap(),
            };
            let poly = UniPoly::from_coefficients_vec((0..=deg).map(|_| Fr::rand(&mut rng)).collect());
            let (commitment, state) = pcs.commit(&poly.coeffs).unwrap();
            let domain = Radix2EvaluationDomain::<Fr>::new(n).unwrap();
            // a subset of points (every third index) and the full domain
            for stride in [3usize, 1] {
                let points: Vec<_> = (0..n)
                    .step_by(stride)
                    .map(|j| OpeningPoint::new(domain.element(j), j))
                    .collect();
                let proofs = pcs.precompute_openings(&state, &points).unwrap();
                for (pt, pf) in points.iter().zip(&proofs) {
                    let v = poly.evaluate(&pt.point());
                    pcs.verify(&commitment, pt.point(), v, pf).unwrap();
                }
            }
        }
    }

    #[test]
    fn scalar_batch_verification_rejects_each_corrupted_claim() {
        let pcs = KzgArcPcs::setup_fk20(7, 32, &mut test_rng()).unwrap();
        let polys: Vec<_> = (0..3)
            .map(|i| {
                UniPoly::from_coefficients_vec(
                    (0..8)
                        .map(|j| Fr::from((i * 19 + j * j + 1) as u64))
                        .collect(),
                )
            })
            .collect();
        let committed: Vec<_> = polys.iter().map(|p| pcs.inner.commit(p)).collect();
        // Repeated commitments, distinct points, and a shared point across
        // different commitments all occur in a single client batch.
        let owners = [0, 0, 1, 2];
        let points = [
            Fr::from(2u64),
            Fr::from(3u64),
            Fr::from(2u64),
            Fr::from(5u64),
        ];
        let proofs: Vec<_> = owners
            .iter()
            .zip(points)
            .map(|(&i, z)| pcs.inner.open(&polys[i], z, &committed[i].1))
            .collect();
        let entries: Vec<_> = owners
            .iter()
            .enumerate()
            .map(|(j, &i)| {
                (
                    &committed[i].0,
                    points[j],
                    polys[i].evaluate(&points[j]),
                    &proofs[j],
                )
            })
            .collect();
        assert!(pcs.verify_batch(&entries).is_ok());
        assert!(pcs.verify_batch(&[]).is_ok());
        for j in 0..entries.len() {
            assert!(pcs.verify_batch(&entries[j..j + 1]).is_ok());
            let mut bad = entries.clone();
            bad[j].2 += Fr::from(1u64);
            assert!(pcs.verify_batch(&bad).is_err(), "value {j}");
            let mut bad = entries.clone();
            bad[j].1 += Fr::from(1u64);
            assert!(pcs.verify_batch(&bad).is_err(), "point {j}");
            let mut bad = entries.clone();
            bad[j].0 = &committed[(owners[j] + 1) % 3].0;
            assert!(pcs.verify_batch(&bad).is_err(), "commitment {j}");
            let mut bad = entries.clone();
            bad[j].3 = &proofs[(j + 1) % proofs.len()];
            assert!(pcs.verify_batch(&bad).is_err(), "proof {j}");
        }
        let zero = Fr::zero();
        let proof = pcs.inner.open(&polys[0], zero, &committed[0].1);
        let value = polys[0].evaluate(&zero);
        assert!(
            pcs.verify_batch(&[(&committed[0].0, zero, value, &proof)])
                .is_ok()
        );
        assert!(
            pcs.verify_batch(&[(&committed[0].0, zero, value + Fr::from(1u64), &proof)])
                .is_err()
        );
    }

    #[test]
    fn all_opening_paths_verify_shared_data() {
        let rng = &mut test_rng();
        let scheme = KzgLocalCodeScheme::setup(63, 8, rng).unwrap();
        let poly = UniPoly::from_coefficients_vec((0..64).map(|_| Fr::rand(rng)).collect());
        let (commitment, randomness) = scheme.commit(&poly);

        let point = Fr::rand(rng);
        let proof = scheme.open(&poly, point, &randomness);
        assert!(scheme.verify(&commitment, point, poly.evaluate(&point), &proof));

        let coset = ark_poly::Radix2EvaluationDomain::<Fr>::new(64).unwrap();
        let representative = coset.element(3);
        let points: Vec<_> = (0..8)
            .map(|i| representative * coset.element(i * 8))
            .collect();
        let values: Vec<_> = points.iter().map(|z| poly.evaluate(z)).collect();
        let coset_proof = scheme.open_coset(&poly, representative);
        assert!(scheme.verify_coset(&commitment, representative, &values, &coset_proof));

        let multipoint_proof = scheme.open_multipoint(&poly, &commitment, &points);
        assert!(scheme.verify_multipoint(&commitment, &points, &values, &multipoint_proof));
    }

    #[test]
    fn scalar_proof_measurement_excludes_the_absent_hiding_value_tag() {
        let pcs = KzgArcPcs::setup_fk20(7, 32, &mut test_rng()).unwrap();
        let polynomial = UniPoly::from_coefficients_vec((1_u64..=8).map(Fr::from).collect());
        let (_, randomness) = pcs.inner.commit(&polynomial);
        let proof = pcs.inner.open(&polynomial, Fr::from(3_u64), &randomness);

        assert!(proof.random_v.is_none());
        assert_eq!(proof.w.compressed_size(), 48);
        assert_eq!(pcs.proof_bytes(&proof), 48);
        assert_eq!(proof.compressed_size(), 49);
    }
}
