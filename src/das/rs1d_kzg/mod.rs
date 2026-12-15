//! 1D-RS+KZG setup (PeerDAS-style baseline with cells of one symbol).

use ark_bls12_381::Fr;

use crate::das::core::{
    ErasureCode, FieldConfig, PcsConfig, ProtocolConfig, SetupArtifacts, SetupError, setup_roles,
};
use crate::das::erasure_code::Rs1dCode;
use crate::pcs::kzg::{KzgArcPcs, KzgStrategy};

pub type Rs1dKzg = SetupArtifacts<Rs1dCode<Fr>, KzgArcPcs>;

/// Configure 1D-RS+KZG: one polynomial of degree `< k`, committed once and
/// opened at all `n` codeword positions with FK20.
pub fn setup(
    n: usize,
    k: usize,
    sample_count: usize,
    proposer_threads: usize,
) -> Result<Rs1dKzg, SetupError> {
    let code = Rs1dCode::new(n, k)?;
    let mut rng = ark_std::test_rng();
    let pcs = KzgArcPcs::setup_fk20(k - 1, n, &mut rng)?;
    let config = ProtocolConfig::new(
        code.profile(),
        FieldConfig::Bls12381Scalar,
        PcsConfig::Kzg {
            strategy: KzgStrategy::Fk20,
        },
        sample_count,
        [0x31; 32],
        proposer_threads,
    );
    setup_roles(code, pcs, config, proposer_threads)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::das::BlockId;

    #[test]
    fn rs1d_kzg_round_trip() {
        let artifacts = setup(64, 16, 3, 1).expect("1D-RS setup");
        let message = (0..16).map(|i| Fr::from((i + 1) as u64)).collect::<Vec<_>>();
        let prepared = artifacts
            .proposer
            .prepare(BlockId::new([0x1d; 32]), &message)
            .expect("1D-RS preparation");
        assert_eq!(prepared.header.local_commitments().len(), 1);
        let plan = artifacts
            .verifier
            .v1_from_indices(&prepared.header, &[1, 37, 63])
            .expect("plan");
        let responses = prepared.dispersal.respond(&plan).expect("respond");
        artifacts
            .verifier
            .v2(&prepared.header, &plan, &responses)
            .expect("1D-RS openings must verify");
    }
}
