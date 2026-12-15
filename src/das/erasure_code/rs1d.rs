//! One-dimensional Reed–Solomon erasure-code DAS adapter (PeerDAS-style
//! baseline). The whole block is one RS codeword: the `k` message symbols are
//! the evaluations of one polynomial of degree `< k` on the size-`k` domain, and
//! the codeword is its evaluation on the size-`n` domain. There is a single
//! local code, so the header carries one commitment.

use ark_ff::FftField;
use ark_poly::{
    DenseUVPolynomial, EvaluationDomain, Polynomial, Radix2EvaluationDomain,
    univariate::DensePolynomial,
};

use crate::das::core::CodeConfig;
use crate::das::core::{
    CodeError, EncodedBlock, ErasureCode, EvaluationClaim, LocalCode, LocalCodeId, LocalPosition,
    PolynomialBlock,
};
use crate::fft::rs::{fft_erasure_decode, find_offset_outside_domain};

#[derive(Clone)]
pub struct Rs1dCode<F: FftField> {
    n: usize,
    k: usize,
    domain_k: Radix2EvaluationDomain<F>,
    domain_n: Radix2EvaluationDomain<F>,
    offset: F,
}

impl<F: FftField> Rs1dCode<F> {
    pub fn new(n: usize, k: usize) -> Result<Self, CodeError> {
        if k == 0 || k >= n || !k.is_power_of_two() || !n.is_power_of_two() {
            return Err(CodeError::InvalidGeometry);
        }
        let domain_k = Radix2EvaluationDomain::new(k).ok_or(CodeError::InvalidGeometry)?;
        let domain_n = Radix2EvaluationDomain::new(n).ok_or(CodeError::InvalidGeometry)?;
        let offset = find_offset_outside_domain(&domain_n);
        Ok(Self {
            n,
            k,
            domain_k,
            domain_n,
            offset,
        })
    }
    pub fn eval_point(&self, idx: usize) -> F {
        self.domain_n.element(idx)
    }
    /// Distance between consecutive systematic positions in the codeword.
    fn step(&self) -> usize {
        self.n / self.k
    }
}

impl<F> ErasureCode for Rs1dCode<F>
where
    F: FftField + Send + Sync + 'static,
{
    type Field = F;
    fn profile(&self) -> CodeConfig {
        CodeConfig::Rs1d {
            n: self.n,
            k: self.k,
        }
    }
    fn message_len(&self) -> usize {
        self.k
    }
    fn codeword_len(&self) -> usize {
        self.n
    }
    fn local_code_count(&self) -> usize {
        1
    }
    fn local_dimension(&self) -> usize {
        self.k
    }
    fn local_code_len(&self) -> usize {
        self.n
    }

    fn polynomialize(&self, message: &[F]) -> Result<PolynomialBlock<F>, CodeError> {
        if message.len() != self.k {
            return Err(CodeError::WrongMessageLength);
        }
        PolynomialBlock::new(vec![self.domain_k.ifft(message)], 1, self.k)
    }

    fn encode_polynomials(
        &self,
        polynomials: &PolynomialBlock<F>,
    ) -> Result<EncodedBlock<F>, CodeError> {
        let coefficients = polynomials
            .local_polynomials()
            .first()
            .ok_or(CodeError::InvalidPolynomialShape)?
            .to_vec();
        let mut padded = coefficients.clone();
        padded.resize(self.n, F::zero());
        let symbols = self.domain_n.fft(&padded);
        let polynomial = DensePolynomial::from_coefficients_vec(coefficients.clone());
        let mut claims = Vec::with_capacity(self.n);
        for (index, &value) in symbols.iter().enumerate() {
            let point = self.eval_point(index);
            // Spot-check the FFT against direct evaluation on a few positions.
            if index % 1024 == 0 && polynomial.evaluate(&point) != value {
                return Err(CodeError::InconsistentLocalPolynomial);
            }
            claims.push(EvaluationClaim::new(
                index,
                LocalPosition::new(LocalCodeId::new(0), index),
                point,
                index,
                value,
            ));
        }
        EncodedBlock::new(
            symbols,
            vec![LocalCode::new(coefficients, claims)],
            1,
            self.n,
        )
    }

    fn canonical_position(&self, global_index: usize) -> Result<LocalPosition, CodeError> {
        if global_index >= self.n {
            return Err(CodeError::PositionOutOfRange);
        }
        Ok(LocalPosition::new(LocalCodeId::new(0), global_index))
    }

    fn canonical_claim(
        &self,
        global_index: usize,
        value: F,
    ) -> Result<EvaluationClaim<F>, CodeError> {
        let local = self.canonical_position(global_index)?;
        Ok(EvaluationClaim::new(
            global_index,
            local,
            self.eval_point(global_index),
            global_index,
            value,
        ))
    }

    /// MDS code: any `k` symbols determine the codeword.
    fn reception_threshold(&self) -> usize {
        self.k
    }
    fn decode(&self, received: &[Option<F>]) -> Result<Vec<F>, CodeError> {
        if received.len() != self.n {
            return Err(CodeError::InvalidEncodedShape);
        }
        let codeword = fft_erasure_decode(&self.domain_n, self.k, self.offset, received)
            .ok_or(CodeError::InvalidEncodedShape)?;
        Ok((0..self.k).map(|i| codeword[i * self.step()]).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_bls12_381::Fr;

    #[test]
    fn rs1d_is_systematic_and_decodes_from_k_symbols() {
        let code = Rs1dCode::<Fr>::new(64, 16).unwrap();
        let message: Vec<Fr> = (0..16).map(|i| Fr::from(i as u64 + 3)).collect();
        let encoded = code.encode(&message).unwrap();
        let symbols = encoded.symbols();
        for i in 0..16 {
            assert_eq!(symbols[i * 4], message[i]);
        }
        let mut received: Vec<Option<Fr>> = symbols.iter().copied().map(Some).collect();
        for r in received.iter_mut().take(48) {
            *r = None;
        }
        assert_eq!(code.decode(&received).unwrap(), message);
    }
}
