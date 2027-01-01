//! Owned, validated DNA sequences.

use crate::{Base, IupacBase, PrimerError, Result};

/// Upper bound on `sequence length x number of expansions`.
pub const MAX_EXPANDED_BASES: usize = 10_000_000;

/// A validated 5'→3' DNA sequence in IUPAC alphabet.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct DnaSequence(Vec<IupacBase>);

impl DnaSequence {
    /// Parses ASCII IUPAC codes. Whitespace and any other byte are errors.
    pub fn parse(text: impl AsRef<[u8]>) -> Result<Self> {
        text.as_ref()
            .iter()
            .enumerate()
            .map(|(position, &byte)| {
                IupacBase::from_ascii(byte).ok_or(PrimerError::InvalidBase { position, byte })
            })
            .collect::<Result<Vec<_>>>()
            .map(Self)
    }

    /// Number of nucleotides.
    #[must_use]
    pub fn len(&self) -> usize {
        self.0.len()
    }

    /// Whether the sequence is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// The IUPAC codes.
    #[must_use]
    pub fn codes(&self) -> &[IupacBase] {
        &self.0
    }

    /// Concrete A/C/G/T bases, or `AmbiguousBase` at the first degenerate code.
    pub fn concrete(&self) -> Result<Vec<Base>> {
        self.0
            .iter()
            .enumerate()
            .map(|(position, code)| {
                code.concrete()
                    .ok_or(PrimerError::AmbiguousBase { position })
            })
            .collect()
    }

    /// Reverse complement.
    #[must_use]
    pub fn reverse_complement(&self) -> Self {
        Self(self.0.iter().rev().map(|b| b.complement()).collect())
    }

    /// Expected GC fraction in `[0, 1]`; a degenerate code counts by the share
    /// of G/C among its bases. Returns 0 for an empty sequence.
    #[must_use]
    pub fn gc_fraction(&self) -> f64 {
        if self.0.is_empty() {
            return 0.0;
        }
        let gc: f64 = self
            .0
            .iter()
            .map(|c| f64::from((c.bits() & 0b0110).count_ones()) / f64::from(c.bits().count_ones()))
            .sum();
        gc / self.0.len() as f64
    }

    /// Longest possible homopolymer run. Worst case: a degenerate code (`N`
    /// included) extends the run of every base it can stand for.
    #[must_use]
    pub fn max_poly_x(&self) -> usize {
        [Base::A, Base::C, Base::G, Base::T]
            .into_iter()
            .map(|base| {
                self.0
                    .split(|code| !code.matches(base))
                    .map(<[IupacBase]>::len)
                    .max()
                    .unwrap_or(0)
            })
            .max()
            .unwrap_or(0)
    }

    /// Lazily yields the concrete sequences covered, one buffer at a time, in
    /// A < C < G < T order with the last position varying fastest.
    ///
    /// Refuses more than `max` sequences, and more than
    /// [`MAX_EXPANDED_BASES`] nucleotides in total.
    pub fn expansions(&self, max: usize) -> Result<impl Iterator<Item = Vec<Base>> + use<>> {
        if self.0.is_empty() {
            return Err(PrimerError::SequenceTooShort { len: 0, min: 1 });
        }
        if self.len() > MAX_EXPANDED_BASES {
            return Err(PrimerError::SequenceTooLong {
                len: self.len(),
                max: MAX_EXPANDED_BASES,
            });
        }
        let limit = max.min(MAX_EXPANDED_BASES / self.len());
        let mut total: usize = 1;
        for code in &self.0 {
            total = total
                .checked_mul(code.bits().count_ones() as usize)
                .filter(|&t| t <= limit)
                .ok_or(PrimerError::TooManyExpansions { max: limit })?;
        }
        let codes = self.0.clone();
        Ok((0..total).map(move |mut index| {
            let mut out: Vec<Base> = codes
                .iter()
                .rev()
                .filter_map(|code| {
                    let radix = code.bits().count_ones() as usize;
                    let base = code.expand().nth(index % radix);
                    index /= radix;
                    base
                })
                .collect();
            out.reverse();
            out
        }))
    }
}

impl std::fmt::Display for DnaSequence {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0
            .iter()
            .try_for_each(|c| write!(f, "{}", char::from(c.to_ascii())))
    }
}
