//! Off-target search: every place a primer matches with few mismatches.

use primerdesign_core::{Base, PrimerError, Result};

use crate::snp::SnpSet;

/// Largest number of mismatches a search accepts.
pub const MAX_MISMATCHES: u8 = 2;

/// Orientation of a site.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Strand {
    /// The reference reads like the primer (which anneals to its complement).
    Plus,
    /// The reference reads like the primer's reverse complement.
    Minus,
}

/// One binding site.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OffTarget {
    /// Index of the reference sequence, in order of insertion.
    pub sequence: usize,
    /// Leftmost reference position of the site.
    pub position: usize,
    /// Orientation.
    pub strand: Strand,
    /// Mismatching positions, variant positions excluded.
    pub mismatches: u8,
}

/// Sites found, the intended one included.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Sites {
    /// In order of sequence, position and strand.
    pub sites: Vec<OffTarget>,
    /// Whether the search stopped at the limit with sites left.
    pub truncated: bool,
}

/// Anything that can tell where else a primer binds.
pub trait SpecificityChecker: Send + Sync {
    /// At most `limit` sites of `primer`.
    fn sites(&self, primer: &[Base], limit: usize) -> Result<Sites>;
}

/// Exhaustive scan of reference sequences held in memory, on both strands.
/// Time is proportional to reference length times primer length at worst: meant
/// for amplicons, plasmids and small genomes, not for a human genome. A
/// palindromic primer is reported on both strands at the same position, which
/// is one locus.
#[derive(Debug, Clone)]
pub struct ReferenceScan {
    references: Vec<(Vec<Base>, SnpSet)>,
    max_mismatches: u8,
    exact_3_prime: usize,
}

impl ReferenceScan {
    /// Sites with up to `max_mismatches` (0 to 2) mismatches, of which none
    /// among the last `exact_3_prime` bases of the primer.
    pub fn new(max_mismatches: u8, exact_3_prime: usize) -> Result<Self> {
        if max_mismatches > MAX_MISMATCHES {
            return Err(PrimerError::InvalidParameter {
                name: "max_mismatches",
                reason: format!("{max_mismatches} exceeds {MAX_MISMATCHES}"),
            });
        }
        Ok(Self {
            references: Vec::new(),
            max_mismatches,
            exact_3_prime,
        })
    }

    /// Adds a reference and its known variants, which match any base. An `N`
    /// of the reference that is not a listed variant counts as a mismatch.
    pub fn add(&mut self, sequence: Vec<Base>, variants: SnpSet) -> Result<()> {
        if !variants.is_empty() && variants.sequence_len() != sequence.len() {
            return Err(PrimerError::InvalidParameter {
                name: "variants",
                reason: format!(
                    "validated for {} nt, the reference has {}",
                    variants.sequence_len(),
                    sequence.len()
                ),
            });
        }
        self.references.push((sequence, variants));
        Ok(())
    }

    /// Mismatches of the site, or `None` if it does not qualify.
    fn compare(
        &self,
        primer: &[Base],
        window: &[Base],
        start: usize,
        variants: &SnpSet,
        strand: Strand,
    ) -> Option<u8> {
        let mut mismatches = 0;
        // From the primer's 3' end, where rejection is most likely to be early.
        for (from_end, &base) in primer.iter().rev().enumerate() {
            let (offset, wanted) = match strand {
                Strand::Plus => (window.len() - 1 - from_end, base),
                Strand::Minus => (from_end, base.complement()),
            };
            if window[offset] != wanted && !variants.contains(start + offset) {
                mismatches += 1;
                if from_end < self.exact_3_prime || mismatches > self.max_mismatches {
                    return None;
                }
            }
        }
        Some(mismatches)
    }
}

impl SpecificityChecker for ReferenceScan {
    fn sites(&self, primer: &[Base], limit: usize) -> Result<Sites> {
        // Shorter primers would match everywhere.
        let min = usize::from(self.max_mismatches) + 1;
        if primer.len() < min {
            return Err(PrimerError::SequenceTooShort {
                len: primer.len(),
                min,
            });
        }
        if let Some(position) = primer.iter().position(|&b| b == Base::N) {
            return Err(PrimerError::AmbiguousBase { position });
        }
        let mut out = Sites::default();
        for (sequence, (reference, variants)) in self.references.iter().enumerate() {
            for (position, window) in reference.windows(primer.len()).enumerate() {
                for strand in [Strand::Plus, Strand::Minus] {
                    let Some(mismatches) = self.compare(primer, window, position, variants, strand)
                    else {
                        continue;
                    };
                    if out.sites.len() == limit {
                        out.truncated = true;
                        return Ok(out);
                    }
                    out.sites.push(OffTarget {
                        sequence,
                        position,
                        strand,
                        mismatches,
                    });
                }
            }
        }
        Ok(out)
    }
}
