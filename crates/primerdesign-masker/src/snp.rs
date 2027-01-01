//! Known variant positions of a template.

use std::ops::Range;

use primerdesign_core::{PrimerError, Result};

use crate::mask::Mask;

/// Largest number of variant intervals accepted.
pub const MAX_SNP_INTERVALS: usize = 1_000_000;

/// Sorted, merged variant intervals (0-based, end exclusive).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SnpSet {
    intervals: Vec<Range<usize>>,
    len: usize,
}

impl SnpSet {
    /// Validates every interval against a sequence of `len` nt.
    pub fn new(intervals: &[Range<usize>], len: usize) -> Result<Self> {
        if intervals.len() > MAX_SNP_INTERVALS {
            return Err(PrimerError::TooManyIntervals {
                what: "SNP",
                count: intervals.len(),
                max: MAX_SNP_INTERVALS,
            });
        }
        if let Some(bad) = intervals.iter().find(|r| r.start >= r.end || r.end > len) {
            return Err(PrimerError::RangeOutOfBounds {
                what: "SNP",
                start: bad.start,
                end: bad.end,
                len,
            });
        }
        let mut sorted = intervals.to_vec();
        sorted.sort_unstable_by_key(|r| r.start);
        sorted.dedup_by(|next, kept| {
            let touching = next.start <= kept.end;
            if touching {
                kept.end = kept.end.max(next.end);
            }
            touching
        });
        Ok(Self {
            intervals: sorted,
            len,
        })
    }

    /// Length of the sequence the set was validated against; 0 for the
    /// default, empty set.
    #[must_use]
    pub fn sequence_len(&self) -> usize {
        self.len
    }

    /// Whether the set holds no variant.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.intervals.is_empty()
    }

    /// Whether `position` is variant.
    #[must_use]
    pub fn contains(&self, position: usize) -> bool {
        self.overlaps(position..position.saturating_add(1))
    }

    /// Whether any position of `range` is variant.
    #[must_use]
    pub fn overlaps(&self, range: Range<usize>) -> bool {
        let first = self.intervals.partition_point(|r| r.end <= range.start);
        self.intervals
            .get(first)
            .is_some_and(|r| r.start < range.end)
            && !range.is_empty()
    }

    /// Masks, on both strands, every primer 3' end that would put a variant
    /// among the last `three_prime_bases` of the primer (at least 1). A variant
    /// further 5' is not masked: check whole primers with [`Self::overlaps`].
    pub fn apply(&self, mask: &mut Mask, three_prime_bases: usize) {
        let reach = three_prime_bases.max(1) - 1;
        let mark = |strand: &mut [bool], start: usize, end: usize| {
            let end = end.min(strand.len());
            if let Some(positions) = strand.get_mut(start.min(end)..end) {
                positions.fill(true);
            }
        };
        for range in &self.intervals {
            // A forward primer ends at or after the variant, a reverse primer
            // (3' end leftmost) at or before it.
            mark(
                &mut mask.forward,
                range.start,
                range.end.saturating_add(reach),
            );
            mark(
                &mut mask.reverse,
                range.start.saturating_sub(reach),
                range.end,
            );
        }
    }
}
