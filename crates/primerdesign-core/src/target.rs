//! Design template and its annotated intervals.

use std::ops::Range;

use crate::{DesignConfig, DnaSequence, JunctionMode, JunctionRule, PrimerError, Result};

/// Where two exons meet in a transcript.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Junction {
    /// The junction lies between bases `position - 1` and `position`.
    pub position: usize,
    /// Length of the intron removed there; `None` if unknown.
    pub intron_len: Option<usize>,
}

/// A template as supplied by the caller. Coordinates are 0-based, end-exclusive.
/// It is never modified: [`SeqTarget::normalize`] returns a new value.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SeqTarget {
    /// Identifier used in reports.
    pub id: String,
    /// Raw IUPAC sequence, any case.
    pub sequence: String,
    /// Region primers must fall in; `None` means the whole sequence.
    pub included_region: Option<Range<usize>>,
    /// Regions the amplicon must span.
    pub targets: Vec<Range<usize>>,
    /// Regions primers must not overlap.
    pub excluded: Vec<Range<usize>>,
    /// Intron positions.
    pub introns: Vec<Range<usize>>,
    /// Exon junctions, if the sequence is a transcript.
    pub junctions: Vec<Junction>,
}

/// A non-fatal inconsistency found while normalizing.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Warning {
    /// A target that does not lie inside the included region.
    TargetOutsideIncludedRegion {
        /// Index in `targets`.
        index: usize,
    },
    /// No accepted product size can hold all targets and two primers.
    TargetsExceedProductSize,
    /// The included region is shorter than every accepted product size.
    IncludedRegionShorterThanProducts,
}

/// A validated, normalized template.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NormalizedTarget {
    /// Identifier.
    pub id: String,
    /// Parsed sequence.
    pub sequence: DnaSequence,
    /// Effective included region.
    pub included: Range<usize>,
    /// Targets sorted by start.
    pub targets: Vec<Range<usize>>,
    /// Excluded regions, sorted and merged.
    pub excluded: Vec<Range<usize>>,
    /// Introns sorted by start.
    pub introns: Vec<Range<usize>>,
    /// Exon junctions sorted by position, without duplicates.
    pub junctions: Vec<Junction>,
    /// Non-fatal findings.
    pub warnings: Vec<Warning>,
}

impl SeqTarget {
    /// Validates the configuration and this template without changing either.
    pub fn validate(&self, config: &DesignConfig) -> Result<()> {
        config.validate()?;
        let lists = [
            ("target", &self.targets),
            ("excluded", &self.excluded),
            ("intron", &self.introns),
        ];
        // Counts first: nothing is allocated for an oversized list.
        for (what, list) in lists {
            if list.len() > config.max_intervals {
                return Err(PrimerError::TooManyIntervals {
                    what,
                    count: list.len(),
                    max: config.max_intervals,
                });
            }
        }
        if self.junctions.len() > config.max_intervals {
            return Err(PrimerError::TooManyIntervals {
                what: "junction",
                count: self.junctions.len(),
                max: config.max_intervals,
            });
        }
        let len = self.sequence.len();
        if len < config.primer_len.min {
            return Err(PrimerError::SequenceTooShort {
                len,
                min: config.primer_len.min,
            });
        }
        DnaSequence::parse(&self.sequence)?;
        let check = |what, r: &Range<usize>| {
            if r.start >= r.end || r.end > len {
                Err(PrimerError::RangeOutOfBounds {
                    what,
                    start: r.start,
                    end: r.end,
                    len,
                })
            } else {
                Ok(())
            }
        };
        if let Some(r) = &self.included_region {
            check("included", r)?;
        }
        for (what, list) in lists {
            list.iter().try_for_each(|r| check(what, r))?;
        }
        self.check_junctions(config.junction_rule)
    }

    fn check_junctions(&self, rule: Option<JunctionRule>) -> Result<()> {
        let invalid = |reason: String| PrimerError::InvalidParameter {
            name: "junctions",
            reason,
        };
        let len = self.sequence.len();
        let sorted = self.sorted_junctions();
        if let Some(j) = sorted.iter().find(|j| j.position == 0 || j.position >= len) {
            return Err(invalid(format!(
                "position {} is not inside a sequence of {len} nt",
                j.position
            )));
        }
        if let Some(pair) = sorted.windows(2).find(|p| p[0].position == p[1].position) {
            return Err(invalid(format!(
                "position {} is given with different introns",
                pair[0].position
            )));
        }
        let Some(rule) = rule else {
            return Ok(());
        };
        if sorted.is_empty() {
            return Err(invalid("no exon junctions given".into()));
        }
        let longest = sorted.iter().filter_map(|j| j.intron_len).max();
        if rule.mode == JunctionMode::Intron && longest.is_none_or(|l| l < rule.min_intron) {
            let found = longest.map_or_else(
                || "the intron lengths are unknown".to_owned(),
                |l| format!("the longest known intron has {l} bp"),
            );
            return Err(invalid(format!(
                "no intron of at least {} bp: {found}; let a primer span a junction instead",
                rule.min_intron
            )));
        }
        Ok(())
    }

    /// Sorted by position, exact duplicates removed.
    fn sorted_junctions(&self) -> Vec<Junction> {
        let mut junctions = self.junctions.clone();
        junctions.sort_by_key(|j| (j.position, j.intron_len));
        junctions.dedup();
        junctions
    }

    /// Step 0 is validation; only then are coordinates normalized.
    pub fn normalize(&self, config: &DesignConfig) -> Result<NormalizedTarget> {
        self.validate(config)?;
        let sequence = DnaSequence::parse(&self.sequence)?;
        let included = self.included_region.clone().unwrap_or(0..sequence.len());
        let mut warnings: Vec<Warning> = self
            .targets
            .iter()
            .enumerate()
            .filter(|(_, t)| t.start < included.start || t.end > included.end)
            .map(|(index, _)| Warning::TargetOutsideIncludedRegion { index })
            .collect();
        if config
            .product_size_ranges
            .iter()
            .all(|r| *r.start() > included.len())
        {
            warnings.push(Warning::IncludedRegionShorterThanProducts);
        }
        let first = self.targets.iter().map(|t| t.start).min();
        let last = self.targets.iter().map(|t| t.end).max();
        if let (Some(first), Some(last)) = (first, last) {
            let needed = last - first + 2 * config.primer_len.min;
            if config.product_size_ranges.iter().all(|r| *r.end() < needed) {
                warnings.push(Warning::TargetsExceedProductSize);
            }
        }
        let sorted = |list: &[Range<usize>]| {
            let mut v = list.to_vec();
            v.sort_by_key(|r| (r.start, r.end));
            v
        };
        let mut excluded: Vec<Range<usize>> = Vec::with_capacity(self.excluded.len());
        for r in sorted(&self.excluded) {
            match excluded.last_mut() {
                Some(last) if r.start <= last.end => last.end = last.end.max(r.end),
                _ => excluded.push(r),
            }
        }
        Ok(NormalizedTarget {
            id: self.id.clone(),
            sequence,
            included,
            targets: sorted(&self.targets),
            excluded,
            introns: sorted(&self.introns),
            junctions: self.sorted_junctions(),
            warnings,
        })
    }
}
