//! Design constraints.

use std::ops::{Range, RangeInclusive};

use crate::{PolymeraseProfile, PrimerError, Result};

/// Minimum, optimum and maximum of a constrained quantity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Bounds<T> {
    /// Lowest accepted value.
    pub min: T,
    /// Preferred value.
    pub opt: T,
    /// Highest accepted value.
    pub max: T,
}

/// Melting-temperature model for primers.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TmModel {
    /// Nearest-neighbor at every length: continuous, the default.
    #[default]
    NearestNeighbor,
    /// Opt-in legacy behaviour: GC-content formula above `max_nn_len` nt. It is
    /// discontinuous at the switch and exists only to compare with old results.
    LegacyGcAbove {
        /// Longest sequence still evaluated with nearest neighbors.
        max_nn_len: usize,
    },
}

/// Constraints of a hydrolysis (qPCR) probe.
#[derive(Debug, Clone, PartialEq)]
pub struct ProbeConfig {
    /// Probe length in nt.
    pub len: Bounds<usize>,
    /// Probe Tm in °C, usually 8 to 10 above the primers'.
    pub tm_c: Bounds<f64>,
    /// Lowest accepted GC %.
    pub min_gc_percent: f64,
    /// Highest accepted GC %.
    pub max_gc_percent: f64,
    /// Longest accepted homopolymer run.
    pub max_poly_x: usize,
    /// Reject a G at the 5' end, which quenches the reporter.
    pub no_five_prime_g: bool,
    /// Take the strand with at least as many C as G.
    pub more_c_than_g: bool,
    /// Probe concentration in nM; `None` uses the primers'.
    pub dna_nm: Option<f64>,
}

impl Default for ProbeConfig {
    fn default() -> Self {
        Self {
            len: Bounds {
                min: 18,
                opt: 24,
                max: 30,
            },
            tm_c: Bounds {
                min: 65.0,
                opt: 69.0,
                max: 73.0,
            },
            min_gc_percent: 30.0,
            max_gc_percent: 80.0,
            max_poly_x: 4,
            no_five_prime_g: true,
            more_c_than_g: true,
            dna_nm: None,
        }
    }
}

impl ProbeConfig {
    fn validate(&self) -> Result<()> {
        let invalid = |reason: &str| PrimerError::InvalidParameter {
            name: "probe",
            reason: reason.into(),
        };
        let (len, tm) = (self.len, self.tm_c);
        if len.min < 2 || len.min > len.opt || len.opt > len.max || len.max > u8::MAX as usize {
            return Err(invalid("need 2 <= min <= opt <= max <= 255 nt"));
        }
        if ![tm.min, tm.opt, tm.max].iter().all(|v| v.is_finite())
            || tm.min > tm.opt
            || tm.opt > tm.max
        {
            return Err(invalid("need finite Tm min <= opt <= max"));
        }
        let (lo, hi) = (self.min_gc_percent, self.max_gc_percent);
        if !(lo.is_finite() && hi.is_finite() && 0.0 <= lo && lo <= hi && hi <= 100.0) {
            return Err(invalid("need 0 <= GC min <= max <= 100"));
        }
        if self.max_poly_x == 0 {
            return Err(invalid("max_poly_x must be >= 1"));
        }
        if self.dna_nm.is_some_and(|c| !(c.is_finite() && c > 0.0)) {
            return Err(invalid("concentration must be > 0"));
        }
        Ok(())
    }
}

/// Largest Tm difference within a qPCR pair in °C, the companion of
/// [`DesignConfig::qpcr`].
pub const QPCR_MAX_TM_DIFFERENCE: f64 = 1.0;

/// How a pair must tell cDNA from genomic DNA.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JunctionMode {
    /// At least one primer covers an exon junction.
    Span,
    /// A long intron lies between the primers.
    Intron,
}

/// What a pair must do with the exon junctions of the template. Ranges and
/// positions are 0-based; junction `j` lies between bases `j - 1` and `j`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct JunctionRule {
    /// What is asked.
    pub mode: JunctionMode,
    /// Bases a primer that spans needs on the 5' side of the junction.
    pub min_five_prime: usize,
    /// Bases it needs on the 3' side.
    pub min_three_prime: usize,
    /// Shortest intron that counts in [`JunctionMode::Intron`], in bp.
    pub min_intron: usize,
}

impl JunctionRule {
    /// `mode` with 7 bases on the 5' side, 4 on the 3' side and introns of at
    /// least 1000 bp.
    #[must_use]
    pub fn new(mode: JunctionMode) -> Self {
        Self {
            mode,
            min_five_prime: 7,
            min_three_prime: 4,
            min_intron: 1000,
        }
    }

    /// Whether a forward primer covering `range` spans junction `j`.
    #[must_use]
    pub fn spans_left(&self, range: &Range<usize>, j: usize) -> bool {
        j.saturating_sub(range.start) >= self.min_five_prime
            && range.end.saturating_sub(j) >= self.min_three_prime
    }

    /// Whether a reverse primer covering `range` spans junction `j`.
    #[must_use]
    pub fn spans_right(&self, range: &Range<usize>, j: usize) -> bool {
        range.end.saturating_sub(j) >= self.min_five_prime
            && j.saturating_sub(range.start) >= self.min_three_prime
    }
}

/// Constraints of a design run.
#[derive(Debug, Clone, PartialEq)]
pub struct DesignConfig {
    /// Primer length in nt.
    pub primer_len: Bounds<usize>,
    /// Primer Tm in °C.
    pub tm_c: Bounds<f64>,
    /// Lowest accepted GC %.
    pub min_gc_percent: f64,
    /// Highest accepted GC %.
    pub max_gc_percent: f64,
    /// Preferred GC %.
    pub opt_gc_percent: f64,
    /// G or C bases required at the 3' end; 0 disables the check.
    pub gc_clamp: usize,
    /// Longest accepted homopolymer run.
    pub max_poly_x: usize,
    /// Accepted amplicon sizes, in priority order.
    pub product_size_ranges: Vec<RangeInclusive<usize>>,
    /// Limit on every interval list of a target.
    pub max_intervals: usize,
    /// Polymerase preset.
    pub polymerase: PolymeraseProfile,
    /// Tm model.
    pub tm_model: TmModel,
    /// Ask for a probe in every amplicon; pairs without one are dropped.
    pub probe: Option<ProbeConfig>,
    /// What pairs must do with the exon junctions; `None` asks nothing.
    pub junction_rule: Option<JunctionRule>,
}

impl Default for DesignConfig {
    #[allow(clippy::single_range_in_vec_init)] // a list that holds one range
    fn default() -> Self {
        Self {
            primer_len: Bounds {
                min: 18,
                opt: 20,
                max: 25,
            },
            tm_c: Bounds {
                min: 57.0,
                opt: 60.0,
                max: 63.0,
            },
            min_gc_percent: 20.0,
            max_gc_percent: 80.0,
            opt_gc_percent: 50.0,
            gc_clamp: 1,
            max_poly_x: 4,
            product_size_ranges: vec![100..=300],
            max_intervals: 10_000,
            polymerase: PolymeraseProfile::default(),
            tm_model: TmModel::default(),
            probe: None,
            junction_rule: None,
        }
    }
}

impl DesignConfig {
    /// Starting values for qPCR with a generic master mix: short amplicons,
    /// narrow Tm and GC. Use them with [`Chemistry::qpcr`], and adapt its
    /// salts to the master mix. The command line adds the engine's quality
    /// rules, which judge this Tm in Primer-BLAST's conditions.
    #[must_use]
    #[allow(clippy::single_range_in_vec_init)] // a list that holds one range
    pub fn qpcr() -> Self {
        Self {
            tm_c: Bounds {
                min: 59.0,
                opt: 60.0,
                max: 61.0,
            },
            min_gc_percent: 40.0,
            max_gc_percent: 60.0,
            product_size_ranges: vec![70..=150],
            ..Self::default()
        }
    }

    /// Checks internal consistency.
    pub fn validate(&self) -> Result<()> {
        let invalid = |name, reason: &str| PrimerError::InvalidParameter {
            name,
            reason: reason.into(),
        };
        let len = self.primer_len;
        if len.min < 2 || len.min > len.opt || len.opt > len.max {
            return Err(invalid("primer_len", "need 2 <= min <= opt <= max"));
        }
        let tm = self.tm_c;
        if ![tm.min, tm.opt, tm.max].iter().all(|v| v.is_finite())
            || tm.min > tm.opt
            || tm.opt > tm.max
        {
            return Err(invalid("tm_c", "need finite min <= opt <= max"));
        }
        let (lo, hi) = (self.min_gc_percent, self.max_gc_percent);
        if !(lo.is_finite() && hi.is_finite() && 0.0 <= lo && lo <= hi && hi <= 100.0) {
            return Err(invalid("gc_percent", "need 0 <= min <= max <= 100"));
        }
        let opt = self.opt_gc_percent;
        if !(opt.is_finite() && lo <= opt && opt <= hi) {
            return Err(invalid("gc_percent", "need min <= opt <= max"));
        }
        if self.gc_clamp > len.min {
            return Err(invalid("gc_clamp", "must not exceed the shortest primer"));
        }
        if self.max_poly_x == 0 {
            return Err(invalid("max_poly_x", "must be >= 1"));
        }
        if self.max_intervals == 0 {
            return Err(invalid("max_intervals", "must be >= 1"));
        }
        if self.product_size_ranges.is_empty() {
            return Err(invalid("product_size_ranges", "at least one range"));
        }
        if self.product_size_ranges.len() > self.max_intervals {
            return Err(PrimerError::TooManyIntervals {
                what: "product size",
                count: self.product_size_ranges.len(),
                max: self.max_intervals,
            });
        }
        if self
            .product_size_ranges
            .iter()
            .any(|r| r.is_empty() || *r.start() < len.min)
        {
            return Err(invalid(
                "product_size_ranges",
                "ranges must be non-empty and at least one primer long",
            ));
        }
        if !self.polymerase.ta_offset_c(len.opt).is_finite() {
            return Err(invalid("polymerase.ta_offset_c", "must be finite"));
        }
        if let Some(probe) = &self.probe {
            probe.validate()?;
        }
        if let Some(rule) = self.junction_rule {
            let (five, three) = (rule.min_five_prime, rule.min_three_prime);
            if five == 0 || three == 0 || five.saturating_add(three) > len.max {
                return Err(invalid(
                    "junction_rule",
                    "need 5' and 3' minima >= 1 that fit in the longest primer",
                ));
            }
        }
        self.polymerase.salt_override().validate()
    }
}
