//! Thresholds and weights that are not part of the primer constraints.

use primerdesign_core::{PrimerError, Result};
use primerdesign_dp::DimerScoringMode;
use primerdesign_masker::SiteSearch;

use crate::quality::Quality;

/// What a primer's melting behaviour is scored on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Objective {
    /// Distance of ΔG° at the annealing temperature from that of an ideal
    /// primer of optimal length and Tm (kcal/mol).
    #[default]
    DeltaGAtTa,
    /// Distance of Tm from the optimum (°C), as older tools do.
    Tm,
}

/// Engine thresholds. The energy limits are this project's choices, not
/// published constants: tune them to the assay.
#[derive(Debug, Clone, PartialEq)]
pub struct EngineSettings {
    /// Scoring of a primer's annealing.
    pub objective: Objective,
    /// Conditions of the hairpin and dimer checks.
    pub dimer_mode: ScoringConditions,
    /// Hairpins with ΔG below this are rejected (kcal/mol).
    pub min_hairpin_dg: f64,
    /// Temperature at which primers and probes must have no hairpin.
    pub hairpin_limit: HairpinLimit,
    /// Dimers, self or cross, with ΔG below this are rejected.
    pub min_dimer_dg: f64,
    /// Dimers that hold a 3' end, with ΔG below this, are rejected.
    pub min_end_dimer_dg: f64,
    /// Duplex ΔG°37 of the last five bases below this is rejected (`None`
    /// disables the check).
    pub min_end_stability_dg: Option<f64>,
    /// Variants among this many bases at the 3' end reject a primer.
    pub snp_three_prime_bases: usize,
    /// Largest Tm difference within a pair in °C.
    pub max_tm_difference: f64,
    /// Penalty per nt of distance from the optimal length.
    pub length_weight: f64,
    /// Penalty per percentage point of distance from the optimal GC %.
    pub gc_weight: f64,
    /// Penalty per °C of Tm difference within a pair.
    pub tm_difference_weight: f64,
    /// Penalty per position of a product size range in the list: 0 makes all
    /// ranges equal.
    pub range_priority_penalty: f64,
    /// Number of pairs to return.
    pub num_return: usize,
    /// Best valid pairs among which the returned set is chosen. If they cannot
    /// supply `num_return`, further pairs compatible with them are added.
    pub pool_size: usize,
    /// 3' ends of two returned pairs must differ by at least this on each
    /// strand.
    pub min_three_prime_distance: usize,
    /// Memory budget of the duplex cache in bytes.
    pub cache_bytes: usize,
    /// Pairs ranked in the first round of the best-first search; it grows
    /// fourfold while too few of them are valid. The lazy search caps it at 256. It does not change the pairs
    /// returned; it may change `PairStats::unspecific_primers`.
    pub rank_batch: usize,
    /// Binding sites a primer may have in the specificity reference.
    pub max_binding_sites: usize,
    /// Which sites of the reference genome a primer is taken to bind.
    pub site_search: SiteSearch,
    /// Longest product of two such sites that counts as an unintended amplicon.
    pub max_off_target_size: usize,
    /// `false` (default): hairpins and self-dimers are computed only for the
    /// primers of pairs the search reaches, and the search stops as soon as
    /// the returned set is proven best. The pairs returned are the same, unless the
    /// selection runs out of its work budget; the rejection counts then cover only what was examined. `true` checks every
    /// candidate and every pair up to `pool_size`, for complete counts.
    pub exhaustive_statistics: bool,
    /// Strict quality rules on primers and pairs; `None` (default) applies
    /// none and scores as the other fields say.
    pub quality: Option<Quality>,
}

/// Conditions of the structure checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ScoringConditions {
    /// ΔG°37 in 1 M Na+ (PrimerROC).
    #[default]
    ConditionIndependent37C,
    /// The reaction's salts at the design annealing temperature.
    Reaction,
}

impl ScoringConditions {
    pub(crate) fn mode(self, ta_c: f64) -> DimerScoringMode {
        match self {
            Self::ConditionIndependent37C => DimerScoringMode::ConditionIndependent37C,
            Self::Reaction => DimerScoringMode::ReactionConditions { temp_c: ta_c },
        }
    }
}

/// A primer or probe is rejected if its hairpin is still formed (ΔG < 0 under
/// the reaction's salts) at this temperature.
///
/// The default is the annealing temperature because on 3348 working qPCR pairs
/// annealed at 60 °C (rice, Caldana 2007; Medicago, Kakar 2008) hairpins
/// melting between 47 and 55 °C cost at most about one point of efficiency,
/// not significant in either set, while a 47 °C limit rejected 31 % and 15 %
/// of the pairs. Other annealing temperatures were not tested.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum HairpinLimit {
    /// The design annealing temperature: optimal Tm plus the polymerase
    /// offset, 55 °C with the defaults.
    #[default]
    Annealing,
    /// A fixed temperature in °C; Primer3's default is 47 °C.
    Celsius(f64),
    /// No limit.
    Off,
}

/// Largest candidate pool of the exact selection.
pub(crate) const MAX_POOL: usize = 10_000;

impl Default for EngineSettings {
    fn default() -> Self {
        Self {
            objective: Objective::default(),
            dimer_mode: ScoringConditions::default(),
            min_hairpin_dg: -3.0,
            hairpin_limit: HairpinLimit::default(),
            min_dimer_dg: -9.0,
            min_end_dimer_dg: -6.0,
            min_end_stability_dg: None,
            snp_three_prime_bases: 5,
            max_tm_difference: 3.0,
            length_weight: 0.5,
            gc_weight: 0.05,
            tm_difference_weight: 0.5,
            range_priority_penalty: 0.0,
            num_return: 5,
            pool_size: 500,
            min_three_prime_distance: 3,
            cache_bytes: 64 << 20,
            rank_batch: 4096,
            max_binding_sites: 1,
            site_search: SiteSearch::default(),
            max_off_target_size: 4000,
            exhaustive_statistics: false,
            quality: None,
        }
    }
}

impl EngineSettings {
    /// Every number must be finite and every count usable.
    pub fn validate(&self) -> Result<()> {
        let invalid = |name, reason: &str| PrimerError::InvalidParameter {
            name,
            reason: reason.into(),
        };
        let energies = [
            self.min_hairpin_dg,
            self.min_dimer_dg,
            self.min_end_dimer_dg,
            self.min_end_stability_dg.unwrap_or(0.0),
            match self.hairpin_limit {
                HairpinLimit::Celsius(t) => t,
                HairpinLimit::Annealing | HairpinLimit::Off => 0.0,
            },
        ];
        if energies.iter().any(|v| !v.is_finite()) {
            return Err(invalid("energy thresholds", "must be finite"));
        }
        let weights = [
            self.max_tm_difference,
            self.length_weight,
            self.gc_weight,
            self.tm_difference_weight,
            self.range_priority_penalty,
        ];
        // Negative weights would break the bounds of the selection.
        if weights.iter().any(|v| !(0.0..=1e6).contains(v)) {
            return Err(invalid("weights", "must be within 0..=1e6"));
        }
        if self.num_return == 0 || self.num_return > self.pool_size || self.pool_size > MAX_POOL {
            return Err(invalid(
                "num_return",
                "need 1 <= num_return <= pool_size <= 10000",
            ));
        }
        if self.rank_batch == 0 || self.rank_batch > 1 << 20 {
            return Err(invalid("rank_batch", "need 1..=1048576"));
        }
        if let Some(quality) = &self.quality {
            quality.validate()?;
        }
        self.site_search.validate()?;
        if self.max_off_target_size == 0 || self.max_off_target_size > 100_000_000 {
            return Err(invalid("max_off_target_size", "need 1..=100000000"));
        }
        Ok(())
    }
}
