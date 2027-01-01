//! Logistic model of PCR failure from primer 3'-end k-mer frequencies.

use primerdesign_core::{PrimerError, Result};

/// `P = logistic(intercept + b11·ln f11 + b16·ln f16)`, where `f11` and `f16`
/// are the genome-wide frequencies of the 11-mer and 16-mer ending at the
/// primer's 3' end (Kõressaar et al. 2018, Bioinformatics 34:1937).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FailureModel {
    /// Intercept of the linear predictor.
    pub intercept: f64,
    /// Weight of `ln f11`.
    pub weight_11: f64,
    /// Weight of `ln f16`.
    pub weight_16: f64,
    /// Positions whose failure probability exceeds this are masked.
    pub cutoff: f64,
}

impl Default for FailureModel {
    /// The published coefficients and default cutoff.
    fn default() -> Self {
        Self {
            intercept: -4.336,
            weight_11: 0.1772,
            weight_16: 0.239,
            cutoff: 0.1,
        }
    }
}

impl FailureModel {
    /// Rejects coefficients beyond ±1e6 or not finite, and a cutoff outside
    /// `[0, 1]`.
    pub fn validate(&self) -> Result<()> {
        let bounded = [self.intercept, self.weight_11, self.weight_16]
            .iter()
            .all(|x| x.abs() <= 1e6);
        if !bounded || !(0.0..=1.0).contains(&self.cutoff) {
            return Err(PrimerError::InvalidParameter {
                name: "failure model",
                reason: "coefficients must be within ±1e6 and the cutoff within 0..=1".into(),
            });
        }
        Ok(())
    }

    /// Failure probability. A frequency of 0 (k-mer not listed) counts as 1:
    /// the logarithm needs it, and lists usually omit unique k-mers.
    #[must_use]
    pub fn probability(&self, frequency_11: u32, frequency_16: u32) -> f64 {
        let ln = |f: u32| f64::from(f.max(1)).ln();
        let z =
            self.intercept + self.weight_11 * ln(frequency_11) + self.weight_16 * ln(frequency_16);
        1.0 / (1.0 + (-z).exp())
    }
}
