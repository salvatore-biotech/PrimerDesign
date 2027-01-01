//! Polymerase presets: annealing-temperature rule and buffer salts.

use crate::{Chemistry, PrimerError, Result};

/// Buffer concentrations imposed by a polymerase; `None` keeps the user value.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SaltOverride {
    /// Na+ in mM.
    pub na_mm: Option<f64>,
    /// K+ in mM.
    pub k_mm: Option<f64>,
    /// Mg2+ in mM.
    pub mg_mm: Option<f64>,
}

impl SaltOverride {
    /// Every given concentration must be within `0..=MAX_SALT_MM`.
    pub fn validate(&self) -> Result<()> {
        for value in [self.na_mm, self.k_mm, self.mg_mm].into_iter().flatten() {
            if !(0.0..=crate::MAX_SALT_MM).contains(&value) {
                return Err(PrimerError::InvalidParameter {
                    name: "polymerase.salt_override",
                    reason: format!("{value} mM is out of range"),
                });
            }
        }
        Ok(())
    }
}

/// Polymerase preset: an annealing-temperature rule and, for Q5 and Phusion,
/// the Mg2+ level.
///
/// **A preset does not reproduce the vendor's Tm calculator.** The Q5 and
/// Phusion buffers contain proprietary monovalent salts and additives that
/// shift Tm well beyond the effect of Mg2+, and they are not modelled here.
/// Expect Tm and Ta to differ from the NEB Tm Calculator, and check the vendor
/// tool before setting a thermocycler. Any user interface that offers these
/// presets must say the same.
///
/// Q5 and Phusion replace the user's Mg2+ value; Taq keeps it (1.5 mM unless
/// changed). All leave monovalent cations as given. Use `Custom` for anything
/// else.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum PolymeraseProfile {
    /// Taq: anneal 5 °C below the lower primer Tm; the user's Mg2+, whose
    /// default of 1.5 mM is NEB's.
    #[default]
    StandardTaq,
    /// Q5 approximation: anneal 3 °C above the lower primer Tm; 2.0 mM Mg2+
    /// (NEB E0555 manual). Not equivalent to the NEB calculator.
    NebQ5,
    /// Phusion approximation: lower Tm + 3 °C above 20 nt, else the lower Tm;
    /// 1.5 mM Mg2+. Not equivalent to the NEB calculator.
    Phusion,
    /// User-defined rule.
    Custom {
        /// Added to the lower primer Tm to obtain Ta.
        ta_offset_c: f64,
        /// Buffer override.
        salt_override: Option<SaltOverride>,
    },
}

impl PolymeraseProfile {
    /// Offset added to the lower primer Tm, given that primer's length.
    #[must_use]
    pub fn ta_offset_c(&self, primer_len: usize) -> f64 {
        match *self {
            Self::StandardTaq => -5.0,
            Self::NebQ5 => 3.0,
            Self::Phusion => {
                if primer_len > 20 {
                    3.0
                } else {
                    0.0
                }
            }
            Self::Custom { ta_offset_c, .. } => ta_offset_c,
        }
    }

    /// Recommended annealing temperature in °C.
    pub fn annealing_temperature_c(&self, lower_tm_c: f64, primer_len: usize) -> Result<f64> {
        let ta = lower_tm_c + self.ta_offset_c(primer_len);
        if ta.is_finite() {
            Ok(ta)
        } else {
            Err(PrimerError::NonFinite {
                what: "annealing temperature",
            })
        }
    }

    /// Buffer salts of this preset.
    #[must_use]
    pub fn salt_override(&self) -> SaltOverride {
        let mg = |v| SaltOverride {
            mg_mm: Some(v),
            ..SaltOverride::default()
        };
        match *self {
            Self::StandardTaq => SaltOverride::default(),
            Self::Phusion => mg(1.5),
            Self::NebQ5 => mg(2.0),
            Self::Custom { salt_override, .. } => salt_override.unwrap_or_default(),
        }
    }

    /// A copy of `chemistry` with this preset's buffer applied, validated.
    pub fn apply(&self, chemistry: &Chemistry) -> Result<Chemistry> {
        let o = self.salt_override();
        let out = Chemistry {
            na_mm: o.na_mm.unwrap_or(chemistry.na_mm),
            k_mm: o.k_mm.unwrap_or(chemistry.k_mm),
            mg_mm: o.mg_mm.unwrap_or(chemistry.mg_mm),
            ..chemistry.clone()
        };
        out.validate()?;
        Ok(out)
    }
}
