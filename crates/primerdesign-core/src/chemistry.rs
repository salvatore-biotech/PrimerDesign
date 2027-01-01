//! Reaction chemistry.

use crate::{PrimerError, Result};

/// Mg2+:dNTP association constant (M^-1) used by Owczarzy et al. (2008).
pub const OWCZARZY_MG_DNTP_KA: f64 = 3.0e4;

/// DMSO correction in °C per %, von Ahsen et al. (2001), PMID 11673362.
pub const DMSO_FACTOR_VON_AHSEN: f64 = 0.75;
/// DMSO correction in °C per %, Chester & Marshak (1993), PMID 8470801. It is
/// the value Primer3 uses by default.
pub const DMSO_FACTOR_CHESTER_MARSHAK: f64 = 0.6;
/// Below this (mol/L) a cation concentration cannot support a duplex: if both
/// monovalent and free Mg2+ are lower, the ionic strength counts as zero. It
/// also absorbs floating-point residues such as `0.1 + 0.2 - 0.3`.
pub const MIN_ION_MOLAR: f64 = 1e-6;
/// Largest accepted salt or dNTP concentration (mM).
pub const MAX_SALT_MM: f64 = 10_000.0;
/// Largest accepted strand concentration (nM), 1 mM.
pub const MAX_STRAND_NM: f64 = 1_000_000.0;

/// How free Mg2+ is derived from total Mg2+ and dNTPs.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum FreeMgModel {
    /// `max(0, [Mg2+] - [dNTP])`, total chelation (von Ahsen et al. 2001).
    #[default]
    Linear,
    /// Binding equilibrium with association constant `ka` in M^-1.
    Equilibrium {
        /// Association constant.
        ka: f64,
    },
}

/// Salt correction for reactions with no free Mg2+. With free Mg2+ the
/// Owczarzy equations always apply.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MonovalentSalt {
    /// Entropy correction of SantaLucia & Hicks (2004), eq. 5. It is closer to
    /// the monovalent-only measurements of Owczarzy et al. (2008) Table 4.
    #[default]
    SantaLucia,
    /// Owczarzy et al. (2004).
    Owczarzy,
}

/// Concentrations and additives of one reaction. Immutable input to every model.
#[derive(Debug, Clone, PartialEq)]
pub struct Chemistry {
    /// Na+ in mM.
    pub na_mm: f64,
    /// K+ in mM. Tris is not modelled: add half of its concentration here if
    /// it matters.
    pub k_mm: f64,
    /// Total Mg2+ in mM.
    pub mg_mm: f64,
    /// Total dNTPs in mM (sum of the four).
    pub dntp_mm: f64,
    /// Strand concentration in nM. With `template_nm == 0` this is the total
    /// strand concentration `C_T` of two equimolar strands (`K` uses `C_T/4`);
    /// otherwise it is the concentration of the primer, the strand in excess.
    /// The two models differ: `template_nm` going from 0 to a tiny value raises
    /// the term in the logarithm from `C_T/4` to `C`.
    pub dna_nm: f64,
    /// Concentration of the limiting strand in nM; 0 selects the equimolar model.
    pub template_nm: f64,
    /// DMSO, % v/v.
    pub dmso_pct: f64,
    /// Tm decrease in °C per % DMSO. Default [`DMSO_FACTOR_VON_AHSEN`]; set
    /// [`DMSO_FACTOR_CHESTER_MARSHAK`] to compare with Primer3 results.
    pub dmso_factor: f64,
    /// Formamide, % v/v.
    pub formamide_pct: f64,
    /// Tm decrease in °C per % formamide.
    pub formamide_factor: f64,
    /// Mg2+ chelation model.
    pub free_mg_model: FreeMgModel,
    /// Salt correction used when there is no free Mg2+.
    pub monovalent_salt: MonovalentSalt,
}

impl Default for Chemistry {
    fn default() -> Self {
        Self {
            na_mm: 0.0,
            k_mm: 50.0,
            mg_mm: 1.5,
            dntp_mm: 0.8,
            dna_nm: 250.0,
            template_nm: 0.0,
            dmso_pct: 0.0,
            dmso_factor: DMSO_FACTOR_VON_AHSEN,
            formamide_pct: 0.0,
            formamide_factor: 0.65,
            free_mg_model: FreeMgModel::Linear,
            monovalent_salt: MonovalentSalt::default(),
        }
    }
}

impl Chemistry {
    /// Starting values for qPCR, those of a generic master mix: 3 mM Mg2+.
    /// Adapt salts and dNTP to the master mix actually used.
    #[must_use]
    pub fn qpcr() -> Self {
        Self {
            na_mm: 0.0,
            k_mm: 50.0,
            mg_mm: 3.0,
            dntp_mm: 0.8,
            ..Self::default()
        }
    }

    /// Checks every field; must succeed before any thermodynamic computation.
    pub fn validate(&self) -> Result<()> {
        let fields = [
            ("na_mm", self.na_mm),
            ("k_mm", self.k_mm),
            ("mg_mm", self.mg_mm),
            ("dntp_mm", self.dntp_mm),
            ("dna_nm", self.dna_nm),
            ("template_nm", self.template_nm),
            ("dmso_pct", self.dmso_pct),
            ("dmso_factor", self.dmso_factor),
            ("formamide_pct", self.formamide_pct),
            ("formamide_factor", self.formamide_factor),
        ];
        for (name, value) in fields {
            if !value.is_finite() || value < 0.0 {
                return Err(invalid(
                    name,
                    format!("{value} is not a finite number >= 0"),
                ));
            }
        }
        for (name, value) in [
            ("dmso_pct", self.dmso_pct),
            ("formamide_pct", self.formamide_pct),
        ] {
            if value > 100.0 {
                return Err(invalid(name, format!("{value} exceeds 100 %")));
            }
        }
        for (name, value, max) in [
            ("na_mm", self.na_mm, MAX_SALT_MM),
            ("k_mm", self.k_mm, MAX_SALT_MM),
            ("mg_mm", self.mg_mm, MAX_SALT_MM),
            ("dntp_mm", self.dntp_mm, MAX_SALT_MM),
            ("dna_nm", self.dna_nm, MAX_STRAND_NM),
            ("dmso_factor", self.dmso_factor, 10.0),
            ("formamide_factor", self.formamide_factor, 10.0),
        ] {
            if value > max {
                return Err(invalid(name, format!("{value} exceeds {max}")));
            }
        }
        if self.dna_nm <= 0.0 {
            return Err(invalid("dna_nm", "must be > 0".into()));
        }
        if self.template_nm > self.dna_nm {
            return Err(invalid(
                "template_nm",
                "the limiting strand cannot exceed dna_nm".into(),
            ));
        }
        if matches!(self.free_mg_model, FreeMgModel::Equilibrium { ka } if !(ka > 0.0 && ka <= 1e12))
        {
            return Err(invalid("free_mg_model.ka", "need 0 < ka <= 1e12".into()));
        }
        if self.monovalent_molar() < MIN_ION_MOLAR && self.free_mg_molar() < MIN_ION_MOLAR {
            return Err(PrimerError::ZeroIonicStrength);
        }
        Ok(())
    }

    /// `[Na+] + [K+]` in mol/L.
    #[must_use]
    pub fn monovalent_molar(&self) -> f64 {
        (self.na_mm + self.k_mm) * 1e-3
    }

    /// Free Mg2+ in mol/L according to [`FreeMgModel`].
    #[must_use]
    pub fn free_mg_molar(&self) -> f64 {
        let mg = self.mg_mm * 1e-3;
        let dntp = self.dntp_mm * 1e-3;
        match self.free_mg_model {
            FreeMgModel::Linear => (mg - dntp).max(0.0),
            FreeMgModel::Equilibrium { ka } => {
                if mg <= 0.0 {
                    return 0.0;
                }
                // Positive root of ka x^2 + b x - mg = 0, in the form that
                // does not cancel when b > 0.
                let b = ka * (dntp - mg) + 1.0;
                let root = (b * b + 4.0 * ka * mg).sqrt();
                if b >= 0.0 {
                    2.0 * mg / (b + root)
                } else {
                    (root - b) / (2.0 * ka)
                }
            }
        }
    }
}

fn invalid(name: &'static str, reason: String) -> PrimerError {
    PrimerError::InvalidParameter { name, reason }
}
