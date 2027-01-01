//! Salt and cosolvent corrections.

use primerdesign_core::{Chemistry, MIN_ION_MOLAR, MonovalentSalt, PrimerError, Result};

/// Which Owczarzy equation was applied.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SaltRegime {
    /// Owczarzy 2004: no free Mg2+, or `R < 0.22`.
    Monovalent,
    /// Owczarzy 2008 with monovalent-dependent `a`, `d`, `g`: `0.22 <= R < 6`.
    Mixed,
    /// Owczarzy 2008 divalent: `R >= 6` or no monovalent cations.
    Divalent,
}

/// Correction to `1/Tm` (Kelvin^-1) relative to 1 M Na+.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SaltCorrection {
    /// Term added to `1/Tm(1 M Na+)`.
    pub inverse_kelvin: f64,
    /// Equation used.
    pub regime: SaltRegime,
}

/// Owczarzy et al. (2004, 2008) correction for a duplex of `n_bp` base pairs
/// with GC fraction `f_gc`; concentrations in mol/L.
pub fn owczarzy_correction(
    f_gc: f64,
    n_bp: usize,
    monovalent: f64,
    free_mg: f64,
) -> Result<SaltCorrection> {
    if n_bp < 2 {
        return Err(PrimerError::SequenceTooShort { len: n_bp, min: 2 });
    }
    let valid = |v: f64| v.is_finite() && v >= 0.0;
    if !valid(monovalent) || !valid(free_mg) || !(0.0..=1.0).contains(&f_gc) {
        return Err(PrimerError::InvalidParameter {
            name: "owczarzy_correction",
            reason: "concentrations must be finite and >= 0, f_gc within 0..=1".into(),
        });
    }
    if monovalent == 0.0 && free_mg == 0.0 {
        return Err(PrimerError::ZeroIonicStrength);
    }

    let ratio = if monovalent > 0.0 {
        free_mg.sqrt() / monovalent
    } else {
        f64::INFINITY
    };
    let regime = if free_mg == 0.0 || ratio < 0.22 {
        SaltRegime::Monovalent
    } else if ratio < 6.0 {
        SaltRegime::Mixed
    } else {
        SaltRegime::Divalent
    };

    let inverse_kelvin = if regime == SaltRegime::Monovalent {
        let ln_mon = monovalent.ln();
        (4.29 * f_gc - 3.95) * 1e-5 * ln_mon + 9.40e-6 * ln_mon * ln_mon
    } else {
        let mut a = 3.92e-5;
        let b = -9.11e-6;
        let c = 6.26e-5;
        let mut d = 1.42e-5;
        let e = -4.82e-4;
        let f = 5.25e-4;
        let mut g = 8.31e-5;
        if regime == SaltRegime::Mixed {
            let ln_mon = monovalent.ln();
            a *= 0.843 - 0.352 * monovalent.sqrt() * ln_mon;
            d *= 1.279 - 4.03e-3 * ln_mon - 8.03e-3 * ln_mon * ln_mon;
            g *= 0.486 - 0.258 * ln_mon + 5.25e-3 * ln_mon * ln_mon * ln_mon;
        }
        let ln_mg = free_mg.ln();
        // Floating-point division: an integer one would zero the length term.
        let per_length = 1.0 / (2.0 * (n_bp - 1) as f64);
        a + b * ln_mg + f_gc * (c + d * ln_mg) + per_length * (e + f * ln_mg + g * ln_mg * ln_mg)
    };
    if !inverse_kelvin.is_finite() {
        return Err(PrimerError::NonFinite {
            what: "salt correction",
        });
    }
    Ok(SaltCorrection {
        inverse_kelvin,
        regime,
    })
}

/// ΔS° that makes `ΔH / (ΔS + conc)` reproduce `1/Tm + correction`: the salt
/// (or cosolvent) effect expressed as a concentration-independent entropy.
#[must_use]
pub fn adjusted_entropy(dh: f64, ds: f64, inverse_kelvin_correction: f64) -> f64 {
    ds + 1000.0 * dh * inverse_kelvin_correction
}

/// ΔS° per nearest-neighbor stack and natural log of the sodium molarity,
/// SantaLucia & Hicks (2004), eq. 5.
pub const SALT_DS_PER_STACK: f64 = 0.368;

/// ΔS° of a duplex of `n_bp` pairs in the given cations (mol/L), from its
/// value at 1 M Na+. Without free Mg2+ the chosen monovalent correction
/// applies, otherwise Owczarzy's.
#[allow(clippy::too_many_arguments)] // the terms of two published equations
pub fn salted_entropy(
    dh: f64,
    ds: f64,
    f_gc: f64,
    n_bp: usize,
    monovalent: f64,
    free_mg: f64,
    model: MonovalentSalt,
) -> Result<f64> {
    if model == MonovalentSalt::SantaLucia && free_mg < MIN_ION_MOLAR {
        if n_bp < 2 {
            return Err(PrimerError::SequenceTooShort { len: n_bp, min: 2 });
        }
        if !(monovalent.is_finite() && monovalent >= MIN_ION_MOLAR) {
            return Err(PrimerError::ZeroIonicStrength);
        }
        return Ok(ds + SALT_DS_PER_STACK * (n_bp - 1) as f64 * monovalent.ln());
    }
    let salt = owczarzy_correction(f_gc, n_bp, monovalent, free_mg)?;
    Ok(adjusted_entropy(dh, ds, salt.inverse_kelvin))
}

/// Tm shift (°C, negative or zero) caused by DMSO and formamide.
#[must_use]
pub fn cosolvent_delta_tm_c(chemistry: &Chemistry) -> f64 {
    -(chemistry.dmso_pct * chemistry.dmso_factor
        + chemistry.formamide_pct * chemistry.formamide_factor)
}
