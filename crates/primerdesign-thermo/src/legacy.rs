//! Empirical GC-content formula, kept only for the opt-in legacy model.

use primerdesign_core::{Base, Chemistry, PrimerError, Result};

use crate::salt::cosolvent_delta_tm_c;

/// Na+ equivalent in mM of von Ahsen et al. (2001):
/// `[Mon] + 120 * sqrt([Mg2+] - [dNTP])`, all in mM. The Mg2+ term is the free
/// Mg2+ of the chosen [`primerdesign_core::FreeMgModel`].
#[must_use]
pub fn von_ahsen_sodium_equivalent_mm(chemistry: &Chemistry) -> f64 {
    chemistry.na_mm + chemistry.k_mm + 120.0 * (chemistry.free_mg_molar() * 1e3).sqrt()
}

/// `81.5 + 16.6 log10[Na+] + 0.41 %GC - 600/N`, plus cosolvents.
pub fn gc_formula_tm_c(seq: &[Base], chemistry: &Chemistry) -> Result<f64> {
    chemistry.validate()?;
    if seq.len() < 2 {
        return Err(PrimerError::SequenceTooShort {
            len: seq.len(),
            min: 2,
        });
    }
    if let Some(position) = seq.iter().position(|&b| b == Base::N) {
        return Err(PrimerError::AmbiguousBase { position });
    }
    let gc = seq
        .iter()
        .filter(|b| matches!(b, Base::G | Base::C))
        .count();
    let n = seq.len() as f64;
    let sodium = von_ahsen_sodium_equivalent_mm(chemistry) * 1e-3;
    let tm = 81.5 + 16.6 * sodium.log10() + 41.0 * gc as f64 / n - 600.0 / n
        + cosolvent_delta_tm_c(chemistry);
    if tm.is_finite() {
        Ok(tm)
    } else {
        Err(PrimerError::NonFinite {
            what: "GC-formula Tm",
        })
    }
}
