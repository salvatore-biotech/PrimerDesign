//! Melting curves of long duplexes: the Poland recursion, made linear in the
//! length by writing the loop factor as a sum of exponentials (the idea of
//! Fixman & Freire, 1977, Biopolymers 16:2693). Clean-room.
//!
//! Model: a base pair is closed or open. Two closed neighbors stack with the
//! SantaLucia & Hicks (2004) nearest-neighbor ΔG, salted with their eq. 5 at
//! the von Ahsen Na+ equivalent. Frayed ends cost nothing. An internal loop of
//! `m` open pairs weighs as their internal loop of 6 nt scaled by eq. 7,
//! `(2m/6)^-2.44`, independently of temperature. This parameterization has not
//! been fitted to measured melting curves; strand dissociation is represented
//! only by the single state with no pair closed.

use primerdesign_core::{Base, Chemistry, PrimerError, Result};

use crate::{
    GAS_CONSTANT, KELVIN_OFFSET, LoopKind, T37_KELVIN, cosolvent_delta_tm_c, loop_dg37,
    von_ahsen_sodium_equivalent_mm,
};

/// Longest duplex accepted.
pub const MAX_MELT_LEN: usize = 100_000;
/// Exponent of the Jacobson-Stockmayer extrapolation (eq. 7).
const EXPONENT: f64 = 2.44;
/// Quadrature of `m^-c = ∫ exp(cu - m e^u) du / Γ(c)`.
const FIRST_U: f64 = -26.0;
const LAST_U: f64 = 4.5;
const STEP_U: f64 = 0.3;

/// `(weight, decay per open pair)` whose sum is `m^-c` for `m >= 1`.
fn exponentials(exponent: f64) -> Vec<(f64, f64)> {
    let count = ((LAST_U - FIRST_U) / STEP_U) as usize + 1;
    let terms: Vec<(f64, f64)> = (0..count)
        .map(|i| {
            let u = FIRST_U + STEP_U * i as f64;
            (u, u.exp())
        })
        .collect();
    let gamma: f64 = terms.iter().map(|&(u, t)| (exponent * u - t).exp()).sum();
    terms
        .iter()
        .map(|&(u, t)| ((exponent * u).exp() / gamma, (-t).exp()))
        .collect()
}

/// A duplex prepared for melting.
#[derive(Debug, Clone)]
pub struct Melting {
    /// `(ΔH, ΔS)` of each stack, salted.
    stacks: Vec<(f64, f64)>,
    /// Loop weight terms, including the anchor.
    loops: Vec<(f64, f64)>,
    shift_c: f64,
}

impl Melting {
    /// Prepares the duplex of `sequence` and its complement.
    pub fn new(sequence: &[Base], chemistry: &Chemistry) -> Result<Self> {
        chemistry.validate()?;
        if sequence.len() < 2 {
            return Err(PrimerError::SequenceTooShort {
                len: sequence.len(),
                min: 2,
            });
        }
        if sequence.len() > MAX_MELT_LEN {
            return Err(PrimerError::SequenceTooLong {
                len: sequence.len(),
                max: MAX_MELT_LEN,
            });
        }
        if let Some(position) = sequence.iter().position(|&b| b == Base::N) {
            return Err(PrimerError::AmbiguousBase { position });
        }
        let salt = 0.368 * (von_ahsen_sodium_equivalent_mm(chemistry) * 1e-3).ln();
        // Stacks alone: no initiation or end terms.
        let stacks = sequence
            .windows(2)
            .map(|w| {
                let p = crate::tables::WATSON_CRICK[((w[0] as usize) << 2) | w[1] as usize];
                (p.dh, p.ds + salt)
            })
            .collect();
        let anchor = loop_dg37(LoopKind::Internal, 6).ok_or(PrimerError::NonFinite {
            what: "loop parameter",
        })?;
        // (2m/6)^-c = 3^c m^-c.
        let scale = (-anchor / (GAS_CONSTANT * T37_KELVIN / 1000.0)).exp() * 3f64.powf(EXPONENT);
        let loops = exponentials(EXPONENT)
            .into_iter()
            .map(|(w, d)| (w * scale, d))
            .collect();
        Ok(Self {
            stacks,
            loops,
            shift_c: cosolvent_delta_tm_c(chemistry),
        })
    }

    /// Natural logarithm of the weight of everything up to each pair, with
    /// that pair closed.
    fn prefix(&self, weights: impl Iterator<Item = f64>, len: usize) -> Vec<f64> {
        let mut out = Vec::with_capacity(len);
        // All running values share one scale, `exp(log_scale)`.
        let mut log_scale: f64 = 0.0;
        let mut pending = vec![0.0; self.loops.len()];
        let mut weights = weights;
        let (mut previous, mut before) = (0.0, 0.0);
        for i in 0..len {
            let mut value = (-log_scale).exp();
            if i > 0 {
                value += previous * weights.next().unwrap_or(0.0);
            }
            for (sum, &(weight, decay)) in pending.iter_mut().zip(&self.loops) {
                *sum = decay * (*sum + before);
                value += weight * *sum;
            }
            before = previous;
            previous = value;
            out.push(value.ln() + log_scale);
            if value > 1e100 {
                previous /= value;
                before /= value;
                pending.iter_mut().for_each(|s| *s /= value);
                log_scale += value.ln();
            }
        }
        out
    }

    /// Probability that each base pair is closed at `temp_c`.
    pub fn closed_probabilities(&self, temp_c: f64) -> Result<Vec<f64>> {
        let kelvin = temp_c - self.shift_c + KELVIN_OFFSET;
        if !(kelvin.is_finite() && kelvin > 200.0 && kelvin < 500.0) {
            return Err(PrimerError::InvalidParameter {
                name: "temperature",
                reason: format!("{temp_c} °C is outside the model"),
            });
        }
        let weight = |&(dh, ds): &(f64, f64)| {
            (-(dh - kelvin * ds / 1000.0) / (GAS_CONSTANT * kelvin / 1000.0)).exp()
        };
        let len = self.stacks.len() + 1;
        let forward = self.prefix(self.stacks.iter().map(weight), len);
        let mut backward = self.prefix(self.stacks.iter().rev().map(weight), len);
        backward.reverse();
        // Z = 1 (no pair closed) + Σ over the last closed pair.
        let top = forward.iter().copied().fold(0.0, f64::max);
        let log_z =
            top + ((-top).exp() + forward.iter().map(|f| (f - top).exp()).sum::<f64>()).ln();
        forward
            .iter()
            .zip(&backward)
            .map(|(f, b)| {
                let p = (f + b - log_z).exp();
                if p.is_finite() {
                    Ok(p.min(1.0))
                } else {
                    Err(PrimerError::NonFinite {
                        what: "melting curve",
                    })
                }
            })
            .collect()
    }

    /// Mean fraction of closed base pairs at `temp_c`.
    pub fn fraction_closed(&self, temp_c: f64) -> Result<f64> {
        let p = self.closed_probabilities(temp_c)?;
        Ok(p.iter().sum::<f64>() / p.len() as f64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exponentials_reproduce_the_power_law() {
        let terms = exponentials(EXPONENT);
        for m in [1u32, 2, 3, 10, 100, 1000, 100_000] {
            let got: f64 = terms.iter().map(|&(w, d)| w * d.powf(f64::from(m))).sum();
            let want = f64::from(m).powf(-EXPONENT);
            assert!((got / want - 1.0).abs() < 1e-6, "{m}: {got} {want}");
        }
    }

    // Every one of the 2^n states, with the exact power law.
    #[test]
    fn recursion_matches_enumeration() {
        let seq: Vec<Base> = "GCGATATTTACG"
            .bytes()
            .map(|b| Base::from_ascii(b).unwrap())
            .collect();
        let melting = Melting::new(&seq, &Chemistry::default()).unwrap();
        let n = seq.len();
        let anchor = loop_dg37(LoopKind::Internal, 6).unwrap();
        for temp in [20.0, 45.0, 60.0, 90.0] {
            let kelvin = temp + KELVIN_OFFSET;
            let (mut z, mut closed) = (0.0, vec![0.0; n]);
            for state in 0u32..1 << n {
                let mut weight = 1.0;
                let mut last: Option<usize> = None;
                for i in (0..n).filter(|i| (state >> i) & 1 == 1) {
                    if let Some(j) = last {
                        weight *= if i == j + 1 {
                            let (dh, ds) = melting.stacks[j];
                            (-(dh - kelvin * ds / 1000.0) / (GAS_CONSTANT * kelvin / 1000.0)).exp()
                        } else {
                            (-anchor / (GAS_CONSTANT * T37_KELVIN / 1000.0)).exp()
                                * ((i - j - 1) as f64 / 3.0).powf(-EXPONENT)
                        };
                    }
                    last = Some(i);
                }
                z += weight;
                for (i, c) in closed.iter_mut().enumerate() {
                    if (state >> i) & 1 == 1 {
                        *c += weight;
                    }
                }
            }
            let got = melting.closed_probabilities(temp).unwrap();
            for (g, c) in got.iter().zip(&closed) {
                assert!((g - c / z).abs() < 1e-6, "{temp}: {g} {}", c / z);
            }
        }
    }

    #[test]
    fn long_duplexes_stay_finite_and_melt() {
        let seq: Vec<Base> = (0..5000u32)
            .map(|i| [Base::G, Base::C, Base::A, Base::T][(i * 7 % 11 % 4) as usize])
            .collect();
        let melting = Melting::new(&seq, &Chemistry::default()).unwrap();
        assert!(melting.fraction_closed(20.0).unwrap() > 0.99);
        assert!(melting.fraction_closed(120.0).unwrap() < 0.05);
    }
}
