//! Two-state thermodynamics of a perfectly matched duplex.

use primerdesign_core::{Base, Chemistry, DnaSequence, PrimerError, Result, TmModel};

use crate::legacy::gc_formula_tm_c;
use crate::param::{
    GAS_CONSTANT, HELIX_INITIATION, KELVIN_OFFSET, NnParam, SYMMETRY_CORRECTION, T37_KELVIN,
    TERMINAL_AT,
};
use crate::salt::{cosolvent_delta_tm_c, salted_entropy};
use crate::tables::WATSON_CRICK;

/// Strand concentrations (mol/L) of the association equilibrium.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Concentration {
    /// Self-complementary strand at total concentration `C_T`.
    SelfComplementary(f64),
    /// Two different strands, equimolar, total `C_T`.
    Equimolar(f64),
    /// Primer in excess (`excess`) over the other strand (`limiting`).
    Unequal {
        /// Concentration of the strand in excess.
        excess: f64,
        /// Concentration of the limiting strand.
        limiting: f64,
    },
}

impl Concentration {
    /// The `C` of `Tm = ΔH / (ΔS + R ln C)`.
    #[must_use]
    pub fn effective_molar(self) -> f64 {
        match self {
            Self::SelfComplementary(total) => total,
            Self::Equimolar(total) => total / 4.0,
            Self::Unequal { excess, limiting } => excess - limiting / 2.0,
        }
    }
}

/// Sum of nearest-neighbor, initiation, terminal A·T and symmetry terms at 1 M
/// Na+ for a concrete strand paired with its perfect complement.
pub fn nearest_neighbor(seq: &[Base]) -> Result<NnParam> {
    let (&first, &last) = match seq {
        [first, .., last] => (first, last),
        _ => {
            return Err(PrimerError::SequenceTooShort {
                len: seq.len(),
                min: 2,
            });
        }
    };
    if let Some(position) = seq.iter().position(|&b| b == Base::N) {
        return Err(PrimerError::AmbiguousBase { position });
    }
    let mut total = HELIX_INITIATION;
    for pair in seq.windows(2) {
        total = total + WATSON_CRICK[((pair[0] as usize) << 2) | pair[1] as usize];
    }
    for end in [first, last] {
        if matches!(end, Base::A | Base::T) {
            total = total + TERMINAL_AT;
        }
    }
    if is_self_complementary(seq) {
        total = total + SYMMETRY_CORRECTION;
    }
    Ok(total)
}

fn is_self_complementary(seq: &[Base]) -> bool {
    seq.iter()
        .zip(seq.iter().rev())
        .all(|(&a, &b)| a == b.complement())
}

/// Thermodynamics of one duplex in one reaction.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DuplexThermo {
    /// ΔH° in kcal/mol (salt independent).
    dh: f64,
    /// ΔS° at 1 M Na+.
    ds_1m: f64,
    /// Entropy shift due to the cations.
    ds_salt: f64,
    /// Entropy shift equivalent to the cosolvents.
    ds_cosolvent: f64,
    /// Strand concentrations.
    concentration: Concentration,
    tm_kelvin: f64,
}

impl DuplexThermo {
    /// Validates the chemistry, then evaluates `seq` against its complement.
    pub fn new(seq: &[Base], chemistry: &Chemistry) -> Result<Self> {
        chemistry.validate()?;
        let nn = nearest_neighbor(seq)?;
        let gc = seq
            .iter()
            .filter(|b| matches!(b, Base::G | Base::C))
            .count();
        let concentration = if is_self_complementary(seq) {
            Concentration::SelfComplementary(chemistry.dna_nm * 1e-9)
        } else if chemistry.template_nm > 0.0 {
            Concentration::Unequal {
                excess: chemistry.dna_nm * 1e-9,
                limiting: chemistry.template_nm * 1e-9,
            }
        } else {
            Concentration::Equimolar(chemistry.dna_nm * 1e-9)
        };
        let r_ln_c = GAS_CONSTANT * concentration.effective_molar().ln();
        let ds_salted = salted_entropy(
            nn.dh,
            nn.ds,
            gc as f64 / seq.len() as f64,
            seq.len(),
            chemistry.monovalent_molar(),
            chemistry.free_mg_molar(),
            chemistry.monovalent_salt,
        )?;
        let tm_salted = tm_kelvin(nn.dh, ds_salted + r_ln_c)?;
        let tm_final = tm_salted + cosolvent_delta_tm_c(chemistry);
        if tm_final <= 0.0 {
            return Err(PrimerError::NonFinite {
                what: "melting temperature with cosolvents",
            });
        }
        let ds_cosolvent = 1000.0 * nn.dh * (1.0 / tm_final - 1.0 / tm_salted);
        Ok(Self {
            dh: nn.dh,
            ds_1m: nn.ds,
            ds_salt: ds_salted - nn.ds,
            ds_cosolvent,
            concentration,
            tm_kelvin: tm_final,
        })
    }

    /// ΔH° in kcal/mol (salt independent).
    #[must_use]
    pub fn dh(&self) -> f64 {
        self.dh
    }

    /// ΔS° at 1 M Na+.
    #[must_use]
    pub fn ds_1m(&self) -> f64 {
        self.ds_1m
    }

    /// Entropy shift due to the cations.
    #[must_use]
    pub fn ds_salt(&self) -> f64 {
        self.ds_salt
    }

    /// Entropy shift equivalent to the cosolvents.
    #[must_use]
    pub fn ds_cosolvent(&self) -> f64 {
        self.ds_cosolvent
    }

    /// Strand concentrations of the equilibrium.
    #[must_use]
    pub fn concentration(&self) -> Concentration {
        self.concentration
    }

    /// ΔS° in the reaction.
    #[must_use]
    pub fn ds(&self) -> f64 {
        self.ds_1m + self.ds_salt + self.ds_cosolvent
    }

    /// Melting temperature in °C.
    #[must_use]
    pub fn tm_c(&self) -> f64 {
        self.tm_kelvin - KELVIN_OFFSET
    }

    /// ΔG°37 at 1 M Na+, independent of the reaction conditions.
    #[must_use]
    pub fn delta_g37_1m(&self) -> f64 {
        NnParam::new(self.dh, self.ds_1m).delta_g(T37_KELVIN)
    }

    /// ΔG° in the reaction at `temp_c`.
    pub fn delta_g_at(&self, temp_c: f64) -> Result<f64> {
        let temp_k = absolute(temp_c)?;
        finite(NnParam::new(self.dh, self.ds()).delta_g(temp_k), "ΔG°")
    }

    /// Fraction of the limiting strand that is in the duplex at `temp_c`.
    /// It is 0.5 at [`Self::tm_c`].
    pub fn fraction_bound(&self, temp_c: f64) -> Result<f64> {
        let temp_k = absolute(temp_c)?;
        // ln K, with R converted to kcal.
        let ln_k = -self.delta_g_at(temp_c)? / (GAS_CONSTANT / 1000.0 * temp_k);
        // u = 1/K; exp may saturate to 0 or infinity, both handled below.
        let u = (-ln_k).exp();
        if u.is_infinite() {
            return Ok(0.0);
        }
        let theta = match self.concentration {
            // theta/(1-theta)^2 = a with a = 2 K C_T (self) or K C_T/2.
            Concentration::SelfComplementary(total) => symmetric_fraction(u / (2.0 * total)),
            Concentration::Equimolar(total) => symmetric_fraction(2.0 * u / total),
            Concentration::Unequal { excess, limiting } => {
                let s = excess + limiting + u;
                2.0 * excess / (s + (s * s - 4.0 * excess * limiting).max(0.0).sqrt())
            }
        };
        finite(theta.clamp(0.0, 1.0), "fraction bound")
    }
}

/// Solves `theta / (1 - theta)^2 = 1 / v` without cancellation.
fn symmetric_fraction(v: f64) -> f64 {
    // Scaled form avoids overflow of v^2 for very large v.
    if v > 1e150 {
        1.0 / v
    } else {
        2.0 / (2.0 + v + (v * v + 4.0 * v).sqrt())
    }
}

fn tm_kelvin(dh: f64, denominator: f64) -> Result<f64> {
    let tm = dh * 1000.0 / denominator;
    if tm.is_finite() && tm > 0.0 {
        Ok(tm)
    } else {
        Err(PrimerError::NonFinite {
            what: "melting temperature",
        })
    }
}

fn absolute(temp_c: f64) -> Result<f64> {
    let k = temp_c + KELVIN_OFFSET;
    if k.is_finite() && k > 0.0 {
        Ok(k)
    } else {
        Err(PrimerError::InvalidParameter {
            name: "temp_c",
            reason: format!("{temp_c} °C is not a physical temperature"),
        })
    }
}

fn finite(value: f64, what: &'static str) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(PrimerError::NonFinite { what })
    }
}

/// Primer Tm in °C with the chosen model.
pub fn primer_tm_c(seq: &[Base], chemistry: &Chemistry, model: TmModel) -> Result<f64> {
    match model {
        TmModel::LegacyGcAbove { max_nn_len } if seq.len() > max_nn_len => {
            gc_formula_tm_c(seq, chemistry)
        }
        _ => Ok(DuplexThermo::new(seq, chemistry)?.tm_c()),
    }
}

/// Lowest and highest Tm over the concrete expansions of a degenerate primer.
/// Each expansion is evaluated at the full `dna_nm`.
pub fn tm_range_c(
    seq: &DnaSequence,
    chemistry: &Chemistry,
    max_expansions: usize,
) -> Result<(f64, f64)> {
    let mut range = (f64::INFINITY, f64::NEG_INFINITY);
    for concrete in seq.expansions(max_expansions)? {
        let tm = DuplexThermo::new(&concrete, chemistry)?.tm_c();
        range = (range.0.min(tm), range.1.max(tm));
    }
    Ok(range)
}
