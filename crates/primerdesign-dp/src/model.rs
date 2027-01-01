//! Scoring conditions and the energy of every structural element.

use primerdesign_core::{Base, Chemistry, MonovalentSalt, PrimerError, Result};

use primerdesign_thermo::{
    Concentration, GAS_CONSTANT, KELVIN_OFFSET, LoopKind, MULTILOOP_A_DG37, MULTILOOP_B_DG37,
    MULTILOOP_C_DG37, NnParam, SALT_DS_PER_STACK, T37_KELVIN, TERMINAL_AT, cosolvent_delta_tm_c,
    dangling_end_3p, dangling_end_5p, internal_mismatch, loop_dg37, salted_entropy, tables,
    terminal_mismatch, von_ahsen_sodium_equivalent_mm,
};

use crate::thal::MAX_LOOP;

/// ΔG°37 per nucleotide of asymmetry of an internal loop (eq. 12).
const ASYMMETRY_DG37: f64 = 0.3;
/// ΔG°37 of an A·T pair closing a bulge (eq. 13).
const CLOSING_AT_DG37: f64 = 0.5;

/// Which conditions structures are scored in.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum DimerScoringMode {
    /// ΔG°37 in 1 M Na+, ignoring the reaction. Johnston et al. (2019,
    /// PrimerROC) found this the better discriminator of primer dimers.
    ConditionIndependent37C,
    /// The reaction's salts and cosolvents at `temp_c`, usually Ta.
    ReactionConditions {
        /// Temperature in °C.
        temp_c: f64,
    },
}

/// Thermodynamics of one predicted structure.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Structure {
    /// ΔH° in kcal/mol.
    pub dh: f64,
    /// ΔS° in cal/(mol·K), salts and cosolvents included in reaction mode.
    pub ds: f64,
    /// ΔG° in kcal/mol at `temp_c`.
    pub dg: f64,
    /// Temperature of `dg` in °C.
    pub temp_c: f64,
    /// Two-state melting temperature, when it is physically defined.
    pub tm_c: Option<f64>,
    /// Number of Watson-Crick pairs.
    pub base_pairs: usize,
}

/// Validated, immutable scoring conditions.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EnergyModel {
    temp_k: f64,
    reaction: bool,
    stack_salt: NnParam,
    monovalent: f64,
    free_mg: f64,
    monovalent_salt: MonovalentSalt,
    /// `C` of the two-state Tm for two different strands, and for one strand
    /// pairing with itself.
    hetero_molar: f64,
    homo_molar: f64,
    /// Tm shift of the cosolvents in °C (zero or negative).
    cosolvent_tm: f64,
    /// Length terms of internal loops and bulges, computed once.
    internal: [Option<NnParam>; MAX_LOOP + 1],
    bulge: [Option<NnParam>; MAX_LOOP + 1],
    /// Scores of the internal-loop length and asymmetry terms.
    pub(crate) internal_score: [f64; MAX_LOOP + 1],
    pub(crate) asymmetry_score: [f64; MAX_LOOP + 1],
    /// Scores of the parts of bulges and stacked pairs.
    bulge_score: [f64; MAX_LOOP + 1],
    closing_score: f64,
    stack_score: [f64; 16],
}

/// Purely entropic term with the given ΔG°37 (loop ΔH° is zero).
pub(crate) fn entropic(dg37: f64) -> NnParam {
    NnParam::new(0.0, -dg37 * 1000.0 / T37_KELVIN)
}

pub(crate) fn complementary(a: Base, b: Base) -> bool {
    a != Base::N && a.complement() == b
}

fn is_at(base: Base) -> bool {
    matches!(base, Base::A | Base::T)
}

fn gc_like(base: Base) -> bool {
    matches!(base, Base::G | Base::C)
}

/// Terms summed along a structure.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Tally {
    pub(crate) param: NnParam,
    pub(crate) pairs: usize,
    pub(crate) gc: usize,
    /// Nearest-neighbor terms that carry the eq. 5 salt correction.
    pub(crate) salted: usize,
}

impl Tally {
    pub(crate) fn add(&mut self, param: NnParam) {
        self.param = self.param + param;
    }

    pub(crate) fn pair(&mut self, base: Base) {
        self.pairs += 1;
        self.gc += usize::from(gc_like(base));
    }
}

impl EnergyModel {
    /// Validates the chemistry and temperature once, for any number of calls.
    pub fn new(chemistry: &Chemistry, mode: DimerScoringMode) -> Result<Self> {
        chemistry.validate()?;
        let strand_molar = chemistry.dna_nm * 1e-9;
        let hetero = if chemistry.template_nm > 0.0 {
            Concentration::Unequal {
                excess: strand_molar,
                limiting: chemistry.template_nm * 1e-9,
            }
        } else {
            Concentration::Equimolar(strand_molar)
        };
        let base = Self {
            temp_k: T37_KELVIN,
            reaction: false,
            stack_salt: NnParam::default(),
            monovalent: chemistry.monovalent_molar(),
            free_mg: chemistry.free_mg_molar(),
            monovalent_salt: chemistry.monovalent_salt,
            hetero_molar: hetero.effective_molar(),
            homo_molar: strand_molar,
            cosolvent_tm: 0.0,
            internal: std::array::from_fn(|n| loop_dg37(LoopKind::Internal, n).map(entropic)),
            bulge: std::array::from_fn(|n| loop_dg37(LoopKind::Bulge, n).map(entropic)),
            internal_score: [f64::INFINITY; MAX_LOOP + 1],
            asymmetry_score: [0.0; MAX_LOOP + 1],
            bulge_score: [f64::INFINITY; MAX_LOOP + 1],
            closing_score: 0.0,
            stack_score: [0.0; 16],
        };
        let model = match mode {
            DimerScoringMode::ConditionIndependent37C => base,
            DimerScoringMode::ReactionConditions { temp_c } => {
                let temp_k = temp_c + KELVIN_OFFSET;
                if !(temp_k.is_finite() && temp_k > 0.0) {
                    return Err(PrimerError::InvalidParameter {
                        name: "temp_c",
                        reason: format!("{temp_c} °C is not a physical temperature"),
                    });
                }
                let sodium = von_ahsen_sodium_equivalent_mm(chemistry) * 1e-3;
                Self {
                    temp_k,
                    reaction: true,
                    stack_salt: NnParam::new(0.0, SALT_DS_PER_STACK * sodium.ln()),
                    cosolvent_tm: cosolvent_delta_tm_c(chemistry),
                    ..base
                }
            }
        };
        Ok(model.with_scores())
    }

    fn with_scores(mut self) -> Self {
        for n in 0..=MAX_LOOP {
            if let Some(p) = self.internal[n] {
                self.internal_score[n] = self.score(p);
            }
            self.asymmetry_score[n] = self.score(entropic(ASYMMETRY_DG37 * n as f64));
            if let Some(p) = self.bulge[n] {
                self.bulge_score[n] = self.score(p);
            }
        }
        self.closing_score = self.score(entropic(CLOSING_AT_DG37));
        for (code, stack) in tables::WATSON_CRICK.iter().enumerate() {
            self.stack_score[code] = self.score(self.stack_salted(*stack));
        }
        self
    }

    /// ΔG of a term: what the recursions minimize and what is reported.
    ///
    /// A cosolvent that lowers Tm by `-δ` adds `ΔH·δ/T` to ΔG, the first-order
    /// entropy shift. It is additive over terms and bounded for weak duplexes.
    pub(crate) fn score(&self, p: NnParam) -> f64 {
        p.delta_g(self.temp_k) + p.dh * self.cosolvent_tm / self.temp_k
    }

    fn stack_salted(&self, p: NnParam) -> NnParam {
        p + self.stack_salt
    }

    /// Term of a helix end. `p` pairs with `q`; `x` is the unpaired neighbor
    /// 3' of `p` and `y` the one 5' of `q`. Both sides of a duplex, and both
    /// orientations of a fold, use this one function, which keeps strand swaps
    /// exactly equivalent.
    pub(crate) fn end_neighbors(
        &self,
        p: Base,
        x: Option<Base>,
        q: Base,
        y: Option<Base>,
    ) -> NnParam {
        match (x, y) {
            (Some(x), Some(y)) => {
                if complementary(x, y) {
                    NnParam::default()
                } else {
                    terminal_mismatch(p, x, q, y)
                        .map_or_else(NnParam::default, |m| self.stack_salted(m))
                }
            }
            (Some(x), None) => dangling_end_3p(p, x).unwrap_or_default(),
            (None, Some(y)) => dangling_end_5p(q, y).unwrap_or_default(),
            (None, None) => NnParam::default(),
        }
    }

    /// How many salt-corrected terms [`Self::end_neighbors`] put in: one for
    /// a tabulated terminal mismatch, none otherwise.
    pub(crate) fn salted_mismatches(p: Base, x: Option<Base>, q: Base, y: Option<Base>) -> usize {
        match (x, y) {
            (Some(x), Some(y)) if !complementary(x, y) => {
                usize::from(terminal_mismatch(p, x, q, y).is_some())
            }
            _ => 0,
        }
    }

    /// A·T penalty of a helix end.
    pub(crate) fn end_penalty(p: Base) -> NnParam {
        if is_at(p) {
            TERMINAL_AT
        } else {
            NnParam::default()
        }
    }

    /// Mismatch closing an internal loop, zero for complementary neighbors.
    pub(crate) fn loop_mismatch(&self, p: Base, x: Base, q: Base, y: Base) -> NnParam {
        self.end_neighbors(p, Some(x), q, Some(y))
    }

    /// Score of [`Self::between`], with table look-ups for the stacked pairs
    /// and bulges that dominate the inner loops.
    #[inline]
    pub(crate) fn between_score(
        &self,
        top: &[Base],
        bottom: &[Base],
        (i, j): (usize, usize),
        (k, l): (usize, usize),
    ) -> Option<f64> {
        let (n1, n2) = (k - i - 1, j - l - 1);
        if n1 != 0 && n2 != 0 {
            return self
                .between(top, bottom, (i, j), (k, l))
                .map(|(term, _)| self.score(term));
        }
        let n = n1 + n2;
        let stack = ((top[i] as usize) << 2) | top[k] as usize;
        if n == 0 {
            return Some(self.stack_score[stack]);
        }
        let mut total = *self.bulge_score.get(n)?;
        for closing in [top[i], top[k]] {
            if is_at(closing) {
                total += self.closing_score;
            }
        }
        if n == 1 {
            total += self.stack_score[stack];
        }
        (total < f64::INFINITY).then_some(total)
    }

    /// Length and asymmetry terms of a general internal loop.
    fn internal_length(&self, n1: usize, n2: usize) -> Option<NnParam> {
        let length = (*self.internal.get(n1 + n2)?)?;
        Some(length + entropic(ASYMMETRY_DG37 * n1.abs_diff(n2) as f64))
    }

    /// Everything between pair `(i, j)` and the next pair `(k, l)`, where `i`
    /// and `k` index `top` (5'→3'), `j` and `l` index `bottom` (5'→3'),
    /// `k > i` and `l < j`. Returns the term and the number of salt-corrected
    /// nearest-neighbor terms in it.
    pub(crate) fn between(
        &self,
        top: &[Base],
        bottom: &[Base],
        (i, j): (usize, usize),
        (k, l): (usize, usize),
    ) -> Option<(NnParam, usize)> {
        let (n1, n2) = (k - i - 1, j - l - 1);
        let wc_stack =
            || self.stack_salted(tables::WATSON_CRICK[((top[i] as usize) << 2) | top[k] as usize]);
        match (n1, n2) {
            (0, 0) => Some((wc_stack(), 1)),
            (0, n) | (n, 0) => {
                let mut total = (*self.bulge.get(n)?)?;
                for closing in [top[i], top[k]] {
                    if is_at(closing) {
                        total = total + entropic(CLOSING_AT_DG37);
                    }
                }
                if n == 1 {
                    Some((total + wc_stack(), 1))
                } else {
                    Some((total, 0))
                }
            }
            (1, 1) if !complementary(top[i + 1], bottom[j - 1]) => {
                let first = internal_mismatch(top[i], top[i + 1], bottom[j], bottom[j - 1])?;
                let second = internal_mismatch(top[i + 1], top[k], bottom[j - 1], bottom[l])?;
                Some((self.stack_salted(first) + self.stack_salted(second), 2))
            }
            // A complementary middle pair is two stacks, found elsewhere.
            (1, 1) => None,
            _ => {
                let general = self.internal_length(n1, n2)?
                    + self.loop_mismatch(top[i], top[i + 1], bottom[j], bottom[j - 1])
                    + self.loop_mismatch(bottom[l], bottom[l + 1], top[k], top[k - 1]);
                match self.tandem(top, bottom, (i, j), (n1, n2)) {
                    Some(tandem) if self.score(tandem) < self.score(general) => Some((tandem, 3)),
                    _ => {
                        let mismatches = Self::salted_mismatches(
                            top[i],
                            Some(top[i + 1]),
                            bottom[j],
                            Some(bottom[j - 1]),
                        ) + Self::salted_mismatches(
                            bottom[l],
                            Some(bottom[l + 1]),
                            top[k],
                            Some(top[k - 1]),
                        );
                        Some((general, mismatches))
                    }
                }
            }
        }
    }

    /// Measured tandem mismatches (G·T), as three nearest-neighbor stacks.
    pub(crate) fn tandem(
        &self,
        top: &[Base],
        bottom: &[Base],
        (i, j): (usize, usize),
        (n1, n2): (usize, usize),
    ) -> Option<NnParam> {
        if (n1, n2) != (2, 2)
            || complementary(top[i + 1], bottom[j - 1])
            || complementary(top[i + 2], bottom[j - 2])
        {
            return None;
        }
        let mut total = NnParam::default();
        for s in 0..3 {
            let stack =
                internal_mismatch(top[i + s], top[i + s + 1], bottom[j - s], bottom[j - s - 1])?;
            total = total + self.stack_salted(stack);
        }
        Some(total)
    }

    pub(crate) fn multiloop_closing() -> NnParam {
        entropic(MULTILOOP_A_DG37)
    }

    pub(crate) fn multiloop_unpaired() -> NnParam {
        entropic(MULTILOOP_B_DG37)
    }

    pub(crate) fn multiloop_helix() -> NnParam {
        entropic(MULTILOOP_C_DG37)
    }

    /// Assembles the result. ΔG (and the ΔS that goes with it) is the score the
    /// recursions minimized, so a more restrictive alignment never reports a
    /// lower ΔG. `tm_ds` is the entropy, salts included, used for Tm.
    fn finish(&self, tally: Tally, tm_ds: f64, ln_c: f64) -> Option<Structure> {
        let NnParam { dh, ds } = tally.param;
        let ds = ds - 1000.0 * dh * self.cosolvent_tm / (self.temp_k * self.temp_k);
        let dg = self.score(tally.param);
        let denominator = tm_ds + GAS_CONSTANT * ln_c;
        let tm_k = (dh < 0.0 && denominator < 0.0)
            .then(|| dh * 1000.0 / denominator + self.cosolvent_tm)
            .filter(|&t| t > 0.0);
        (dg.is_finite() && ds.is_finite()).then_some(Structure {
            dh,
            ds,
            dg,
            temp_c: self.temp_k - KELVIN_OFFSET,
            tm_c: tm_k.map(|t| t - KELVIN_OFFSET),
            base_pairs: tally.pairs,
        })
    }

    /// Final numbers of a two-strand structure. In reaction mode ΔG carries the
    /// per-stack salt of eq. 5, while Tm uses the duplex salt correction instead, so
    /// that the Tm of a perfect duplex agrees with `DuplexThermo`.
    pub(crate) fn finish_dimer(&self, tally: Tally, homodimer: bool) -> Option<Structure> {
        let mut tm_ds = tally.param.ds;
        if self.reaction {
            tm_ds -= self.stack_salt.ds * tally.salted as f64;
            tm_ds = salted_entropy(
                tally.param.dh,
                tm_ds,
                tally.gc as f64 / tally.pairs as f64,
                tally.pairs,
                self.monovalent,
                self.free_mg,
                self.monovalent_salt,
            )
            .ok()?;
        }
        let c = if homodimer {
            self.homo_molar
        } else {
            self.hetero_molar
        };
        self.finish(tally, tm_ds, c.ln())
    }

    /// Final numbers of an intramolecular structure.
    pub(crate) fn finish_fold(&self, tally: Tally) -> Option<Structure> {
        self.finish(tally, tally.param.ds, 0.0)
    }
}
