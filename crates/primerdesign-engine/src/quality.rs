//! Strict primer quality rules, judged as Primer-BLAST shows them: Tm in its
//! conditions, G/C at the 3' end and sequence complementarity.

use primerdesign_core::{Base, Chemistry, MonovalentSalt, PrimerError, Result};

/// Longest strand scored without allocating.
const STACK: usize = 64;

/// Rules a primer and a pair must meet on top of the other constraints, and
/// what they add to the penalty. With them a primer's Tm, and so the Tm limits,
/// ΔTm and the annealing temperature, are taken in `tm_chemistry`, and the
/// objective is the distance of that Tm from the optimum.
#[derive(Debug, Clone, PartialEq)]
pub struct Quality {
    /// Conditions at which Tm limits are judged.
    pub tm_chemistry: Chemistry,
    /// Most G/C among the last five bases.
    pub max_end_gc: usize,
    /// Largest self-complementarity, see [`complementarity`].
    pub max_self_any: usize,
    /// Largest 3' self-complementarity.
    pub max_self_end: usize,
    /// Largest complementarity between the primers of a pair.
    pub max_cross_any: usize,
    /// Largest 3' complementarity between the primers of a pair.
    pub max_cross_end: usize,
    /// Penalty per G/C above 2 among the last five bases.
    pub end_gc_weight: f64,
    /// Penalty per point of self-complementarity above 2.
    pub self_any_weight: f64,
    /// Penalty per point of 3' self-complementarity.
    pub self_end_weight: f64,
    /// Penalty per percentage point of distance from the optimal GC %; replaces
    /// `EngineSettings::gc_weight`.
    pub gc_weight: f64,
}

impl Default for Quality {
    fn default() -> Self {
        Self {
            // Primer-BLAST: 50 mM Na+, 1.5 mM Mg2+, 0.6 mM dNTP, 50 nM, with the
            // free Mg2+ turned into monovalent salt, 120·sqrt(Mg2+ - dNTP) mM
            // (von Ahsen et al. 2001), for the SantaLucia correction.
            tm_chemistry: Chemistry {
                na_mm: 50.0 + 120.0 * 0.9_f64.sqrt(),
                k_mm: 0.0,
                mg_mm: 0.0,
                dntp_mm: 0.0,
                dna_nm: 50.0,
                monovalent_salt: MonovalentSalt::SantaLucia,
                ..Chemistry::default()
            },
            max_end_gc: 3,
            max_self_any: 4,
            max_self_end: 2,
            max_cross_any: 5,
            max_cross_end: 2,
            end_gc_weight: 0.5,
            self_any_weight: 0.25,
            self_end_weight: 0.25,
            gc_weight: 0.1,
        }
    }
}

impl Quality {
    /// Looser complementarity limits, for templates where the default ones
    /// leave no pair.
    #[must_use]
    pub fn relaxed() -> Self {
        Self {
            max_self_any: 6,
            max_self_end: 3,
            max_cross_any: 6,
            max_cross_end: 3,
            ..Self::default()
        }
    }

    /// Weights must be usable and the conditions valid.
    pub fn validate(&self) -> Result<()> {
        let weights = [
            self.end_gc_weight,
            self.self_any_weight,
            self.self_end_weight,
            self.gc_weight,
        ];
        if weights.iter().any(|v| !(0.0..=1e6).contains(v)) {
            return Err(PrimerError::InvalidParameter {
                name: "quality weights",
                reason: "must be within 0..=1e6".into(),
            });
        }
        self.tm_chemistry.validate()
    }
}

/// Complementarity of two primers, as a score of +1 per base pair, -1 per
/// mismatch and -2 per unpaired base in a gap.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Complementarity {
    /// Best score of any stretch of the two (local alignment).
    pub any: usize,
    /// Best score of a stretch that holds the 3' end of the first.
    pub end: usize,
}

/// Scores `a` against `b`, both 5'→3'. An `N` pairs with nothing. `end` is not
/// symmetric: swap the strands for the 3' end of `b`.
#[must_use]
pub fn complementarity(a: &[Base], b: &[Base]) -> Complementarity {
    // One row of the two alignments, local and anchored: (local, anchored).
    let mut stack = [(0_i32, 0_i32); STACK];
    let mut heap;
    let row = if b.len() < STACK {
        &mut stack[..=b.len()]
    } else {
        heap = vec![(0, 0); b.len() + 1];
        &mut heap[..]
    };
    let mut any = 0;
    for &x in a {
        let (mut diagonal, mut left) = (row[0], row[0]);
        // `b` backwards and complemented is the strand that `a` aligns to.
        for (cell, &y) in row[1..].iter_mut().zip(b.iter().rev()) {
            let score = if x != Base::N && x == y.complement() {
                1
            } else {
                -1
            };
            let up = *cell;
            let local = (diagonal.0 + score).max(up.0 - 2).max(left.0 - 2).max(0);
            let anchored = (diagonal.1 + score).max(up.1 - 2).max(left.1 - 2);
            any = any.max(local);
            diagonal = up;
            left = (local, anchored);
            *cell = left;
        }
    }
    let end = row[1..].iter().map(|c| c.1).max().unwrap_or(0).max(0);
    Complementarity {
        any: any as usize,
        end: end as usize,
    }
}

#[cfg(test)]
mod tests {
    use primerdesign_core::DnaSequence;

    use super::*;

    fn bases(s: &str) -> Vec<Base> {
        DnaSequence::parse(s).unwrap().concrete().unwrap()
    }

    fn score(a: &str, b: &str) -> (usize, usize) {
        let found = complementarity(&bases(a), &bases(b));
        (found.any, found.end)
    }

    /// The whole matrix of one alignment, written out.
    fn reference(a: &[Base], b: &[Base], local: bool) -> i32 {
        let t: Vec<Base> = b.iter().rev().map(|x| x.complement()).collect();
        let mut h = vec![vec![0_i32; t.len() + 1]; a.len() + 1];
        for i in 1..=a.len() {
            for j in 1..=t.len() {
                let pair = if a[i - 1] == t[j - 1] { 1 } else { -1 };
                let best = (h[i - 1][j - 1] + pair)
                    .max(h[i - 1][j] - 2)
                    .max(h[i][j - 1] - 2);
                h[i][j] = if local { best.max(0) } else { best };
            }
        }
        let cells: Vec<i32> = if local {
            h.concat()
        } else {
            h[a.len()].clone()
        };
        cells.into_iter().max().unwrap_or(0).max(0)
    }

    #[test]
    fn palindrome_end_dimer_gap_and_nothing() {
        let palindrome = "GAGTACTCGACCTGTACCAG";
        assert_eq!(score(palindrome, palindrome).0, 8);
        // GCGC at the 3' end pairs with itself.
        assert_eq!(score("AAAAAAGCGC", "AAAAAAGCGC"), (4, 4));
        // The same away from the 3' end does not count there.
        assert_eq!(score("GCGCAAAAAA", "GCGCAAAAAA"), (4, 0));
        // The partner of the first strand with one base left out: 14 pairs and
        // a gap.
        assert_eq!(score("ACGGATCCATTGCAG", "CTGCAATGATCCGT"), (12, 12));
        assert_eq!(score("AAAA", "AAAA"), (0, 0));
        assert_eq!(score("ACGT", ""), (0, 0));
        assert_eq!(score("", "ACGT"), (0, 0));
    }

    #[test]
    fn matches_the_reference_on_random_primers() {
        let mut state = 1_u64;
        let mut next = |limit: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) % limit
        };
        for round in 0..2000 {
            // Some longer than the stack row.
            let most = if round % 100 == 0 { 255 } else { 30 };
            let mut primer = || -> Vec<Base> {
                (0..next(most + 1))
                    .map(|_| [Base::A, Base::C, Base::G, Base::T][next(4) as usize])
                    .collect()
            };
            let (a, b) = (primer(), primer());
            let found = complementarity(&a, &b);
            assert_eq!(found.any as i32, reference(&a, &b, true));
            assert_eq!(found.end as i32, reference(&a, &b, false));
            assert_eq!(found.any, complementarity(&b, &a).any);
        }
    }
}
