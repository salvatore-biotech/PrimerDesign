//! Screening oligos against a library of sequences that they must not prime,
//! such as repeats or vectors.

use primerdesign_core::{Base, PrimerError, Result};

/// Default largest accepted alignment score: 12 complementary pairs.
pub const DEFAULT_MAX_LIBRARY_SCORE: f64 = 12.0;

/// Library positions scored side by side: the compiler turns the lanes into
/// vector instructions, sixteen bytes at a time.
const LANES: usize = 32;
type Row = [u8; LANES];
/// Scores in quarters of a point, the default `DpalScores` weights.
const MATCH: u8 = 4;
const MISMATCH: u8 = 4;
const UNKNOWN: u8 = 1;
const GAP: u8 = 8;
/// Longest oligo screened: a perfect match of it still fits a byte.
pub(crate) const MAX_OLIGO: usize = 63;
/// Stands between two sequences of a lane: no alignment crosses it.
const BREAK: u8 = 5;

/// What one column of the library adds to or takes from an alignment, per
/// oligo base (A, C, G, T, N), and which lanes it leaves alive.
#[derive(Debug, Clone)]
struct Column {
    gain: [Row; 5],
    cost: [Row; 5],
    keep: Row,
}

/// Sequences to stay away from, on either strand.
#[derive(Debug, Clone)]
pub struct MisprimingLibrary {
    /// Column `t` holds the `t`-th base of every lane. Each sequence and its
    /// reverse complement are laid end to end along some lane.
    columns: Vec<Column>,
    /// Quarters of a point.
    limit: u32,
}

impl MisprimingLibrary {
    /// An oligo is rejected when its best local alignment with a library
    /// sequence, gaps and mismatches included, scores above `max_score`
    /// (+1 per pair, -1 per mismatch, -2 per gap, -0.25 for an `N`).
    pub fn new(sequences: Vec<Vec<Base>>, max_score: f64) -> Result<Self> {
        if !(max_score.is_finite() && (0.0..=1e6).contains(&max_score)) {
            return Err(PrimerError::InvalidParameter {
                name: "max_library_score",
                reason: "must be within 0..=1e6".into(),
            });
        }
        let mut strands: Vec<Vec<Base>> = sequences
            .into_iter()
            .filter(|s| !s.is_empty())
            .flat_map(|s| {
                let reverse: Vec<Base> = s.iter().rev().map(|b| b.complement()).collect();
                [s, reverse]
            })
            .collect();
        // Longest first, each on the shortest lane: the lanes end up even.
        strands.sort_by_key(|s| std::cmp::Reverse(s.len()));
        let mut lanes: [Vec<u8>; LANES] = std::array::from_fn(|_| Vec::new());
        for strand in strands {
            if let Some(lane) = lanes.iter_mut().min_by_key(|l| l.len()) {
                lane.push(BREAK);
                lane.extend(strand.iter().map(|&b| b as u8));
            }
        }
        let width = lanes.iter().map(Vec::len).max().unwrap_or(0);
        let n = Base::N as u8;
        let columns = (0..width)
            .map(|t| {
                let bases: Row = std::array::from_fn(|k| lanes[k].get(t).copied().unwrap_or(BREAK));
                let gain = [Base::A, Base::C, Base::G, Base::T, Base::N].map(|b| {
                    let b = b as u8;
                    bases.map(|x| if x == b && b != n { MATCH } else { 0 })
                });
                let cost = [Base::A, Base::C, Base::G, Base::T, Base::N].map(|b| {
                    let b = b as u8;
                    bases.map(|x| match x {
                        _ if x == n || b == n => UNKNOWN,
                        _ if x == b => 0,
                        _ => MISMATCH,
                    })
                });
                let keep = bases.map(|x| if x == BREAK { 0 } else { u8::MAX });
                Column { gain, cost, keep }
            })
            .collect();
        Ok(Self {
            columns,
            // A score is a whole number of quarters.
            limit: (max_score * f64::from(MATCH)).floor() as u32,
        })
    }

    /// Whether `oligo` resembles something in the library too much.
    pub fn rejects(&self, oligo: &[Base]) -> Result<bool> {
        if oligo.len() > MAX_OLIGO {
            return Err(PrimerError::SequenceTooLong {
                len: oligo.len(),
                max: MAX_OLIGO,
            });
        }
        // Not even a perfect match reaches past such a limit.
        let Ok(limit) = u8::try_from(self.limit) else {
            return Ok(false);
        };
        let mut rows = [0_usize; MAX_OLIGO];
        for (row, &base) in rows.iter_mut().zip(oligo) {
            *row = match base {
                Base::A => 0,
                Base::C => 1,
                Base::G => 2,
                Base::T => 3,
                _ => 4,
            };
        }
        // Smith-Waterman, one library column at a time. `cells[j]` scores the
        // alignments that end with oligo base `j`.
        let mut cells = [[0_u8; LANES]; MAX_OLIGO];
        let cells = &mut cells[..oligo.len()];
        for block in self.columns.chunks(64) {
            let mut best: Row = [0; LANES];
            for column in block {
                let mut diagonal: Row = [0; LANES];
                let mut above: Row = [0; LANES];
                for (cell, &row) in cells.iter_mut().zip(&rows) {
                    let left = *cell;
                    advance(column, row, &diagonal, &left, &mut above);
                    *cell = above;
                    for k in 0..LANES {
                        best[k] = best[k].max(above[k]);
                    }
                    diagonal = left;
                }
            }
            if best.iter().any(|&b| b > limit) {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// One cell in every lane; `above` comes in as the previous oligo base of this
/// column and goes out as the new one.
#[inline]
fn advance(column: &Column, row: usize, diagonal: &Row, left: &Row, above: &mut Row) {
    let (gain, cost, keep) = (&column.gain[row], &column.cost[row], &column.keep);
    for k in 0..LANES {
        let pair = diagonal[k].saturating_add(gain[k]).saturating_sub(cost[k]);
        let gap = left[k].max(above[k]).saturating_sub(GAP);
        above[k] = pair.max(gap) & keep[k];
    }
}

#[cfg(test)]
mod tests {
    use primerdesign_dp::{DpalMode, DpalScores, DpalScratchpad};

    use super::*;

    /// The lanes give the same verdict as one alignment at a time.
    #[test]
    fn matches_the_plain_alignment() {
        let mut state = 3_u64;
        let mut next = |n: u64| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) % n
        };
        let alphabet = [Base::A, Base::C, Base::G, Base::T];
        let random = |len: usize, next: &mut dyn FnMut(u64) -> u64| -> Vec<Base> {
            (0..len)
                .map(|_| {
                    if next(40) == 0 {
                        Base::N
                    } else {
                        alphabet[next(4) as usize]
                    }
                })
                .collect()
        };
        let mut scratch = DpalScratchpad::new();
        let mut verdicts = [0, 0];
        for round in 0..300 {
            let library: Vec<Vec<Base>> = (0..1 + round % 40)
                .map(|_| {
                    let len = 1 + next(120) as usize;
                    random(len, &mut next)
                })
                .collect();
            let len = 15 + next(16) as usize;
            let oligo = random(len, &mut next);
            let max = 6.0 + (round % 9) as f64 + 0.25 * (round % 4) as f64;
            let expected = library.iter().any(|s| {
                let reverse: Vec<Base> = s.iter().rev().map(|b| b.complement()).collect();
                [s, &reverse].iter().any(|strand| {
                    // `score` pairs antiparallel complements: hand it the
                    // partner of the strand to compare identities.
                    let partner: Vec<Base> = strand.iter().rev().map(|b| b.complement()).collect();
                    let score = scratch
                        .score(DpalScores::default(), &oligo, &partner, DpalMode::Local)
                        .unwrap();
                    f64::from(score) > max * 100.0
                })
            });
            let got = MisprimingLibrary::new(library, max)
                .unwrap()
                .rejects(&oligo)
                .unwrap();
            assert_eq!(got, expected, "round {round}");
            verdicts[usize::from(got)] += 1;
        }
        assert!(verdicts.iter().all(|&v| v > 30), "{verdicts:?}");
    }
}
