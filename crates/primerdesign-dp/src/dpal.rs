//! Classic complementarity alignment (Smith-Waterman on a strand against the
//! reversed complement of the other), for fast non-thermodynamic screens.

use primerdesign_core::{Base, PrimerError, Result};

use crate::model::complementary;

/// Largest traceback matrix.
const MAX_TRACEBACK_CELLS: usize = 4_000_000;

/// Scores in hundredths of a point, so that arithmetic is exact.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct DpalScores {
    /// Complementary pair.
    pub pair: i32,
    /// Non-complementary pair.
    pub mismatch: i32,
    /// Pair involving `N`.
    pub unknown: i32,
    /// Per gapped base.
    pub gap: i32,
}

impl Default for DpalScores {
    fn default() -> Self {
        Self {
            pair: 100,
            mismatch: -100,
            unknown: -25,
            gap: -200,
        }
    }
}

/// Which alignments are admissible.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DpalMode {
    /// Any local alignment.
    Local,
    /// Must end with the 3' base of the first strand in an aligned column.
    End3,
}

/// Reusable buffers of the classic alignment.
#[derive(Debug, Default)]
pub struct DpalScratchpad {
    row: Vec<i32>,
    matrix: Vec<i32>,
    pairs: Vec<(usize, usize)>,
}

fn check(a: &[Base], b: &[Base]) -> Result<()> {
    if a.is_empty() || b.is_empty() {
        return Err(PrimerError::SequenceTooShort { len: 0, min: 1 });
    }
    Ok(())
}

fn column(s: DpalScores, x: Base, y: Base) -> i32 {
    if x == Base::N || y == Base::N {
        s.unknown
    } else if complementary(x, y) {
        s.pair
    } else {
        s.mismatch
    }
}

impl DpalScratchpad {
    /// An empty scratchpad.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Best score (hundredths, never negative) of `a` against `b` antiparallel,
    /// both 5'→3', in memory linear in the shorter strand.
    pub fn score(
        &mut self,
        scores: DpalScores,
        a: &[Base],
        b: &[Base],
        mode: DpalMode,
    ) -> Result<i32> {
        check(a, b)?;
        let (n, m) = (a.len(), b.len());
        // Index 0 of `b` here is its 3' end: the antiparallel partner order.
        let across = n < m;
        let (long, short) = if across { (m, n) } else { (n, m) };
        self.row.clear();
        self.row.resize(short + 1, 0);
        let mut best = 0;
        for x in 0..long {
            let mut diagonal = 0_i32;
            for y in 0..short {
                let (i, j) = if across { (y, x) } else { (x, y) };
                let up = self.row[y + 1];
                let aligned = diagonal.saturating_add(column(scores, a[i], b[m - 1 - j]));
                let h = aligned
                    .max(up.saturating_add(scores.gap))
                    .max(self.row[y].saturating_add(scores.gap))
                    .max(0);
                diagonal = up;
                self.row[y + 1] = h;
                match mode {
                    DpalMode::Local => best = best.max(h),
                    DpalMode::End3 if i + 1 == n => best = best.max(aligned),
                    DpalMode::End3 => {}
                }
            }
        }
        Ok(best)
    }

    /// As [`Self::score`], also recording the aligned columns (see
    /// [`Self::pairs`]).
    pub fn align(
        &mut self,
        scores: DpalScores,
        a: &[Base],
        b: &[Base],
        mode: DpalMode,
    ) -> Result<i32> {
        check(a, b)?;
        let (n, m) = (a.len(), b.len());
        let width = m + 1;
        let cells = (n + 1)
            .checked_mul(width)
            .filter(|&c| c <= MAX_TRACEBACK_CELLS)
            .ok_or(PrimerError::SequenceTooLong {
                len: n.max(m),
                max: MAX_TRACEBACK_CELLS / n.min(m).max(1),
            })?;
        self.matrix.clear();
        self.matrix.resize(cells, 0);
        self.pairs.clear();
        let (mut best, mut end) = (0, None);
        for i in 1..=n {
            for j in 1..=m {
                let aligned = self.matrix[(i - 1) * width + j - 1].saturating_add(column(
                    scores,
                    a[i - 1],
                    b[m - j],
                ));
                let h = aligned
                    .max(self.matrix[(i - 1) * width + j].saturating_add(scores.gap))
                    .max(self.matrix[i * width + j - 1].saturating_add(scores.gap))
                    .max(0);
                self.matrix[i * width + j] = h;
                let candidate = match mode {
                    DpalMode::Local => Some(h),
                    DpalMode::End3 => (i == n).then_some(aligned),
                };
                if let Some(c) = candidate.filter(|&c| c > best) {
                    best = c;
                    end = Some((i, j));
                }
            }
        }
        if let Some((mut i, mut j)) = end {
            let mut value = best;
            while i > 0 && j > 0 && value > 0 {
                let diagonal = self.matrix[(i - 1) * width + j - 1];
                if value == diagonal.saturating_add(column(scores, a[i - 1], b[m - j])) {
                    self.pairs.push((i - 1, m - j));
                    (i, j, value) = (i - 1, j - 1, diagonal);
                } else if value == self.matrix[(i - 1) * width + j].saturating_add(scores.gap) {
                    i -= 1;
                    value = self.matrix[i * width + j];
                } else {
                    j -= 1;
                    value = self.matrix[i * width + j];
                }
            }
            self.pairs.reverse();
        }
        Ok(best)
    }

    /// Aligned columns `(i, j)` of the last [`Self::align`], `i` in `a` and `j`
    /// in `b`, both 5'→3' indices.
    #[must_use]
    pub fn pairs(&self) -> &[(usize, usize)] {
        &self.pairs
    }
}
