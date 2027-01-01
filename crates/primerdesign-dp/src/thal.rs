//! Two-strand thermodynamic alignment.
//!
//! `ext[i][j]` is the best score of everything from pair `(i, j)` towards the
//! 3' end of the first strand, the pair being the leftmost one. Internal loops
//! use the reduction of Lyngsø, Zuker & Pedersen (1999): `O(n·m·MAX_LOOP)`.

use primerdesign_core::{Base, PrimerError, Result};
use primerdesign_thermo::{HELIX_INITIATION, NnParam, SYMMETRY_CORRECTION};

use crate::model::{EnergyModel, Structure, Tally, complementary};

/// Largest internal loop or bulge, in unpaired nucleotides.
pub const MAX_LOOP: usize = 30;
/// Strands up to this length are solved by trying inner pairs directly, which
/// is faster than maintaining the Lyngsø table.
pub(crate) const DIRECT_MAX_LEN: usize = 64;
/// Largest product of the two strand lengths.
pub const MAX_DIMER_CELLS: usize = 400_000;

const NONE: f64 = f64::INFINITY;

/// Which alignments are admissible.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlignMode {
    /// Any local duplex.
    Any,
    /// The 3' end of the first strand must be paired (extendable by a
    /// polymerase).
    End3,
}

/// Reusable buffers of the thermodynamic recursions.
#[derive(Debug, Default)]
pub struct ThalScratchpad {
    /// Best score from a pair onwards.
    ext: Vec<f64>,
    /// Lyngsø table: for outer pair `(i, j)` and loop size `s`, the best
    /// asymmetry + inner mismatch + `ext` over inner pairs. Only rows `i` and
    /// `i + 1` are live, stored at `i % 2`.
    loops: Vec<f64>,
    /// Direct solver: `ext` plus the inner loop mismatch of each pair.
    closed: Vec<f64>,
    /// Direct solver: per row of the first strand, the columns holding a pair.
    rows: Vec<u64>,
    /// Lets tests run the Lyngsø path on short strands.
    pub(crate) force_lyngso: bool,
    pub(crate) pairs: Vec<(usize, usize)>,
    pub(crate) fold: crate::fold::FoldBuffers,
    pub(crate) window: Vec<Base>,
    /// Pairs of the best site of a mispriming search.
    pub(crate) best_pairs: Vec<(usize, usize)>,
}

struct Duplex<'a> {
    model: &'a EnergyModel,
    top: &'a [Base],
    bottom: &'a [Base],
    mode: AlignMode,
}

impl Duplex<'_> {
    /// Terms of the 3'-side end of the helix at `(i, j)`; `None` if the helix
    /// may not stop here.
    fn right_end(&self, i: usize, j: usize) -> Option<NnParam> {
        if self.mode == AlignMode::End3 && i + 1 != self.top.len() {
            return None;
        }
        let p = self.top[i];
        let below = j.checked_sub(1).map(|x| self.bottom[x]);
        Some(
            EnergyModel::end_penalty(p)
                + self
                    .model
                    .end_neighbors(p, self.top.get(i + 1).copied(), self.bottom[j], below),
        )
    }

    fn left_end(&self, i: usize, j: usize) -> NnParam {
        let q = self.bottom[j];
        let above = i.checked_sub(1).map(|x| self.top[x]);
        EnergyModel::end_penalty(q)
            + self
                .model
                .end_neighbors(q, self.bottom.get(j + 1).copied(), self.top[i], above)
    }

    fn salted_left(&self, i: usize, j: usize) -> usize {
        EnergyModel::salted_mismatches(
            self.bottom[j],
            self.bottom.get(j + 1).copied(),
            self.top[i],
            i.checked_sub(1).map(|x| self.top[x]),
        )
    }

    fn salted_right(&self, i: usize, j: usize) -> usize {
        EnergyModel::salted_mismatches(
            self.top[i],
            self.top.get(i + 1).copied(),
            self.bottom[j],
            j.checked_sub(1).map(|x| self.bottom[x]),
        )
    }

    /// Calls `visit` for every pair that may follow `(i, j)`.
    fn successors(&self, i: usize, j: usize, mut visit: impl FnMut(usize, usize)) {
        for k in i + 1..self.top.len().min(i + MAX_LOOP + 2) {
            let used = k - i - 1;
            for l in (j.saturating_sub(MAX_LOOP - used + 1)..j).rev() {
                if complementary(self.top[k], self.bottom[l]) {
                    visit(k, l);
                }
            }
        }
    }
}

impl ThalScratchpad {
    /// An empty scratchpad; buffers grow on first use.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Base pairs `(i, j)` of the last structure returned, `i` in the first
    /// strand and `j` in the second (both 0-based, 5'→3'). For folds both index
    /// the same sequence.
    #[must_use]
    pub fn pairs(&self) -> &[(usize, usize)] {
        &self.pairs
    }

    /// The most stable duplex of `a` and `b`, or `None` if they cannot form two
    /// base pairs. In [`AlignMode::Any`] the result does not depend on the
    /// order of the arguments.
    pub fn dimer(
        &mut self,
        model: &EnergyModel,
        a: &[Base],
        b: &[Base],
        mode: AlignMode,
    ) -> Result<Option<Structure>> {
        // A canonical order makes ties break the same way for (a, b), (b, a).
        let swap = mode == AlignMode::Any && b < a;
        let (top, bottom) = if swap { (b, a) } else { (a, b) };
        let out = self.dimer_ordered(model, top, bottom, mode)?;
        if swap {
            for pair in &mut self.pairs {
                *pair = (pair.1, pair.0);
            }
            self.pairs.reverse();
        }
        Ok(out)
    }

    pub(crate) fn dimer_ordered(
        &mut self,
        model: &EnergyModel,
        top: &[Base],
        bottom: &[Base],
        mode: AlignMode,
    ) -> Result<Option<Structure>> {
        self.pairs.clear();
        let (n, m) = (top.len(), bottom.len());
        if n == 0 || m == 0 {
            return Err(PrimerError::SequenceTooShort { len: 0, min: 1 });
        }
        if n.checked_mul(m).is_none_or(|cells| cells > MAX_DIMER_CELLS) {
            return Err(PrimerError::SequenceTooLong {
                len: n.max(m),
                max: MAX_DIMER_CELLS / n.min(m),
            });
        }
        let duplex = Duplex {
            model,
            top,
            bottom,
            mode,
        };
        let direct = !self.force_lyngso && n <= DIRECT_MAX_LEN && m <= DIRECT_MAX_LEN;
        self.ext.clear();
        self.ext.resize(n * m, NONE);
        self.closed.clear();
        self.rows.clear();
        self.loops.clear();
        if direct {
            self.closed.resize(n * m, NONE);
            self.rows.resize(n, 0);
        } else {
            self.loops.resize(2 * m * (MAX_LOOP + 1), NONE);
        }

        let mut best: Option<(f64, usize, usize)> = None;
        for i in (0..n).rev() {
            for j in 0..m {
                // The Lyngsø entries are needed even where (i, j) cannot pair:
                // an enclosing pair reads them from the cell inside it.
                if !direct {
                    self.fill_loops(&duplex, i, j);
                }
                if !complementary(top[i], bottom[j]) {
                    continue;
                }
                let extended = if direct {
                    self.direct_extension(&duplex, i, j)
                } else {
                    self.best_extension(&duplex, i, j)
                };
                let stop = duplex.right_end(i, j).map_or(NONE, |end| model.score(end));
                let value = stop.min(extended);
                self.ext[i * m + j] = value;
                if direct && value < NONE && i > 0 && j + 1 < m {
                    let mismatch =
                        model.loop_mismatch(bottom[j], bottom[j + 1], top[i], top[i - 1]);
                    self.closed[i * m + j] = model.score(mismatch) + value;
                    self.rows[i] |= 1 << j;
                }
                if extended < NONE {
                    let total = model.score(HELIX_INITIATION + duplex.left_end(i, j)) + extended;
                    if best.is_none_or(|(g, ..)| total < g) {
                        best = Some((total, i, j));
                    }
                }
            }
        }
        let Some((_, i, j)) = best else {
            return Ok(None);
        };
        let tally = self.traceback(&duplex, i, j);
        // One strand pairing with itself associates with C_T, not C_T/4; the
        // symmetry entropy applies only to self-complementary sequences.
        let homodimer = top == bottom;
        let mut tally = tally;
        if homodimer
            && top
                .iter()
                .zip(top.iter().rev())
                .all(|(&x, &y)| complementary(x, y))
        {
            tally.add(SYMMETRY_CORRECTION);
        }
        Ok(model.finish_dimer(tally, homodimer))
    }

    /// `loops[i][j][s]`: inner pairs reachable from an outer pair at `(i, j)`
    /// through `s` unpaired nucleotides, at least one on each side.
    fn fill_loops(&mut self, d: &Duplex<'_>, i: usize, j: usize) {
        let (n, m) = (d.top.len(), d.bottom.len());
        let sizes = MAX_LOOP + 1;
        for s in 2..=MAX_LOOP {
            // Grow both sides of the loop around the same inner pair.
            let mut best = if s >= 4 && i + 1 < n && j >= 1 {
                self.loops[(((i + 1) % 2) * m + j - 1) * sizes + s - 2]
            } else {
                NONE
            };
            // New inner pairs with exactly one unpaired nucleotide on a side.
            for (n1, n2) in [(1, s - 1), (s - 1, 1)] {
                let k = i + n1 + 1;
                let Some(l) = j.checked_sub(n2 + 1) else {
                    continue;
                };
                if k >= n || !complementary(d.top[k], d.bottom[l]) {
                    continue;
                }
                let inner = d.model.score(d.model.loop_mismatch(
                    d.bottom[l],
                    d.bottom[l + 1],
                    d.top[k],
                    d.top[k - 1],
                ));
                let asymmetry = d.model.asymmetry_score[n1.abs_diff(n2)];
                best = best.min(asymmetry + inner + self.ext[k * m + l]);
            }
            self.loops[((i % 2) * m + j) * sizes + s] = best;
        }
    }

    /// The best continuation of `(i, j)` by trying every inner pair.
    fn direct_extension(&self, d: &Duplex<'_>, i: usize, j: usize) -> f64 {
        let (n, m) = (d.top.len(), d.bottom.len());
        let model = d.model;
        let outer = if i + 1 < n && j >= 1 {
            model.score(model.loop_mismatch(d.top[i], d.top[i + 1], d.bottom[j], d.bottom[j - 1]))
        } else {
            0.0
        };
        let below = (1u64 << j) - 1;
        let mut best = NONE;
        for k in i + 1..n.min(i + MAX_LOOP + 2) {
            let n1 = k - i - 1;
            let mut columns = self.rows[k] & below;
            while columns != 0 {
                let l = columns.trailing_zeros() as usize;
                columns &= columns - 1;
                let n2 = j - l - 1;
                let size = n1 + n2;
                let general = n1 > 0 && n2 > 0 && !(n1 == n2 && n1 <= 2);
                let value = if general {
                    if size > MAX_LOOP {
                        continue;
                    }
                    model.internal_score[size]
                        + model.asymmetry_score[n1.abs_diff(n2)]
                        + outer
                        + self.closed[k * m + l]
                } else {
                    match model.between_score(d.top, d.bottom, (i, j), (k, l)) {
                        Some(term) => term + self.ext[k * m + l],
                        None => continue,
                    }
                };
                best = best.min(value);
            }
        }
        best
    }

    fn best_extension(&self, d: &Duplex<'_>, i: usize, j: usize) -> f64 {
        let (n, m) = (d.top.len(), d.bottom.len());
        let model = d.model;
        let mut best = NONE;
        let mut consider = |k: usize, l: usize| {
            if let Some((term, _)) = model.between(d.top, d.bottom, (i, j), (k, l)) {
                best = best.min(model.score(term) + self.ext[k * m + l]);
            }
        };
        // Stack, bulges and the single mismatch: explicit.
        if i + 1 < n {
            for n2 in 0..=MAX_LOOP {
                match j.checked_sub(n2 + 1) {
                    Some(l) if complementary(d.top[i + 1], d.bottom[l]) => consider(i + 1, l),
                    _ => {}
                }
            }
        }
        if let Some(l) = j.checked_sub(1) {
            for n1 in 1..=MAX_LOOP {
                let k = i + n1 + 1;
                if k < n && complementary(d.top[k], d.bottom[l]) {
                    consider(k, l);
                }
            }
        }
        if i + 2 < n && j >= 2 && complementary(d.top[i + 2], d.bottom[j - 2]) {
            consider(i + 2, j - 2);
        }
        // Measured tandem mismatches compete with the general loop.
        if i + 3 < n && j >= 3 && complementary(d.top[i + 3], d.bottom[j - 3]) {
            consider(i + 3, j - 3);
        }
        // General internal loops through the Lyngsø table.
        if i + 1 < n && j >= 1 {
            let outer = model.score(model.loop_mismatch(
                d.top[i],
                d.top[i + 1],
                d.bottom[j],
                d.bottom[j - 1],
            ));
            for s in 3..=MAX_LOOP {
                let inner = self.loops[((i % 2) * m + j) * (MAX_LOOP + 1) + s];
                // `internal_length(s, 0)` carries the asymmetry of (s, 0);
                // the table already has the real one.
                if inner < NONE {
                    best = best.min(model.internal_score[s] + outer + inner);
                }
            }
        }
        best
    }

    /// Follows the choices from the leftmost pair, re-deriving each one.
    fn traceback(&mut self, d: &Duplex<'_>, i: usize, j: usize) -> Tally {
        let m = d.bottom.len();
        let mut tally = Tally::default();
        tally.add(HELIX_INITIATION + d.left_end(i, j));
        tally.salted += d.salted_left(i, j);
        let (mut i, mut j) = (i, j);
        let mut first = true;
        loop {
            self.pairs.push((i, j));
            tally.pair(d.top[i]);
            // The leftmost pair was chosen for having an extension.
            let mut best = if first {
                NONE
            } else {
                d.right_end(i, j).map_or(NONE, |e| d.model.score(e))
            };
            first = false;
            let mut next = None;
            d.successors(i, j, |k, l| {
                if self.ext[k * m + l] >= NONE {
                    return;
                }
                if let Some((term, stacks)) = d.model.between(d.top, d.bottom, (i, j), (k, l)) {
                    let g = d.model.score(term) + self.ext[k * m + l];
                    if g < best {
                        best = g;
                        next = Some((k, l, term, stacks));
                    }
                }
            });
            let Some((k, l, term, stacks)) = next else {
                break;
            };
            tally.add(term);
            tally.salted += stacks;
            (i, j) = (k, l);
        }
        if let Some(end) = d.right_end(i, j) {
            tally.add(end);
            tally.salted += d.salted_right(i, j);
        }
        tally
    }
}
