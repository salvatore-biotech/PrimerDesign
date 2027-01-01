//! Intramolecular folding (Zuker 1989 recursions, Lyngsø 1999 internal loops)
//! and local folding of a template around a binding site.
//!
//! Helices in the exterior loop and in multiloops take the mismatch or dangling
//! term of both neighbors, paired or not (the "d2" convention). Coaxial stacking
//! is not modelled.

use std::ops::Range;

use primerdesign_core::{Base, PrimerError, Result};
use primerdesign_thermo::{NnParam, hairpin_loop};

use crate::model::{EnergyModel, Structure, Tally, complementary};
use crate::thal::{DIRECT_MAX_LEN, MAX_LOOP, ThalScratchpad};

/// Longest sequence (or template window) that can be folded.
pub const MAX_FOLD_LEN: usize = 1000;

const NONE: f64 = f64::INFINITY;
const SIZES: usize = MAX_LOOP + 1;

#[derive(Debug, Clone, Copy)]
enum Frame {
    /// Suffix starting at the index, containing at least one pair.
    Exterior(usize),
    /// Pair `(i, j)`.
    Pair(usize, usize),
    /// Multiloop segment with at least one helix.
    Segment(usize, usize),
}

#[derive(Debug, Default)]
pub(crate) struct FoldBuffers {
    paired: Vec<f64>,
    segment: Vec<f64>,
    /// Segments split in two, at least one helix on each side.
    split: Vec<f64>,
    loops: Vec<f64>,
    /// Direct solver: `paired` plus the inner loop mismatch of each pair.
    closed: Vec<f64>,
    /// Direct solver: per start, the ends that form a pair.
    rows: Vec<u64>,
    /// Best suffix with at least one pair.
    exterior: Vec<f64>,
    stack: Vec<Frame>,
}

/// Folding of the window of a template around a binding site.
#[derive(Debug, Clone, PartialEq)]
pub struct TemplateFold {
    /// Minimum free energy structure of the window, if any pair can form.
    pub structure: Option<Structure>,
    /// Part of the template that was folded.
    pub window: Range<usize>,
    /// Bases of the site paired in that structure; 0 if its ΔG is not negative.
    pub site_paired: usize,
}

struct Fold<'a> {
    model: &'a EnergyModel,
    s: &'a [Base],
}

impl Fold<'_> {
    fn can_pair(&self, i: usize, j: usize) -> bool {
        j >= i + 4 && complementary(self.s[i], self.s[j])
    }

    /// Helix end seen from outside pair `(i, j)`.
    fn outer_end(&self, i: usize, j: usize) -> NnParam {
        let q = self.s[j];
        let before = i.checked_sub(1).map(|x| self.s[x]);
        EnergyModel::end_penalty(q)
            + self
                .model
                .end_neighbors(q, self.s.get(j + 1).copied(), self.s[i], before)
    }

    /// Everything a multiloop closed by `(i, j)` adds besides its segments.
    fn closing(&self, i: usize, j: usize) -> NnParam {
        let s = self.s;
        EnergyModel::multiloop_closing()
            + EnergyModel::multiloop_helix()
            + EnergyModel::end_penalty(s[i])
            + self
                .model
                .end_neighbors(s[i], Some(s[i + 1]), s[j], Some(s[j - 1]))
    }

    /// Helix `(i, j)` as one branch of a multiloop.
    fn branch(&self, i: usize, j: usize) -> NnParam {
        EnergyModel::multiloop_helix() + self.outer_end(i, j)
    }

    fn hairpin(&self, i: usize, j: usize) -> Option<NnParam> {
        hairpin_loop(&self.s[i..=j])
    }
}

fn fill(f: &Fold<'_>, b: &mut FoldBuffers, direct: bool) {
    let n = f.s.len();
    let model = f.model;
    b.paired.clear();
    b.paired.resize(n * n, NONE);
    b.segment.clear();
    b.segment.resize(n * n, NONE);
    b.split.clear();
    b.split.resize(n * n, NONE);
    b.loops.clear();
    b.closed.clear();
    b.rows.clear();
    if direct {
        b.closed.resize(n * n, NONE);
        b.rows.resize(n, 0);
    } else {
        b.loops.resize(RING * n * SIZES, NONE);
    }
    let unpaired = model.score(EnergyModel::multiloop_unpaired());

    for span in 1..n {
        for i in 0..n - span {
            let j = i + span;
            if !direct {
                fill_loops(f, b, i, j);
            }
            if f.can_pair(i, j) {
                let mut best = f.hairpin(i, j).map_or(NONE, |h| model.score(h));
                best = best.min(if direct {
                    direct_interior(f, b, i, j)
                } else {
                    best_interior(f, b, i, j)
                });
                let split = b.split[(i + 1) * n + j - 1];
                if split < NONE {
                    best = best.min(model.score(f.closing(i, j)) + split);
                }
                b.paired[i * n + j] = best;
                if direct && best < NONE && i > 0 && j + 1 < n {
                    let s = f.s;
                    let mismatch = model.loop_mismatch(s[j], s[j + 1], s[i], s[i - 1]);
                    b.closed[i * n + j] = model.score(mismatch) + best;
                    b.rows[i] |= 1 << j;
                }
            }
            // Each side needs a helix of at least five bases.
            let split = (i + 4..j.saturating_sub(4))
                .map(|u| b.segment[i * n + u] + b.segment[(u + 1) * n + j])
                .fold(NONE, f64::min);
            b.split[i * n + j] = split;
            let mut segment = split
                .min(b.segment[(i + 1) * n + j] + unpaired)
                .min(b.segment[i * n + j - 1] + unpaired);
            let paired = b.paired[i * n + j];
            if paired < NONE {
                segment = segment.min(paired + model.score(f.branch(i, j)));
            }
            b.segment[i * n + j] = segment;
        }
    }

    b.exterior.clear();
    b.exterior.resize(n + 1, NONE);
    for i in (0..n).rev() {
        let mut best = b.exterior[i + 1];
        for j in i + 4..n {
            let paired = b.paired[i * n + j];
            if paired < NONE {
                let rest = b.exterior[j + 1].min(0.0);
                best = best.min(paired + model.score(f.outer_end(i, j)) + rest);
            }
        }
        b.exterior[i] = best;
    }
}

/// Spans of the Lyngsø table kept at once: a cell only reads two spans back.
const RING: usize = 3;

/// Start of the loop sizes of `(i, j)` in the rolling Lyngsø table.
fn loop_cell(n: usize, i: usize, j: usize) -> usize {
    (((j - i) % RING) * n + i) * SIZES
}

fn fill_loops(f: &Fold<'_>, b: &mut FoldBuffers, i: usize, j: usize) {
    let n = f.s.len();
    let s = f.s;
    for size in 2..=MAX_LOOP {
        // The inner pair needs a hairpin of three inside the loop.
        if size + 6 > j - i {
            break;
        }
        let mut best = if size >= 4 {
            b.loops[loop_cell(n, i + 1, j - 1) + size - 2]
        } else {
            NONE
        };
        for (n1, n2) in [(1, size - 1), (size - 1, 1)] {
            let (k, l) = (i + n1 + 1, j - n2 - 1);
            if !f.can_pair(k, l) {
                continue;
            }
            let inner = f.model.loop_mismatch(s[l], s[l + 1], s[k], s[k - 1]);
            best = best.min(
                f.model.score(inner)
                    + f.model.asymmetry_score[n1.abs_diff(n2)]
                    + b.paired[k * n + l],
            );
        }
        b.loops[loop_cell(n, i, j) + size] = best;
    }
}

/// Score of the loop between `(i, j)` and `(k, l)` plus everything inside
/// `(k, l)`. `outer` is the score of the mismatch next to `(i, j)`. Fill and
/// traceback share it, so both see bit-identical values.
#[inline]
fn inner_score(
    f: &Fold<'_>,
    b: &FoldBuffers,
    outer: f64,
    (i, j): (usize, usize),
    (k, l): (usize, usize),
) -> Option<f64> {
    let n = f.s.len();
    let (n1, n2) = (k - i - 1, j - l - 1);
    if n1 > 0 && n2 > 0 && !(n1 == n2 && n1 <= 2) {
        let size = n1 + n2;
        (size <= MAX_LOOP).then(|| {
            f.model.internal_score[size]
                + f.model.asymmetry_score[n1.abs_diff(n2)]
                + outer
                + b.closed[k * n + l]
        })
    } else {
        f.model
            .between_score(f.s, f.s, (i, j), (k, l))
            .map(|term| term + b.paired[k * n + l])
    }
}

/// Score of the mismatch of a general internal loop next to `(i, j)`.
fn outer_mismatch(f: &Fold<'_>, i: usize, j: usize) -> f64 {
    let s = f.s;
    f.model
        .score(f.model.loop_mismatch(s[i], s[i + 1], s[j], s[j - 1]))
}

/// The best interior continuation of `(i, j)` by trying every inner pair.
fn direct_interior(f: &Fold<'_>, b: &FoldBuffers, i: usize, j: usize) -> f64 {
    let outer = outer_mismatch(f, i, j);
    let below = (1u64 << j) - 1;
    let mut best = NONE;
    for k in i + 1..j.saturating_sub(4).min(i + MAX_LOOP + 2) {
        let mut ends = b.rows[k] & below;
        while ends != 0 {
            let l = ends.trailing_zeros() as usize;
            ends &= ends - 1;
            if let Some(value) = inner_score(f, b, outer, (i, j), (k, l)) {
                best = best.min(value);
            }
        }
    }
    best
}

/// Inner pairs that need their own evaluation: stack, bulges, 1x1 and 2x2.
fn explicit_inner(i: usize, j: usize, mut visit: impl FnMut(usize, usize)) {
    visit(i + 1, j - 1);
    for n in 1..=MAX_LOOP {
        if j >= i + n + 2 {
            visit(i + n + 1, j - 1);
            visit(i + 1, j - n - 1);
        }
    }
    if j >= i + 4 {
        visit(i + 2, j - 2);
    }
    if j >= i + 6 {
        visit(i + 3, j - 3);
    }
}

fn best_interior(f: &Fold<'_>, b: &FoldBuffers, i: usize, j: usize) -> f64 {
    let n = f.s.len();
    let (s, model) = (f.s, f.model);
    let mut best = NONE;
    explicit_inner(i, j, |k, l| {
        if k < l && f.can_pair(k, l) {
            if let Some((term, _)) = model.between(s, s, (i, j), (k, l)) {
                best = best.min(model.score(term) + b.paired[k * n + l]);
            }
        }
    });
    let outer = model.score(model.loop_mismatch(s[i], s[i + 1], s[j], s[j - 1]));
    for size in 3..=MAX_LOOP {
        let inner = b.loops[loop_cell(n, i, j) + size];
        if inner < NONE {
            best = best.min(model.internal_score[size] + outer + inner);
        }
    }
    best
}

/// Re-derives the choices of the minimum, recording pairs and summing terms.
fn traceback(f: &Fold<'_>, b: &mut FoldBuffers, pairs: &mut Vec<(usize, usize)>) -> Tally {
    let n = f.s.len();
    let (s, model) = (f.s, f.model);
    let mut tally = Tally::default();
    b.stack.clear();
    b.stack.push(Frame::Exterior(0));
    while let Some(frame) = b.stack.pop() {
        match frame {
            Frame::Exterior(from) => {
                let mut best = (NONE, from, from);
                for i in from..n {
                    for j in i + 4..n {
                        let paired = b.paired[i * n + j];
                        if paired < NONE {
                            let g = paired
                                + model.score(f.outer_end(i, j))
                                + b.exterior[j + 1].min(0.0);
                            if g < best.0 {
                                best = (g, i, j);
                            }
                        }
                    }
                }
                let (g, i, j) = best;
                if g < NONE {
                    tally.add(f.outer_end(i, j));
                    b.stack.push(Frame::Pair(i, j));
                    if b.exterior[j + 1] < 0.0 {
                        b.stack.push(Frame::Exterior(j + 1));
                    }
                }
            }
            Frame::Pair(i, j) => {
                pairs.push((i, j));
                tally.pair(s[i]);
                let hairpin = f.hairpin(i, j);
                let mut best = hairpin.map_or(NONE, |h| model.score(h));
                let mut interior = None;
                // Only the direct solver keeps the mismatch-added values.
                let outer = (!b.closed.is_empty()).then(|| outer_mismatch(f, i, j));
                let mut consider = |k: usize, l: usize| {
                    // Only cells that hold a structure are worth scoring.
                    if k < l && b.paired[k * n + l] < NONE {
                        let value = match outer {
                            Some(outer) => inner_score(f, b, outer, (i, j), (k, l)),
                            None => model
                                .between_score(s, s, (i, j), (k, l))
                                .map(|term| term + b.paired[k * n + l]),
                        };
                        if let Some(g) = value {
                            if g < best {
                                if let Some((term, stacks)) = model.between(s, s, (i, j), (k, l)) {
                                    best = g;
                                    interior = Some((k, l, term, stacks));
                                }
                            }
                        }
                    }
                };
                for k in i + 1..j.min(i + MAX_LOOP + 2) {
                    let used = k - i - 1;
                    let low = j.saturating_sub(MAX_LOOP - used + 1);
                    match b.rows.get(k) {
                        // Direct solver: visit only the ends that form a pair.
                        Some(&row) => {
                            let mut ends = row & ((1u64 << j) - 1) & !((1u64 << low) - 1);
                            while ends != 0 {
                                let l = 63 - ends.leading_zeros() as usize;
                                ends &= !(1u64 << l);
                                consider(k, l);
                            }
                        }
                        None => (low..j).rev().for_each(|l| consider(k, l)),
                    }
                }
                let split = b.split[(i + 1) * n + j - 1];
                if split < NONE && model.score(f.closing(i, j)) + split < best {
                    tally.add(f.closing(i, j));
                    let u = best_split(b, n, i + 1, j - 1);
                    b.stack.push(Frame::Segment(i + 1, u));
                    b.stack.push(Frame::Segment(u + 1, j - 1));
                } else if let Some((k, l, term, stacks)) = interior {
                    tally.add(term);
                    tally.salted += stacks;
                    b.stack.push(Frame::Pair(k, l));
                } else if let Some(h) = hairpin {
                    tally.add(h);
                }
            }
            Frame::Segment(i, j) => {
                let unpaired = EnergyModel::multiloop_unpaired();
                let cost = model.score(unpaired);
                let paired = b.paired[i * n + j];
                let as_branch = if paired < NONE {
                    paired + model.score(f.branch(i, j))
                } else {
                    NONE
                };
                let left = b.segment[(i + 1) * n + j] + cost;
                let right = b.segment[i * n + j - 1] + cost;
                let split = b.split[i * n + j];
                if as_branch <= left && as_branch <= right && as_branch <= split {
                    tally.add(f.branch(i, j));
                    b.stack.push(Frame::Pair(i, j));
                } else if left <= right && left <= split {
                    tally.add(unpaired);
                    b.stack.push(Frame::Segment(i + 1, j));
                } else if right <= split {
                    tally.add(unpaired);
                    b.stack.push(Frame::Segment(i, j - 1));
                } else {
                    let u = best_split(b, n, i, j);
                    b.stack.push(Frame::Segment(i, u));
                    b.stack.push(Frame::Segment(u + 1, j));
                }
            }
        }
    }
    tally
}

fn best_split(b: &FoldBuffers, n: usize, i: usize, j: usize) -> usize {
    let value = |u: usize| b.segment[i * n + u] + b.segment[(u + 1) * n + j];
    (i..j).fold(i, |best, u| if value(u) < value(best) { u } else { best })
}

impl ThalScratchpad {
    /// Minimum free energy fold of one strand (hairpins, bulges, internal loops
    /// and multiloops), or `None` if no base pair can form. The structure may
    /// have a positive ΔG. Its pairs are in [`ThalScratchpad::pairs`].
    pub fn fold(&mut self, model: &EnergyModel, s: &[Base]) -> Result<Option<Structure>> {
        self.pairs.clear();
        if s.is_empty() {
            return Err(PrimerError::SequenceTooShort { len: 0, min: 1 });
        }
        if s.len() > MAX_FOLD_LEN {
            return Err(PrimerError::SequenceTooLong {
                len: s.len(),
                max: MAX_FOLD_LEN,
            });
        }
        let f = Fold { model, s };
        let direct = !self.force_lyngso && s.len() <= DIRECT_MAX_LEN;
        fill(&f, &mut self.fold, direct);
        if self.fold.exterior[0] == NONE {
            return Ok(None);
        }
        let tally = traceback(&f, &mut self.fold, &mut self.pairs);
        self.pairs.sort_unstable();
        Ok(model.finish_fold(tally))
    }

    /// Folds `template[site.start - flank .. site.end + flank]` to see whether
    /// the binding site is occupied by local secondary structure. Pairs are
    /// reported in template coordinates.
    pub fn fold_window(
        &mut self,
        model: &EnergyModel,
        template: &[Base],
        site: Range<usize>,
        flank: usize,
    ) -> Result<TemplateFold> {
        if site.start >= site.end || site.end > template.len() {
            return Err(PrimerError::RangeOutOfBounds {
                what: "binding site",
                start: site.start,
                end: site.end,
                len: template.len(),
            });
        }
        let window =
            site.start.saturating_sub(flank)..site.end.saturating_add(flank).min(template.len());
        let structure = self.fold(model, &template[window.clone()])?;
        for pair in &mut self.pairs {
            *pair = (pair.0 + window.start, pair.1 + window.start);
        }
        let site_paired = if structure.is_some_and(|s| s.dg < 0.0) {
            self.pairs
                .iter()
                .flat_map(|&(i, j)| [i, j])
                .filter(|x| site.contains(x))
                .count()
        } else {
            0
        };
        Ok(TemplateFold {
            structure,
            window,
            site_paired,
        })
    }
}
