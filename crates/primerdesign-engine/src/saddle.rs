//! Multiplex primer set optimization after Xie et al. (2022), SADDLE: choose
//! one pair per target by simulated annealing on a dimer likelihood estimate.

use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, Ordering};

use primerdesign_core::{Base, PrimerError, Result};

/// Shortest and longest complementary stretch that is counted.
const MIN_STEM: usize = 4;
const MAX_STEM: usize = 8;
/// One slot per stem length and 2-bit word.
const SLOTS: usize = (MAX_STEM + 1) << (2 * MAX_STEM);
/// Longest run accepted.
const MAX_ITERATIONS: usize = 10_000_000;

fn slot(word: &[Base]) -> Option<usize> {
    word.iter()
        .try_fold(0usize, |w, &b| {
            (b != Base::N).then_some((w << 2) | b as usize)
        })
        .map(|w| (word.len() << (2 * MAX_STEM)) | w)
}

/// A primer as the terms it adds to the sum.
#[derive(Debug, Default)]
struct Terms {
    /// `(slot of the word, 1 / (d + 1))`: what others can bind to.
    offers: Vec<(usize, f64)>,
    /// `(slot of the word it binds, 2^len * 2^GC / (d + 1))`.
    seeks: Vec<(usize, f64)>,
}

impl Terms {
    fn new(primer: &[Base]) -> Self {
        let mut terms = Self::default();
        let mut partner = Vec::with_capacity(MAX_STEM);
        for len in MIN_STEM..=MAX_STEM.min(primer.len()) {
            for (i, word) in primer.windows(len).enumerate() {
                let near = 1.0 / (primer.len() - (i + len) + 1) as f64;
                partner.clear();
                partner.extend(word.iter().rev().map(|b| b.complement()));
                let (Some(own), Some(other)) = (slot(word), slot(&partner)) else {
                    continue;
                };
                let gc = word
                    .iter()
                    .filter(|b| matches!(b, Base::G | Base::C))
                    .count();
                terms.offers.push((own, near));
                terms
                    .seeks
                    .push((other, f64::from(1u32 << (len + gc)) * near));
            }
        }
        terms
    }

    /// Sum of `self` against everything in `table`.
    fn against(&self, table: &[f64]) -> f64 {
        self.seeks.iter().map(|&(s, w)| w * table[s]).sum()
    }

    fn against_one(&self, other: &Self) -> f64 {
        let mut offered: HashMap<usize, f64> = HashMap::new();
        for &(s, w) in &other.offers {
            *offered.entry(s).or_default() += w;
        }
        self.seeks
            .iter()
            .filter_map(|&(s, w)| offered.get(&s).map(|o| w * o))
            .sum()
    }

    fn put(&self, table: &mut [f64], sign: f64) {
        for &(s, w) in &self.offers {
            table[s] += sign * w;
        }
    }
}

/// `Σ 2^len · 2^GC / ((d1 + 1)(d2 + 1))` over every complementary stretch of 4
/// to 8 nt between `a` and `b`, `d1` and `d2` being its distances from the two
/// 3' ends.
#[must_use]
pub fn badness(a: &[Base], b: &[Base]) -> f64 {
    Terms::new(a).against_one(&Terms::new(b))
}

/// Annealing schedule.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SaddleSettings {
    /// Steps in total, at most ten million.
    pub iterations: usize,
    /// Steps during which a worse set may be accepted.
    pub annealing_iterations: usize,
    /// Initial temperature, in units of the loss; it falls linearly to 0. The
    /// paper only requires a non-increasing schedule: this one is ours.
    pub initial_temperature: f64,
    /// Seed of the random choices: equal inputs give equal results.
    pub seed: u64,
}

impl Default for SaddleSettings {
    fn default() -> Self {
        Self {
            iterations: 30_000,
            annealing_iterations: 20_000,
            initial_temperature: 1_000.0,
            seed: 0,
        }
    }
}

/// The chosen primer set.
#[derive(Debug, Clone, PartialEq)]
pub struct Multiplex {
    /// Index of the chosen pair of every target.
    pub choice: Vec<usize>,
    /// Loss of that choice.
    pub loss: f64,
}

/// SplitMix64.
struct Random(u64);

impl Random {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// What adding `pair` to the set in `table` adds to the loss.
fn added(pair: &[Terms; 2], own: f64, table: &[f64]) -> f64 {
    pair[0].against(table) + pair[1].against(table) + own
}

/// Picks one `[left, right]` pair per target. `L(S) = Σ Badness(pa, pb)` over
/// all unordered primer pairs, each primer with itself included. A table of the
/// words of the whole set makes a step independent of the number of targets.
/// Setting `cancel` stops the run with [`PrimerError::Cancelled`].
pub fn optimize_multiplex(
    targets: &[Vec<[Vec<Base>; 2]>],
    settings: SaddleSettings,
    cancel: Option<&AtomicBool>,
) -> Result<Multiplex> {
    if targets.is_empty() || targets.iter().any(Vec::is_empty) {
        return Err(PrimerError::InvalidParameter {
            name: "targets",
            reason: "every target needs at least one candidate pair".into(),
        });
    }
    if !(settings.initial_temperature.is_finite() && settings.initial_temperature >= 0.0)
        || settings.iterations > MAX_ITERATIONS
    {
        return Err(PrimerError::InvalidParameter {
            name: "saddle settings",
            reason: "need a finite temperature >= 0 and at most 10^7 iterations".into(),
        });
    }
    let terms: Vec<Vec<[Terms; 2]>> = targets
        .iter()
        .map(|c| {
            c.iter()
                .map(|[a, b]| [Terms::new(a), Terms::new(b)])
                .collect()
        })
        .collect();
    // The part of a pair's loss that involves no other target.
    let own: Vec<Vec<f64>> = terms
        .iter()
        .map(|c| {
            c.iter()
                .map(|[a, b]| a.against_one(a) + a.against_one(b) + b.against_one(b))
                .collect()
        })
        .collect();
    let mut table = vec![0.0; SLOTS];
    let full_loss = |choice: &[usize], table: &mut [f64]| {
        table.fill(0.0);
        let mut loss = 0.0;
        for (t, &c) in choice.iter().enumerate() {
            loss += added(&terms[t][c], own[t][c], table);
            terms[t][c].iter().for_each(|p| p.put(table, 1.0));
        }
        loss
    };
    let mut random = Random(settings.seed);
    let mut choice: Vec<usize> = targets.iter().map(|c| random.below(c.len())).collect();
    let mut loss = full_loss(&choice, &mut table);
    let mut best = (loss, choice.clone());
    for step in 0..settings.iterations {
        if step % 1024 == 0 && cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
            return Err(PrimerError::Cancelled);
        }
        let t = random.below(targets.len());
        if targets[t].len() < 2 {
            continue;
        }
        let mut pair = random.below(targets[t].len() - 1);
        if pair >= choice[t] {
            pair += 1;
        }
        let old = choice[t];
        terms[t][old].iter().for_each(|p| p.put(&mut table, -1.0));
        let delta = added(&terms[t][pair], own[t][pair], &table)
            - added(&terms[t][old], own[t][old], &table);
        let cooling = 1.0 - step as f64 / settings.annealing_iterations.max(1) as f64;
        let temperature = settings.initial_temperature * cooling.max(0.0);
        if delta < 0.0 || (temperature > 0.0 && random.unit() < (-delta / temperature).exp()) {
            choice[t] = pair;
            loss += delta;
            if loss < best.0 - 1e-9 {
                best = (loss, choice.clone());
            }
        }
        terms[t][choice[t]]
            .iter()
            .for_each(|p| p.put(&mut table, 1.0));
    }
    // Recomputed, free of accumulated rounding.
    let loss = full_loss(&best.1, &mut table);
    Ok(Multiplex {
        choice: best.1,
        loss,
    })
}
