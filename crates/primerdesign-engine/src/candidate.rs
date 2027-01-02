//! Single primers: generation and the hard filters, cheapest first.

use primerdesign_core::{
    Base, Chemistry, DesignConfig, JunctionRule, NormalizedTarget, PrimerError, Result, TmModel,
};
use primerdesign_dp::{AlignMode, EnergyModel, ThalScratchpad};
use primerdesign_masker::{Mask, SnpSet};
use primerdesign_thermo::{
    Concentration, DuplexThermo, GAS_CONSTANT, HELIX_INITIATION, KELVIN_OFFSET, NnParam,
    T37_KELVIN, nearest_neighbor, primer_tm_c, tables,
};

use crate::quality::complementarity;
use crate::settings::{EngineSettings, Objective};

/// A primer that passed every single-oligo constraint.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Candidate {
    /// Leftmost template position (0-based) it covers.
    pub start: u32,
    /// Length in nt.
    pub len: u8,
    /// Melting temperature in °C.
    pub tm_c: f32,
    /// GC %.
    pub gc_percent: f32,
    /// ΔG° of its duplex at the design annealing temperature.
    pub dg_ta: f32,
    /// Distance from the ideal primer; lower is better.
    pub penalty: f32,
    /// Identifier of the sequence: equal primers share it.
    pub sequence_id: u32,
}

impl Candidate {
    /// Template positions covered, end exclusive.
    #[must_use]
    pub fn range(&self) -> std::ops::Range<usize> {
        self.start as usize..self.start as usize + self.len as usize
    }
}

/// Why primers of one strand were rejected. The fields other than
/// `considered` add up to it.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct OligoStats {
    /// Windows examined.
    pub considered: u64,
    /// No pair could meet the junction rule with it.
    pub junction: u64,
    /// Overlaps an excluded region or an intron.
    pub excluded_region: u64,
    /// Holds a degenerate base or `N`.
    pub ambiguous: u64,
    /// GC % out of bounds.
    pub gc: u64,
    /// No G/C clamp at the 3' end.
    pub gc_clamp: u64,
    /// Homopolymer too long.
    pub poly_x: u64,
    /// Too many G/C among the last five bases (`EngineSettings::quality`).
    pub end_gc: u64,
    /// Tm out of bounds.
    pub tm: u64,
    /// 3' end on a masked position.
    pub masked: u64,
    /// Variant near the 3' end.
    pub snp: u64,
    /// 3' end too stable.
    pub end_stability: u64,
    /// Too complementary to itself (`EngineSettings::quality`).
    pub self_complementarity: u64,
    /// Stable hairpin.
    pub hairpin: u64,
    /// Stable dimer with itself.
    pub homodimer: u64,
    /// Passed everything.
    pub ok: u64,
    /// Passed the cheap filters but never needed: hairpin and self-dimer were
    /// not computed. Zero with `exhaustive_statistics`.
    pub unchecked: u64,
}

impl OligoStats {
    fn add(&mut self, o: &Self) {
        self.considered += o.considered;
        self.junction += o.junction;
        self.excluded_region += o.excluded_region;
        self.ambiguous += o.ambiguous;
        self.gc += o.gc;
        self.gc_clamp += o.gc_clamp;
        self.poly_x += o.poly_x;
        self.end_gc += o.end_gc;
        self.tm += o.tm;
        self.masked += o.masked;
        self.snp += o.snp;
        self.end_stability += o.end_stability;
        self.self_complementarity += o.self_complementarity;
        self.hairpin += o.hairpin;
        self.homodimer += o.homodimer;
        self.ok += o.ok;
        self.unchecked += o.unchecked;
    }
}

/// Outcome of the structure checks of one primer.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Structures {
    Clear,
    Hairpin,
    Homodimer,
}

/// Whether a duplex anchored at a 3' end can lie below `limit` when the most
/// stable duplex of all has `any`: the anchored ones are a subset, so they are
/// never more stable. The margin absorbs rounding between the two recursions.
pub(crate) fn end_can_break(any: f64, limit: f64) -> bool {
    any < limit + 1e-9
}

/// Which primer is being built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Side {
    Left,
    Right,
}

/// The primer's own sequence, 5'→3', for the template range it covers.
pub(crate) fn primer_into(
    template: &[Base],
    range: std::ops::Range<usize>,
    side: Side,
    out: &mut Vec<Base>,
) {
    out.clear();
    let region = template.get(range).unwrap_or_default();
    match side {
        Side::Left => out.extend_from_slice(region),
        Side::Right => out.extend(region.iter().rev().map(|b| b.complement())),
    }
}

/// Which windows one pass over the template looks at.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Pass<'a> {
    /// Every window.
    All,
    /// Only those that span a junction: the others are left to a second pass.
    Spanning,
    /// Those with an anchor where the rest of a pair must be, the sorted
    /// `anchors`; with `second`, the spanning windows were already looked at.
    Reaching { anchors: &'a [usize], second: bool },
}

/// Whether a primer of `side` covering `range` spans one of the junctions of
/// `target`.
pub(crate) fn spans(
    rule: &JunctionRule,
    target: &NormalizedTarget,
    range: &std::ops::Range<usize>,
    side: Side,
) -> bool {
    let junctions = &target.junctions;
    // The first junction far enough from the start decides.
    let low = range.start.saturating_add(match side {
        Side::Left => rule.min_five_prime,
        Side::Right => rule.min_three_prime,
    });
    let first = junctions.partition_point(|j| j.position < low);
    junctions.get(first).is_some_and(|j| match side {
        Side::Left => rule.spans_left(range, j.position),
        Side::Right => rule.spans_right(range, j.position),
    })
}

/// Everything the filters need, shared by all workers.
pub(crate) struct Context<'a> {
    pub(crate) template: &'a [Base],
    pub(crate) target: &'a NormalizedTarget,
    /// Introns, sorted and merged.
    pub(crate) introns: &'a [std::ops::Range<usize>],
    pub(crate) config: &'a DesignConfig,
    pub(crate) settings: &'a EngineSettings,
    pub(crate) chemistry: &'a Chemistry,
    pub(crate) model: &'a EnergyModel,
    /// Scores at the highest temperature a hairpin may survive.
    pub(crate) hairpin_model: Option<&'a EnergyModel>,
    pub(crate) mask: Option<&'a Mask>,
    pub(crate) snps: Option<&'a SnpSet>,
    pub(crate) ta_c: f64,
    pub(crate) ideal_dg_ta: f64,
}

/// ΔG° at `ta_c` of an ideal primer: optimal length and Tm, average
/// nearest-neighbor enthalpy, and the entropy that gives exactly that Tm.
pub(crate) fn ideal_dg_ta(config: &DesignConfig, chemistry: &Chemistry, ta_c: f64) -> f64 {
    let mean_dh = tables::WATSON_CRICK.iter().map(|p| p.dh).sum::<f64>() / 16.0;
    let dh = mean_dh * (config.primer_len.opt - 1) as f64 + HELIX_INITIATION.dh;
    let tm = config.tm_c.opt + KELVIN_OFFSET;
    // The same concentration model as `DuplexThermo`.
    let primer = chemistry.dna_nm * 1e-9;
    let concentration = if chemistry.template_nm > 0.0 {
        Concentration::Unequal {
            excess: primer,
            limiting: chemistry.template_nm * 1e-9,
        }
    } else {
        Concentration::Equimolar(primer)
    };
    let ds = dh * 1000.0 / tm - GAS_CONSTANT * concentration.effective_molar().ln();
    NnParam::new(dh, ds).delta_g(ta_c + KELVIN_OFFSET)
}

pub(crate) fn longest_run(seq: &[Base]) -> usize {
    let (mut best, mut run, mut last) = (0, 0, None);
    for &b in seq {
        run = if last == Some(b) { run + 1 } else { 1 };
        last = Some(b);
        best = best.max(run);
    }
    best
}

/// One worker's buffers.
#[derive(Default)]
pub(crate) struct Worker {
    pub(crate) thal: ThalScratchpad,
    primer: Vec<Base>,
}

impl Context<'_> {
    /// Whether `range` overlaps an excluded region or an intron.
    pub(crate) fn blocked(&self, range: &std::ops::Range<usize>) -> bool {
        // Both lists are sorted and merged.
        let overlaps = |list: &[std::ops::Range<usize>]| {
            let first = list.partition_point(|r| r.end <= range.start);
            list.get(first).is_some_and(|r| r.start < range.end)
        };
        overlaps(&self.target.excluded) || overlaps(self.introns)
    }

    /// Whether `pass` looks at this window at all.
    fn in_pass(&self, range: &std::ops::Range<usize>, side: Side, pass: Pass<'_>) -> bool {
        let spanning = || {
            self.config
                .junction_rule
                .is_some_and(|rule| spans(&rule, self.target, range, side))
        };
        match pass {
            Pass::All | Pass::Reaching { second: false, .. } => true,
            Pass::Spanning => spanning(),
            Pass::Reaching { second: true, .. } => !spanning(),
        }
    }

    /// Whether an anchor lies where a pair with this primer needs one: after a
    /// forward primer, before a reverse one, within the largest product.
    fn reaches(&self, range: &std::ops::Range<usize>, side: Side, anchors: &[usize]) -> bool {
        let sizes = &self.config.product_size_ranges;
        let longest = sizes.iter().map(|r| *r.end()).max().unwrap_or(0);
        let shortest = self.config.primer_len.min;
        let (low, high) = match side {
            Side::Left => (
                range.end,
                range.start.saturating_add(longest).saturating_sub(shortest),
            ),
            Side::Right => (
                range.end.saturating_add(shortest).saturating_sub(longest),
                range.start,
            ),
        };
        let first = anchors.partition_point(|&a| a < low);
        anchors.get(first).is_some_and(|&a| a <= high)
    }

    /// Candidates of `pass` starting at `start`, shortest first.
    pub(crate) fn at(
        &self,
        worker: &mut Worker,
        start: usize,
        side: Side,
        pass: Pass<'_>,
    ) -> Result<(Vec<Candidate>, OligoStats)> {
        let mut found = Vec::new();
        let mut stats = OligoStats::default();
        for len in self.config.primer_len.min..=self.config.primer_len.max.min(u8::MAX as usize) {
            let range = start..start + len;
            if range.end > self.target.included.end {
                break;
            }
            if !self.in_pass(&range, side, pass) {
                continue;
            }
            stats.considered += 1;
            if let Some(candidate) = self.evaluate(worker, range, side, pass, &mut stats)? {
                found.push(candidate);
            }
        }
        Ok((found, stats))
    }

    /// The hairpin and self-dimer checks, the costly part of a primer.
    pub(crate) fn structures(
        &self,
        thal: &mut ThalScratchpad,
        primer: &[Base],
    ) -> Result<Structures> {
        let fold = thal.fold(self.model, primer)?;
        if fold.is_some_and(|f| f.dg < self.settings.min_hairpin_dg) {
            return Ok(Structures::Hairpin);
        }
        // A structure with negative ΔG there melts above that temperature.
        if let Some(model) = self.hairpin_model {
            if thal.fold(model, primer)?.is_some_and(|f| f.dg < 0.0) {
                return Ok(Structures::Hairpin);
            }
        }
        let any = thal.dimer(self.model, primer, primer, AlignMode::Any)?;
        let dg = any.map_or(0.0, |d| d.dg);
        if dg < self.settings.min_dimer_dg {
            return Ok(Structures::Homodimer);
        }
        if !end_can_break(dg, self.settings.min_end_dimer_dg) {
            return Ok(Structures::Clear);
        }
        let end = thal.dimer(self.model, primer, primer, AlignMode::End3)?;
        if end.is_some_and(|d| d.dg < self.settings.min_end_dimer_dg) {
            return Ok(Structures::Homodimer);
        }
        Ok(Structures::Clear)
    }

    /// Applies the filters; on rejection counts the reason and returns `None`.
    fn evaluate(
        &self,
        worker: &mut Worker,
        range: std::ops::Range<usize>,
        side: Side,
        pass: Pass<'_>,
        stats: &mut OligoStats,
    ) -> Result<Option<Candidate>> {
        macro_rules! reject {
            ($field:ident) => {{
                stats.$field += 1;
                return Ok(None);
            }};
        }
        if let Pass::Reaching { anchors, .. } = pass {
            if !self.reaches(&range, side, anchors) {
                reject!(junction);
            }
        }
        if self.blocked(&range) {
            reject!(excluded_region);
        }
        primer_into(self.template, range.clone(), side, &mut worker.primer);
        let primer = &worker.primer;
        if primer.contains(&Base::N) {
            reject!(ambiguous);
        }
        let len = primer.len();
        let gc = primer
            .iter()
            .filter(|b| matches!(b, Base::G | Base::C))
            .count();
        let gc_percent = 100.0 * gc as f64 / len as f64;
        if !(self.config.min_gc_percent..=self.config.max_gc_percent).contains(&gc_percent) {
            reject!(gc);
        }
        // The primer is 5'→3' on either strand: its 3' end is the tail.
        let mut clamp = primer.iter().rev().take(self.config.gc_clamp);
        if !clamp.all(|b| matches!(b, Base::G | Base::C)) {
            reject!(gc_clamp);
        }
        let quality = self.settings.quality.as_ref();
        let end_gc = primer
            .iter()
            .rev()
            .take(5)
            .filter(|b| matches!(b, Base::G | Base::C))
            .count();
        if quality.is_some_and(|q| end_gc > q.max_end_gc) {
            reject!(end_gc);
        }
        if longest_run(primer) > self.config.max_poly_x {
            reject!(poly_x);
        }
        // Extreme cosolvent levels leave no defined Tm: that is this primer's
        // problem, not the run's. The nearest-neighbor duplex is kept: it also
        // gives ΔG at Ta below, unless the quality rules judge Tm elsewhere.
        let tm_chemistry = quality.map_or(self.chemistry, |q| &q.tm_chemistry);
        let mut duplex = None;
        let tm = match self.config.tm_model {
            TmModel::NearestNeighbor => DuplexThermo::new(primer, tm_chemistry).map(|d| {
                duplex = quality.is_none().then_some(d);
                d.tm_c()
            }),
            model => primer_tm_c(primer, tm_chemistry, model),
        };
        let tm = match tm {
            Ok(tm) => tm,
            Err(PrimerError::NonFinite { .. }) => reject!(tm),
            Err(other) => return Err(other),
        };
        let bounds = self.config.tm_c;
        if !(bounds.min..=bounds.max).contains(&tm) {
            reject!(tm);
        }
        // Template position of the 3' base.
        let three_prime = match side {
            Side::Left => range.end - 1,
            Side::Right => range.start,
        };
        if let Some(mask) = self.mask {
            let strand = match side {
                Side::Left => &mask.forward,
                Side::Right => &mask.reverse,
            };
            if strand.get(three_prime).copied().unwrap_or(false) {
                reject!(masked);
            }
        }
        if let Some(snps) = self.snps {
            let n = self.settings.snp_three_prime_bases.min(len);
            let near = match side {
                Side::Left => range.end - n..range.end,
                Side::Right => range.start..range.start + n,
            };
            if snps.overlaps(near) {
                reject!(snp);
            }
        }
        if let Some(limit) = self.settings.min_end_stability_dg {
            let tail = &primer[len.saturating_sub(5)..];
            if nearest_neighbor(tail)?.delta_g(T37_KELVIN) < limit {
                reject!(end_stability);
            }
        }
        // What the quality rules add to the penalty.
        let mut flaws = 0.0;
        if let Some(q) = quality {
            let own = complementarity(primer, primer);
            if own.any > q.max_self_any || own.end > q.max_self_end {
                reject!(self_complementarity);
            }
            flaws = q.end_gc_weight * end_gc.saturating_sub(2) as f64
                + q.self_any_weight * own.any.saturating_sub(2) as f64
                + q.self_end_weight * own.end as f64;
        }
        if self.settings.exhaustive_statistics {
            match self.structures(&mut worker.thal, primer)? {
                Structures::Hairpin => reject!(hairpin),
                Structures::Homodimer => reject!(homodimer),
                Structures::Clear => stats.ok += 1,
            }
        } else {
            stats.unchecked += 1;
        }

        let duplex = match duplex {
            Some(duplex) => duplex,
            None => DuplexThermo::new(primer, self.chemistry)?,
        };
        let dg_ta = duplex.delta_g_at(self.ta_c)?;
        let distance = match (quality, self.settings.objective) {
            (None, Objective::DeltaGAtTa) => (dg_ta - self.ideal_dg_ta).abs(),
            _ => (tm - bounds.opt).abs(),
        };
        let gc_weight = quality.map_or(self.settings.gc_weight, |q| q.gc_weight);
        let penalty = distance
            + self.settings.length_weight * len.abs_diff(self.config.primer_len.opt) as f64
            + gc_weight * (gc_percent - self.config.opt_gc_percent).abs()
            + flaws;
        Ok(Some(Candidate {
            start: range.start as u32,
            len: len as u8,
            tm_c: tm as f32,
            gc_percent: gc_percent as f32,
            dg_ta: dg_ta as f32,
            penalty: penalty as f32,
            sequence_id: 0,
        }))
    }
}

pub(crate) fn merge_stats(total: &mut OligoStats, part: &OligoStats) {
    total.add(part);
}
