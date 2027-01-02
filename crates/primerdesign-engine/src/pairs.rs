//! The design run: candidates, spatial pair search, duplex checks, selection.

use std::collections::{BinaryHeap, HashMap, HashSet};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};

use primerdesign_core::{
    Base, Chemistry, DesignConfig, Junction, JunctionMode, JunctionRule, NormalizedTarget,
    PrimerError, Result, SeqTarget, Warning,
};
use primerdesign_dp::{AlignMode, DimerScoringMode, EnergyModel};
use primerdesign_masker::{Amplicon, Genome, Mask, Progress, Site, SnpSet, SpecificityChecker};
use rayon::prelude::*;

use crate::cache::{CompactPairEval, PairCache};
use crate::candidate::{
    Candidate, Context, OligoStats, Pass, Side, Structures, Worker, end_can_break, ideal_dg_ta,
    merge_stats, primer_into, spans,
};
use crate::library::{self, MisprimingLibrary};
use crate::probe::{Probe, Probes};
use crate::quality::complementarity;
use crate::select::{Conflict, select_pairs, select_within};
use crate::settings::{EngineSettings, HairpinLimit};

/// Work spent on one early-stop test, see `select_within`.
const STOP_TEST_BUDGET: u64 = 300_000;

/// Pairs that do not clash at their 3' ends.
struct Greedy {
    distance: usize,
    ends: Vec<(usize, usize)>,
}

impl Greedy {
    fn takes(&self, (left, right): (usize, usize)) -> bool {
        self.ends
            .iter()
            .all(|&(l, r)| left.abs_diff(l) >= self.distance && right.abs_diff(r) >= self.distance)
    }

    fn push(&mut self, ends: (usize, usize)) {
        self.ends.push(ends);
    }
}

/// What the last early-stop test found.
#[derive(Default)]
struct EarlyStop {
    /// Penalty of a proven best selection among the pairs seen then.
    chosen: Option<f64>,
    /// Pool size that warrants a new selection.
    retry_at: usize,
    /// Penalty of the best 0, 1, ... compatible pairs of the pool, fewer than
    /// asked for, and the pool size then. `None` if not proven.
    rest: Option<Vec<f64>>,
    rest_at: usize,
}

/// Longest template accepted: candidates of every position are kept in memory.
const MAX_TEMPLATE: usize = 1_000_000;
/// Pairs checked in parallel before looking at how many are valid.
const BATCH: usize = 256;
/// Largest number of pairs ranked at once (16 bytes each, per worker chunk).
const MAX_RANKED: usize = 1 << 18;
/// First number of pairs ranked, and first number examined, by the lazy search:
/// the answer is usually within a few dozen pairs.
const LAZY_RANKED: usize = 256;
const LAZY_BATCH: usize = 8;
/// Largest batch with a reference genome, whose scan dwarfs the other checks.
const GENOME_BATCH: usize = 16;
/// The same where products already known reject almost every pair.
const GENOME_SIFTED_BATCH: usize = 2048;
/// Places with unintended products remembered: enough for the pseudogenes of a
/// gene, and scanned in well under a millisecond per primer.
const MAX_HOTSPOTS: usize = 512;
/// Products looked for with one pair; as many rule it out. Room for those in
/// every splice variant of a gene.
const MAX_PRODUCTS: usize = 4096;
/// Forward primers ranked between two tests of the bound.
const CHUNK: usize = 512;

/// Optional knowledge about the template and the genome.
#[derive(Default, Clone, Copy)]
pub struct Sites<'a> {
    /// K-mer masking of this template.
    pub mask: Option<&'a Mask>,
    /// Variants of this template.
    pub snps: Option<&'a SnpSet>,
    /// Off-target search.
    pub specificity: Option<&'a dyn SpecificityChecker>,
    /// Sequences that primers and probes must not resemble.
    pub library: Option<&'a MisprimingLibrary>,
    /// Reference in which a pair must amplify nothing unintended: a genome,
    /// transcripts ([`Genome::read_transcripts`]) or both. Primers must then
    /// be 6 to 64 nt long.
    pub genome: Option<&'a Genome>,
}

/// A designed pair.
#[derive(Debug, Clone, PartialEq)]
pub struct PrimerPair {
    /// Forward primer.
    pub left: Candidate,
    /// Reverse primer.
    pub right: Candidate,
    /// Forward primer, 5'→3'.
    pub left_sequence: String,
    /// Reverse primer, 5'→3'.
    pub right_sequence: String,
    /// Amplicon length.
    pub product_size: usize,
    /// Recommended annealing temperature in °C.
    pub ta_c: f64,
    /// ΔG of the most stable duplex between the two, 0 if none.
    pub cross_dimer_dg: f64,
    /// Total penalty; lower is better. The probe does not add to it.
    pub penalty: f64,
    /// Probe inside the amplicon, if one was asked for.
    pub probe: Option<Probe>,
    /// Whether the reference genome or a transcript holds the intended
    /// amplicon, both primers matching exactly; `None` without a reference.
    pub in_reference: Option<bool>,
    /// The junctions of the template that the pair covers or encloses.
    pub junctions: Vec<JunctionUse>,
}

/// One exon junction that a pair makes use of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct JunctionUse {
    /// The junction.
    pub junction: Junction,
    /// How the pair uses it.
    pub by: JunctionSite,
}

/// Where a junction lies in an amplicon. A primer covers it as the junction
/// rule asks, or as [`JunctionRule::new`] would without one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JunctionSite {
    /// Covered by the forward primer.
    Left,
    /// Covered by the reverse primer.
    Right,
    /// Between the two primers.
    Between,
}

/// What happened to pairs. With `exhaustive_statistics`, geometry and Tm
/// difference are counted over every combination; otherwise only over those
/// the search reached. The other counts cover what was examined, best first.
/// With a junction rule of mode [`JunctionMode::Span`], two primers that both
/// span no junction are never combined, and are not counted anywhere.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PairStats {
    /// Left/right combinations in an accepted product size range.
    pub considered: u64,
    /// Primers overlap, or the amplicon misses a target or every intron.
    pub geometry: u64,
    /// No long enough intron between the primers ([`JunctionMode::Intron`]).
    pub junction: u64,
    /// Tm difference too large.
    pub tm_difference: u64,
    /// Examined pairs rejected for a duplex between the primers.
    pub heterodimer: u64,
    /// Examined primers (distinct sequences, not pairs) with too many binding
    /// sites. Their pairs are dropped.
    pub unspecific_primers: u64,
    /// Examined pairs rejected for an unintended amplicon in the reference
    /// genome.
    pub off_target: u64,
    /// Pairs whose amplicon holds no acceptable probe.
    pub no_probe: u64,
    /// Examined primers (distinct sequences) rejected by the mispriming
    /// library.
    pub library_primers: u64,
    /// Examined pairs that passed every constraint.
    pub ok: u64,
}

/// Outcome of a run.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct DesignResult {
    /// Chosen pairs, best first.
    pub pairs: Vec<PrimerPair>,
    /// Forward primers.
    pub left_stats: OligoStats,
    /// Reverse primers.
    pub right_stats: OligoStats,
    /// Pairs.
    pub pair_stats: PairStats,
    /// Non-fatal findings about the template.
    pub warnings: Vec<Warning>,
    /// `false` if the selection gave up proving it chose the best set, or
    /// returned fewer pairs than asked from a full pool: a larger
    /// `pool_size` may then find more.
    pub selection_optimal: bool,
    /// Annealing temperature the primers were scored at.
    pub design_ta_c: f64,
}

/// A validated, immutable design setup, usable from many threads.
#[derive(Debug, Clone)]
pub struct Designer {
    config: DesignConfig,
    chemistry: Chemistry,
    settings: EngineSettings,
    model: EnergyModel,
    hairpin_model: Option<EnergyModel>,
    design_ta_c: f64,
    ideal_dg_ta: f64,
}

/// A pair in the order it is examined: penalty, then position.
#[derive(Debug, Clone, Copy)]
struct Ranked {
    penalty: f64,
    left: u32,
    right: u32,
}

impl Ord for Ranked {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.penalty
            .total_cmp(&other.penalty)
            .then(self.left.cmp(&other.left))
            .then(self.right.cmp(&other.right))
    }
}
impl PartialOrd for Ranked {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for Ranked {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for Ranked {}

/// Keeps the `capacity` smallest items; remembers whether any was dropped.
struct Smallest {
    heap: BinaryHeap<Ranked>,
    capacity: usize,
    dropped: bool,
}

impl Smallest {
    fn new(capacity: usize) -> Self {
        Self {
            heap: BinaryHeap::new(),
            capacity,
            dropped: false,
        }
    }

    fn push(&mut self, item: Ranked) {
        if self.heap.len() < self.capacity {
            self.heap.push(item);
            return;
        }
        self.dropped = true;
        if self.heap.peek().is_some_and(|&worst| item < worst) {
            self.heap.pop();
            self.heap.push(item);
        }
    }

    fn merge(mut self, other: Self) -> Self {
        for item in other.heap {
            self.push(item);
        }
        self.dropped |= other.dropped;
        self
    }
}

impl PairStats {
    fn add(mut self, o: Self) -> Self {
        self.considered += o.considered;
        self.geometry += o.geometry;
        self.junction += o.junction;
        self.tm_difference += o.tm_difference;
        self.no_probe += o.no_probe;
        self
    }
}

/// Sorted, merged copy of intervals sorted by start.
fn merged(sorted: &[Range<usize>]) -> Vec<Range<usize>> {
    let mut out: Vec<Range<usize>> = Vec::with_capacity(sorted.len());
    for r in sorted {
        match out.last_mut() {
            Some(last) if r.start <= last.end => last.end = last.end.max(r.end),
            _ => out.push(r.clone()),
        }
    }
    out
}

/// What the inside of an amplicon must hold, in a form that is cheap to test.
struct Annotations {
    /// Smallest interval holding all targets.
    targets: Option<Range<usize>>,
    /// Intron starts, sorted, and the smallest end from each one onwards.
    intron_starts: Vec<usize>,
    smallest_end: Vec<usize>,
    /// With [`JunctionMode::Intron`], the junctions whose intron is long
    /// enough, sorted.
    long_introns: Option<Vec<usize>>,
}

/// Junctions of `target` whose intron has at least `rule.min_intron` bp.
fn long_introns(target: &NormalizedTarget, rule: &JunctionRule) -> Vec<usize> {
    let long = |j: &&Junction| j.intron_len.is_some_and(|l| l >= rule.min_intron);
    target
        .junctions
        .iter()
        .filter(long)
        .map(|j| j.position)
        .collect()
}

impl Annotations {
    fn new(target: &NormalizedTarget, rule: Option<JunctionRule>) -> Self {
        let first = target.targets.iter().map(|t| t.start).min();
        let last = target.targets.iter().map(|t| t.end).max();
        let mut smallest_end: Vec<usize> = target.introns.iter().map(|r| r.end).collect();
        for i in (1..smallest_end.len()).rev() {
            smallest_end[i - 1] = smallest_end[i - 1].min(smallest_end[i]);
        }
        Self {
            targets: first.zip(last).map(|(a, b)| a..b),
            intron_starts: target.introns.iter().map(|r| r.start).collect(),
            smallest_end,
            long_introns: rule
                .filter(|r| r.mode == JunctionMode::Intron)
                .map(|r| long_introns(target, &r)),
        }
    }

    /// Whether a long enough intron lies in `from..=to`, if one is asked for.
    fn intron_between(&self, from: usize, to: usize) -> bool {
        self.long_introns.as_ref().is_none_or(|list| {
            let first = list.partition_point(|&j| j < from);
            list.get(first).is_some_and(|&j| j <= to)
        })
    }

    /// All targets and, if there are introns, at least one of them.
    fn spanned_by(&self, from: usize, to: usize) -> bool {
        let targets = self
            .targets
            .as_ref()
            .is_none_or(|t| from <= t.start && t.end <= to);
        let first = self.intron_starts.partition_point(|&s| s < from);
        let intron = self.intron_starts.is_empty()
            || self.smallest_end.get(first).is_some_and(|&end| end <= to);
        targets && intron
    }
}

/// Whether `products` of a pair, intended to be `size` long, rule it out. On
/// the chromosomes there may be one exact product at most. Transcripts may hold
/// any number of one gene's, if one of them is exact and `size` long. Both are
/// certain however many more there are, but for the last condition, which only
/// counts once `complete`: every product in the transcripts is listed. The
/// chromosomal product must also have `shortest` bp; `None` allows none.
fn ruled_out(products: &[Amplicon], size: usize, shortest: Option<u64>, complete: bool) -> bool {
    let mut chromosomal = products.iter().filter(|p| p.gene.is_none());
    let allowed = |p: &Amplicon| p.perfect && shortest.is_some_and(|s| p.end - p.start >= s);
    let one_exact = chromosomal.next().is_none_or(allowed) && chromosomal.next().is_none();
    let mut transcribed = products.iter().filter(|p| p.gene.is_some()).peekable();
    let Some(gene) = transcribed.peek().map(|p| p.gene) else {
        return !one_exact || products.len() >= MAX_PRODUCTS;
    };
    let intended = |p: &Amplicon| p.perfect && p.end - p.start == size as u64;
    !one_exact
        || products.len() >= MAX_PRODUCTS
        || transcribed.clone().any(|p| p.gene != gene)
        || (complete && !transcribed.any(intended))
}

/// Whether the complete list of `products` holds the intended amplicon, `size`
/// long, or `None` if the pair is ruled out.
fn intended(products: &[Amplicon], size: usize, shortest: Option<u64>) -> Option<bool> {
    (!ruled_out(products, size, shortest, true)).then_some(!products.is_empty())
}

/// Adds `products` to the `places` remembered, as far as there is room.
fn remember(places: &mut Vec<Amplicon>, products: Vec<Amplicon>) {
    let room = MAX_HOTSPOTS.saturating_sub(places.len());
    places.extend(products.into_iter().take(room));
}

/// Which primers are specific, by sequence identifier: left and right.
type Specific = [HashMap<u32, bool>; 2];

/// Sites in the reference genome by sequence identifier, left and right, as far
/// as each primer was searched for.
type GenomeSites = [HashMap<u32, Progress>; 2];

struct Run<'a> {
    annotations: Annotations,
    designer: &'a Designer,
    context: Context<'a>,
    lefts: Vec<Candidate>,
    /// Sorted by end, that is by the 5' position of the reverse primer.
    rights: Vec<Candidate>,
    /// Indices of all `rights`, and of those that span a junction, in order.
    every_right: Vec<u32>,
    spanning_rights: Vec<u32>,
    cancel: Option<&'a AtomicBool>,
    /// Forward primers by penalty, the order in which they are ranked.
    order: Vec<u32>,
    /// Smallest penalty of a reverse primer.
    least_right: f64,
    /// Structure checks done so far, left and right.
    checked: [Vec<Option<Structures>>; 2],
    probes: Option<Probes>,
}

/// What is already known about the possible probes.
struct ProbeChecks {
    /// Whether each window passed the checks that do not depend on the pair.
    sound: Vec<Option<bool>>,
    worker: Worker,
}

fn check_cancel(cancel: Option<&AtomicBool>) -> Result<()> {
    if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
        return Err(PrimerError::Cancelled);
    }
    Ok(())
}

impl Designer {
    /// Validates configuration, chemistry and settings, and applies the
    /// polymerase's salts to the chemistry.
    pub fn new(
        config: &DesignConfig,
        chemistry: &Chemistry,
        settings: &EngineSettings,
    ) -> Result<Self> {
        config.validate()?;
        settings.validate()?;
        if config.primer_len.max > u8::MAX as usize {
            return Err(PrimerError::InvalidParameter {
                name: "primer_len",
                reason: "at most 255 nt".into(),
            });
        }
        let chemistry = config.polymerase.apply(chemistry)?;
        let design_ta_c = config
            .polymerase
            .annealing_temperature_c(config.tm_c.opt, config.primer_len.opt)?;
        let model = EnergyModel::new(&chemistry, settings.dimer_mode.mode(design_ta_c))?;
        let ideal_dg_ta = ideal_dg_ta(config, &chemistry, design_ta_c);
        let hairpin_temp_c = match settings.hairpin_limit {
            HairpinLimit::Annealing => Some(design_ta_c),
            HairpinLimit::Celsius(temp_c) => Some(temp_c),
            HairpinLimit::Off => None,
        };
        let hairpin_model = hairpin_temp_c
            .map(|temp_c| {
                EnergyModel::new(&chemistry, DimerScoringMode::ReactionConditions { temp_c })
            })
            .transpose()?;
        Ok(Self {
            config: config.clone(),
            chemistry,
            settings: settings.clone(),
            model,
            hairpin_model,
            design_ta_c,
            ideal_dg_ta,
        })
    }

    /// Designs primer pairs for one template, on rayon's current thread pool. The inputs are validated before
    /// anything else and are not modified. Setting `cancel` stops the run with
    /// [`PrimerError::Cancelled`].
    pub fn design(
        &self,
        target: &SeqTarget,
        sites: Sites<'_>,
        cancel: Option<&AtomicBool>,
    ) -> Result<DesignResult> {
        if target.sequence.len() > MAX_TEMPLATE {
            return Err(PrimerError::SequenceTooLong {
                len: target.sequence.len(),
                max: MAX_TEMPLATE,
            });
        }
        // Refused up front, not only once the search reaches a long oligo.
        let longest = self
            .config
            .probe
            .as_ref()
            .map_or(0, |p| p.len.max)
            .max(self.config.primer_len.max);
        if sites.library.is_some() && longest > library::MAX_OLIGO {
            return Err(PrimerError::InvalidParameter {
                name: "mispriming_library",
                reason: format!(
                    "primers and probes may have at most {} nt with a library",
                    library::MAX_OLIGO
                ),
            });
        }
        let lengths = &self.config.primer_len;
        if sites.genome.is_some() && (lengths.min < 6 || lengths.max > 64) {
            return Err(PrimerError::InvalidParameter {
                name: "primer_len",
                reason: "must be within 6..=64 with a reference genome".into(),
            });
        }
        let normalized = target.normalize(&self.config)?;
        let template: Vec<Base> = normalized
            .sequence
            .codes()
            .iter()
            .map(|c| c.concrete().unwrap_or(Base::N))
            .collect();
        if let Some(mask) = sites.mask {
            if mask.forward.len() != template.len() || mask.reverse.len() != template.len() {
                return Err(PrimerError::InvalidParameter {
                    name: "mask",
                    reason: "was not computed for this template".into(),
                });
            }
        }
        if sites
            .snps
            .is_some_and(|s| !s.is_empty() && s.sequence_len() != template.len())
        {
            return Err(PrimerError::InvalidParameter {
                name: "snps",
                reason: "were not validated for this template".into(),
            });
        }
        let introns = merged(&normalized.introns);
        let context = Context {
            template: &template,
            target: &normalized,
            introns: &introns,
            config: &self.config,
            settings: &self.settings,
            chemistry: &self.chemistry,
            model: &self.model,
            hairpin_model: self.hairpin_model.as_ref(),
            mask: sites.mask,
            snps: sites.snps,
            ta_c: self.design_ta_c,
            ideal_dg_ta: self.ideal_dg_ta,
        };
        let mut result = DesignResult {
            warnings: normalized.warnings.clone(),
            selection_optimal: true,
            design_ta_c: self.design_ta_c,
            ..DesignResult::default()
        };

        let [(lefts, left_stats), (mut rights, right_stats)] = both_strands(&context, cancel)?;
        rights.sort_by_key(|c| (c.range().end, c.start));
        result.left_stats = left_stats;
        result.right_stats = right_stats;

        let mut order: Vec<u32> = (0..lefts.len() as u32).collect();
        order.sort_by(|&a, &b| {
            let penalty = |i: u32| lefts[i as usize].penalty;
            penalty(a).total_cmp(&penalty(b)).then(a.cmp(&b))
        });
        let least_right = rights
            .iter()
            .map(|c| f64::from(c.penalty))
            .fold(f64::INFINITY, f64::min);
        let probes = match &self.config.probe {
            Some(config) => {
                let mut chemistry = self.chemistry.clone();
                chemistry.dna_nm = config.dna_nm.unwrap_or(chemistry.dna_nm);
                chemistry.validate()?;
                // The quality rules judge the probe's Tm where the primers',
                // keeping the ratio of the two concentrations.
                if let Some(q) = &self.settings.quality {
                    let ratio = chemistry.dna_nm / self.chemistry.dna_nm;
                    chemistry = q.tm_chemistry.clone();
                    chemistry.dna_nm *= ratio;
                    chemistry.validate()?;
                }
                let found = Probes::scan(&context, config, &chemistry, || check_cancel(cancel))?;
                Some(found)
            }
            None => None,
        };
        // Exhaustive runs have already dropped the primers that fail.
        let done = self
            .settings
            .exhaustive_statistics
            .then_some(Structures::Clear);
        let checked = [vec![done; lefts.len()], vec![done; rights.len()]];
        let every_right: Vec<u32> = (0..rights.len() as u32).collect();
        let spanning_rights = self.config.junction_rule.map_or_else(Vec::new, |rule| {
            let spanning =
                |&i: &u32| spans(&rule, &normalized, &rights[i as usize].range(), Side::Right);
            every_right.iter().copied().filter(spanning).collect()
        });
        let mut run = Run {
            every_right,
            spanning_rights,
            order,
            least_right,
            checked,
            probes,
            annotations: Annotations::new(&normalized, self.config.junction_rule),
            designer: self,
            context,
            lefts,
            rights,
            cancel,
        };
        run.assign_sequence_ids();
        let pool = run.pool(
            sites.specificity,
            sites.library,
            sites.genome,
            &mut result.pair_stats,
        )?;
        if !self.settings.exhaustive_statistics {
            let stats = [&mut result.left_stats, &mut result.right_stats];
            for (stats, checked) in stats.into_iter().zip(&run.checked) {
                for outcome in checked.iter().flatten() {
                    stats.unchecked -= 1;
                    match outcome {
                        Structures::Clear => stats.ok += 1,
                        Structures::Hairpin => stats.hairpin += 1,
                        Structures::Homodimer => stats.homodimer += 1,
                    }
                }
            }
        }

        let selection = select_pairs(
            &conflicts(&pool),
            self.settings.num_return,
            self.settings.min_three_prime_distance,
        );
        // A pool that was extended holds more than `pool_size`.
        let starved = pool.len() >= self.settings.pool_size
            && selection.chosen.len() < self.settings.num_return;
        result.selection_optimal = selection.optimal && !starved;
        result.pairs = selection
            .chosen
            .iter()
            .filter_map(|&i| pool.get(i).cloned())
            .collect();
        Ok(result)
    }
}

/// The 3' ends and penalties that the selection works on.
fn conflicts(pool: &[PrimerPair]) -> Vec<Conflict> {
    pool.iter()
        .map(|p| Conflict {
            left: p.left.range().end - 1,
            right: p.right.start as usize,
            penalty: p.penalty,
        })
        .collect()
}

/// The candidates of both strands. A junction rule leaves out the windows that
/// no pair could use.
fn both_strands(
    context: &Context<'_>,
    cancel: Option<&AtomicBool>,
) -> Result<[(Vec<Candidate>, OligoStats); 2]> {
    let both = |left: Pass<'_>, right: Pass<'_>| -> Result<_> {
        Ok([
            candidates(context, Side::Left, left, cancel)?,
            candidates(context, Side::Right, right, cancel)?,
        ])
    };
    let Some(rule) = context.config.junction_rule else {
        return both(Pass::All, Pass::All);
    };
    if rule.mode == JunctionMode::Intron {
        let anchors = long_introns(context.target, &rule);
        let pass = Pass::Reaching {
            anchors: &anchors,
            second: false,
        };
        return both(pass, pass);
    }
    // The primers that span first; then those that can pair with one of them.
    let [mut left, mut right] = both(Pass::Spanning, Pass::Spanning)?;
    let mut starts: Vec<usize> = right.0.iter().map(|c| c.range().start).collect();
    let mut ends: Vec<usize> = left.0.iter().map(|c| c.range().end).collect();
    starts.sort_unstable();
    ends.sort_unstable();
    let rest = both(
        Pass::Reaching {
            anchors: &starts,
            second: true,
        },
        Pass::Reaching {
            anchors: &ends,
            second: true,
        },
    )?;
    for (all, (mut found, stats)) in [&mut left, &mut right].into_iter().zip(rest) {
        all.0.append(&mut found);
        all.0.sort_unstable_by_key(|c| (c.start, c.len));
        merge_stats(&mut all.1, &stats);
    }
    Ok([left, right])
}

fn candidates(
    context: &Context<'_>,
    side: Side,
    pass: Pass<'_>,
    cancel: Option<&AtomicBool>,
) -> Result<(Vec<Candidate>, OligoStats)> {
    let included = context.target.included.clone();
    // Indexed, so the collected order does not depend on scheduling.
    let parts: Vec<(Vec<Candidate>, OligoStats)> = included
        .into_par_iter()
        .map_init(Worker::default, |worker, start| {
            check_cancel(cancel)?;
            context.at(worker, start, side, pass)
        })
        .collect::<Result<_>>()?;
    let mut stats = OligoStats::default();
    let mut found = Vec::new();
    for (mut part, part_stats) in parts {
        found.append(&mut part);
        merge_stats(&mut stats, &part_stats);
    }
    Ok((found, stats))
}

impl Run<'_> {
    /// Equal primers get equal identifiers, for the cache.
    fn assign_sequence_ids(&mut self) {
        let template = self.context.template;
        let mut buffer = Vec::new();
        for (list, side) in [
            (&mut self.lefts, Side::Left),
            (&mut self.rights, Side::Right),
        ] {
            // Up to 31 nt fit in one word: no allocation per primer.
            let mut short: hashbrown::HashMap<u64, u32> = hashbrown::HashMap::new();
            let mut long: HashMap<Vec<Base>, u32> = HashMap::new();
            let mut next = 0;
            for candidate in list.iter_mut() {
                primer_into(template, candidate.range(), side, &mut buffer);
                let id = if buffer.len() <= 31 {
                    // The leading 1 keeps lengths apart.
                    let key = buffer.iter().fold(1_u64, |k, &b| (k << 2) | b as u64);
                    *short.entry(key).or_insert(next)
                } else {
                    *long.entry(buffer.clone()).or_insert(next)
                };
                next += u32::from(id == next);
                candidate.sequence_id = id;
            }
        }
    }

    /// Calls `visit` for every right primer whose product with `left` has an
    /// accepted size, with the index of the first range that holds it. With
    /// [`JunctionMode::Span`] a left primer that spans no junction only sees
    /// the right ones that do.
    fn partners(&self, left: &Candidate, mut visit: impl FnMut(usize, &Candidate, usize)) {
        let ranges = &self.designer.config.product_size_ranges;
        let start = left.start as usize;
        let alone = self.designer.config.junction_rule.is_none_or(|rule| {
            rule.mode != JunctionMode::Span
                || spans(&rule, self.context.target, &left.range(), Side::Left)
        });
        let list = if alone {
            &self.every_right
        } else {
            &self.spanning_rights
        };
        for (priority, range) in ranges.iter().enumerate() {
            let low = start.saturating_add(*range.start());
            let high = start.saturating_add(*range.end());
            let first = list.partition_point(|&i| self.rights[i as usize].range().end < low);
            for &index in &list[first..] {
                let (index, right) = (index as usize, &self.rights[index as usize]);
                let end = right.range().end;
                if end > high {
                    break;
                }
                let size = end - start;
                // A size already covered by an earlier range is not repeated.
                if !ranges[..priority].iter().any(|r| r.contains(&size)) {
                    visit(index, right, priority);
                }
            }
        }
    }

    /// The `capacity` best pairs ranked after `floor`, by cheap criteria,
    /// leaving out primers already known to bind in too many places.
    fn ranked(
        &self,
        floor: Option<Ranked>,
        capacity: usize,
        known: &Specific,
        topping: Option<&Greedy>,
    ) -> Result<(Smallest, PairStats)> {
        let settings = &self.designer.settings;
        let empty = || (Smallest::new(capacity), PairStats::default());
        let scan = |(mut best, mut stats): (Smallest, PairStats), l: u32| {
            if check_cancel(self.cancel).is_err() {
                return (best, stats);
            }
            let left = &self.lefts[l as usize];
            if self.checked[0][l as usize].is_some_and(|s| s != Structures::Clear) {
                return (best, stats);
            }
            self.partners(left, |r, right, priority| {
                stats.considered += 1;
                let inner = left.range().end..right.start as usize;
                if inner.start > inner.end || !self.annotations.spanned_by(inner.start, inner.end) {
                    stats.geometry += 1;
                    return;
                }
                if !self.annotations.intron_between(inner.start, inner.end) {
                    stats.junction += 1;
                    return;
                }
                let tm_difference = f64::from((left.tm_c - right.tm_c).abs());
                if tm_difference > settings.max_tm_difference {
                    stats.tm_difference += 1;
                    return;
                }
                if self
                    .probes
                    .as_ref()
                    .is_some_and(|p| !p.any_within(inner.start, inner.end))
                {
                    stats.no_probe += 1;
                    return;
                }
                let item = Ranked {
                    penalty: f64::from(left.penalty)
                        + f64::from(right.penalty)
                        + settings.tm_difference_weight * tm_difference
                        + settings.range_priority_penalty * priority as f64,
                    left: l,
                    right: r as u32,
                };
                if floor.is_none_or(|f| item > f)
                    && self.checked[1][r].is_none_or(|s| s == Structures::Clear)
                    && known[0].get(&left.sequence_id) != Some(&false)
                    && known[1].get(&right.sequence_id) != Some(&false)
                    && topping.is_none_or(|g| g.takes(self.ends(item)))
                {
                    best.push(item);
                }
            });
            (best, stats)
        };
        let join =
            |a: (Smallest, PairStats), b: (Smallest, PairStats)| (a.0.merge(b.0), a.1.add(b.1));
        let mut total = empty();
        for chunk in self.order.chunks(CHUNK) {
            // Forward primers come by penalty and a pair costs at least the sum
            // of its two: past the worst pair kept, nothing can enter.
            if !settings.exhaustive_statistics
                && total.0.heap.len() == capacity
                && total.0.heap.peek().is_some_and(|worst| {
                    f64::from(self.lefts[chunk[0] as usize].penalty) + self.least_right
                        > worst.penalty
                })
            {
                total.0.dropped = true;
                break;
            }
            let part = chunk
                .par_iter()
                .with_min_len(64)
                .fold(empty, |acc, &l| scan(acc, l))
                .reduce(empty, join);
            total = join(total, part);
        }
        check_cancel(self.cancel)?;
        Ok(total)
    }

    /// Computes, in parallel, the structures of the primers in `batch` that
    /// have not been looked at yet.
    fn check_structures(&mut self, batch: &[Ranked]) -> Result<()> {
        for (index, side) in [Side::Left, Side::Right].into_iter().enumerate() {
            let mut new: Vec<usize> = batch
                .iter()
                .map(|p| [p.left, p.right][index] as usize)
                .filter(|&i| self.checked[index][i].is_none())
                .collect();
            new.sort_unstable();
            new.dedup();
            let list = match side {
                Side::Left => &self.lefts,
                Side::Right => &self.rights,
            };
            let outcomes: Vec<Structures> = new
                .par_iter()
                .map_init(Worker::default, |worker, &i| {
                    check_cancel(self.cancel)?;
                    let mut primer = Vec::new();
                    primer_into(self.context.template, list[i].range(), side, &mut primer);
                    self.context.structures(&mut worker.thal, &primer)
                })
                .collect::<Result<_>>()?;
            for (i, outcome) in new.into_iter().zip(outcomes) {
                self.checked[index][i] = Some(outcome);
            }
        }
        Ok(())
    }

    /// Whether no pair still unexamined, all of penalty `next` or more, can
    /// change the selection made from `pool`.
    ///
    /// The selection is costly, so it is not repeated for every batch: a bound
    /// found once stays valid as the pool grows, and the pool must grow by half
    /// first; a selection that could not be proven best is never retried.
    /// With `dear` pairs, those that cost a genome scan, every growth of the
    /// pool warrants a new selection and the bound is sharper.
    fn settled(&self, pool: &[PrimerPair], next: f64, dear: bool, stop: &mut EarlyStop) -> bool {
        let settings = &self.designer.settings;
        let count = settings.num_return;
        if pool.len() >= count && pool.len() >= stop.retry_at {
            // An early stop is only worth a small search.
            let selection = select_within(
                &conflicts(pool),
                count,
                settings.min_three_prime_distance,
                STOP_TEST_BUDGET,
            );
            let full = selection.chosen.len() >= count;
            if selection.optimal && full {
                let chosen: f64 = selection.chosen.iter().map(|&i| pool[i].penalty).sum();
                stop.chosen = Some(chosen);
            }
            // Half as many pairs again before the next try: the tries must not
            // cost more than what they save.
            stop.retry_at = match (selection.optimal, dear) {
                (true, true) => pool.len() + 1,
                (false, false) => usize::MAX,
                _ => pool.len() + pool.len() / 2 + 1,
            };
        }
        // A set with a later pair costs at least that pair and the cheapest
        // rest.
        let Some(chosen) = stop.chosen else {
            return false;
        };
        if chosen < next + self.cheapest_rest(pool, next) {
            return true;
        }
        if !dear {
            return false;
        }
        if stop.rest_at != pool.len() {
            stop.rest = self.best_of(pool);
            stop.rest_at = pool.len();
        }
        // The rest is some pairs of `pool` and, for the others, unseen ones.
        stop.rest.as_ref().is_some_and(|best| {
            let costs = best.iter().enumerate();
            let rest = costs
                .map(|(k, &sum)| sum + (count - 1 - k) as f64 * next)
                .fold(f64::INFINITY, f64::min);
            chosen < next + rest
        })
    }

    /// See `EarlyStop::rest`.
    fn best_of(&self, pool: &[PrimerPair]) -> Option<Vec<f64>> {
        let settings = &self.designer.settings;
        let items = conflicts(pool);
        let mut best = vec![0.0];
        for k in 1..settings.num_return {
            let found = select_within(
                &items,
                k,
                settings.min_three_prime_distance,
                STOP_TEST_BUDGET,
            );
            if !found.optimal {
                return None;
            }
            if found.chosen.len() < k {
                break;
            }
            best.push(found.chosen.iter().map(|&i| pool[i].penalty).sum());
        }
        Some(best)
    }

    /// Whether `num_return` compatible pairs can be taken from `pool`.
    fn fills(&self, pool: &[PrimerPair]) -> bool {
        let settings = &self.designer.settings;
        let found = select_within(
            &conflicts(pool),
            settings.num_return,
            settings.min_three_prime_distance,
            STOP_TEST_BUDGET,
        );
        found.chosen.len() >= settings.num_return
    }

    /// Least that `num_return - 1` compatible pairs can cost, taken from
    /// `pool` or from unseen pairs of penalty `next` or more. Their 3' ends
    /// fall in different stretches of the minimum distance on each strand, so
    /// they cost at least the cheapest pair of as many stretches.
    fn cheapest_rest(&self, pool: &[PrimerPair], next: f64) -> f64 {
        let settings = &self.designer.settings;
        let (need, width) = (settings.num_return - 1, settings.min_three_prime_distance);
        let ends = conflicts(pool);
        let side = |end: fn(&Conflict) -> usize| {
            // `pool` is in order of penalty: the first pair seen is cheapest.
            let mut seen = HashSet::new();
            let (mut found, mut sum) = (0, 0.0);
            for pair in &ends {
                if found < need && (width == 0 || seen.insert(end(pair) / width)) {
                    found += 1;
                    sum += pair.penalty.min(next);
                }
            }
            sum + (need - found) as f64 * next
        };
        side(|c| c.left).max(side(|c| c.right))
    }

    /// The 3' ends of a ranked pair.
    fn ends(&self, item: Ranked) -> (usize, usize) {
        (
            self.lefts[item.left as usize].range().end - 1,
            self.rights[item.right as usize].range().start,
        )
    }

    /// The compatible pairs of `pool`, taken cheapest first.
    fn greedy(&self, pool: &[PrimerPair]) -> Greedy {
        let mut greedy = Greedy {
            distance: self.designer.settings.min_three_prime_distance,
            ends: Vec::new(),
        };
        for pair in conflicts(pool) {
            let ends = (pair.left, pair.right);
            if greedy.ends.len() < self.designer.settings.num_return && greedy.takes(ends) {
                greedy.push(ends);
            }
        }
        greedy
    }

    fn duplex(&self, worker: &mut Worker, a: &[Base], b: &[Base]) -> Result<CompactPairEval> {
        let settings = &self.designer.settings;
        let model = &self.designer.model;
        if let Some(q) = &settings.quality {
            let (forward, back) = (complementarity(a, b), complementarity(b, a));
            if forward.any > q.max_cross_any || forward.end.max(back.end) > q.max_cross_end {
                // Rejected without the thermodynamics: its ΔG is never read.
                return Ok(CompactPairEval { dg: 0.0, flags: 4 });
            }
        }
        let any = worker.thal.dimer(model, a, b, AlignMode::Any)?;
        let dg = any.map_or(0.0, |d| d.dg);
        let mut flags = u32::from(dg < settings.min_dimer_dg);
        let ends = end_can_break(dg, settings.min_end_dimer_dg);
        for (x, y) in [(a, b), (b, a)].into_iter().take(if ends { 2 } else { 0 }) {
            let end = worker.thal.dimer(model, x, y, AlignMode::End3)?;
            if end.is_some_and(|d| d.dg < settings.min_end_dimer_dg) {
                flags |= 2;
            }
        }
        Ok(CompactPairEval {
            dg: dg as f32,
            flags,
        })
    }

    fn sequences(&self, item: Ranked) -> (Vec<Base>, Vec<Base>) {
        let template = self.context.template;
        let (mut a, mut b) = (Vec::new(), Vec::new());
        primer_into(
            template,
            self.lefts[item.left as usize].range(),
            Side::Left,
            &mut a,
        );
        primer_into(
            template,
            self.rights[item.right as usize].range(),
            Side::Right,
            &mut b,
        );
        (a, b)
    }

    /// Whether `primer` has no more binding sites than allowed, counting each
    /// reference position once.
    fn specific(&self, checker: &dyn SpecificityChecker, primer: &[Base]) -> Result<bool> {
        let allowed = self.designer.settings.max_binding_sites;
        // Twice the limit, as palindromes are listed on both strands.
        let found = checker.sites(primer, allowed.saturating_mul(2).saturating_add(1))?;
        let mut positions: Vec<(usize, usize)> = found
            .sites
            .iter()
            .map(|s| (s.sequence, s.position))
            .collect();
        positions.dedup();
        Ok(!found.truncated && positions.len() <= allowed)
    }

    /// Screens the primers of `batch` not yet looked up, in parallel, against
    /// the reference and the mispriming library.
    fn check_specificity(
        &self,
        checker: Option<&dyn SpecificityChecker>,
        library: Option<&MisprimingLibrary>,
        batch: &[Ranked],
        known: &mut Specific,
        stats: &mut PairStats,
    ) -> Result<()> {
        let sides = [Side::Left, Side::Right];
        for (side, known) in sides.into_iter().zip(known) {
            let mut queued = HashSet::new();
            let new: Vec<Candidate> = batch
                .iter()
                .map(|p| match side {
                    Side::Left => self.lefts[p.left as usize],
                    Side::Right => self.rights[p.right as usize],
                })
                .filter(|c| !known.contains_key(&c.sequence_id) && queued.insert(c.sequence_id))
                .collect();
            // (specific, resembles the library)
            let answers: Vec<(bool, bool)> = new
                .par_iter()
                .map(|c| {
                    check_cancel(self.cancel)?;
                    let mut primer = Vec::new();
                    primer_into(self.context.template, c.range(), side, &mut primer);
                    let resembles = match library {
                        Some(library) => library.rejects(&primer)?,
                        None => false,
                    };
                    let specific = match checker {
                        Some(checker) if !resembles => self.specific(checker, &primer)?,
                        _ => true,
                    };
                    Ok((specific, resembles))
                })
                .collect::<Result<_>>()?;
            for (candidate, (specific, resembles)) in new.iter().zip(answers) {
                stats.unspecific_primers += u64::from(!specific);
                stats.library_primers += u64::from(resembles);
                known.insert(candidate.sequence_id, specific && !resembles);
            }
        }
        Ok(())
    }

    /// Looks up in `genome` the primers of `pairs`, part by part, dropping a
    /// pair as soon as an unintended product is certain and a primer once no
    /// pair left needs it. Marks unspecific the primers with too many sites or
    /// which amplify on their own. Returns the pairs that amplify something
    /// else, whose products go to `places`.
    fn scan_genome(
        &self,
        genome: &Genome,
        pairs: &[Ranked],
        found: &mut GenomeSites,
        known: &mut Specific,
        places: &mut Vec<Amplicon>,
        stats: &mut PairStats,
    ) -> Result<HashSet<(u32, u32)>> {
        let settings = &self.designer.settings;
        let mut index = [HashMap::new(), HashMap::new()];
        // The side and identifier of each primer to look up.
        let mut wanted = Vec::new();
        let mut primers = Vec::new();
        let mut open = Vec::new();
        for &item in pairs {
            let (a, b) = self.sequences(item);
            let ids = [
                self.lefts[item.left as usize].sequence_id,
                self.rights[item.right as usize].sequence_id,
            ];
            let mut both = [0; 2];
            for (side, (id, primer)) in ids.into_iter().zip([a, b]).enumerate() {
                both[side] = *index[side].entry(id).or_insert_with(|| {
                    wanted.push((side, id));
                    primers.push(primer);
                    primers.len() - 1
                });
            }
            open.push((item, both));
        }
        let mut progress: Vec<Progress> = wanted
            .iter()
            .map(|(side, id)| found[*side].remove(id).unwrap_or_default())
            .collect();
        let mut failing = HashSet::new();
        let max = settings.max_off_target_size;
        let search = &settings.site_search;
        genome.sites_while(&primers, &mut progress, search, self.cancel, |progress| {
            for ((&(side, id), primer), one) in wanted.iter().zip(&primers).zip(progress) {
                let len = primer.len();
                if known[side].get(&id) != Some(&false)
                    && one
                        .sites()
                        .is_none_or(|s| !genome.amplicons(len, s, len, s, max, 1).is_empty())
                {
                    stats.unspecific_primers += 1;
                    known[side].insert(id, false);
                }
            }
            let mut needed = vec![false; progress.len()];
            open.retain(|&(item, both)| {
                if both
                    .iter()
                    .any(|&i| known[wanted[i].0].get(&wanted[i].1) == Some(&false))
                {
                    return false;
                }
                let [a, b] = both.map(|i| progress[i].sites().unwrap_or_default());
                let products = self.products(genome, item, a, b);
                let complete = both.iter().all(|&i| progress[i].has_all_transcript_sites());
                let size = self.size(item);
                if ruled_out(
                    &products,
                    size,
                    self.shortest_on_chromosomes(size),
                    complete,
                ) {
                    remember(places, products);
                    failing.insert((item.left, item.right));
                    return false;
                }
                for i in both {
                    needed[i] = true;
                }
                true
            });
            needed
        })?;
        for ((side, id), one) in wanted.into_iter().zip(progress) {
            found[side].insert(id, one);
        }
        Ok(failing)
    }

    /// The pairs of `pairs` that amplify something unintended within
    /// `hotspots`, a few stretches of the genome: no need to scan all of it.
    fn fail_within(&self, hotspots: &Genome, pairs: &[Ranked]) -> Result<HashSet<(u32, u32)>> {
        let primers: Vec<Vec<Base>> = pairs
            .iter()
            .flat_map(|&p| <[_; 2]>::from(self.sequences(p)))
            .collect();
        let sites = hotspots.sites(&primers, &self.designer.settings.site_search, self.cancel)?;
        let failing = pairs.iter().zip(sites.chunks_exact(2)).filter(|(p, s)| {
            s[0].as_ref().zip(s[1].as_ref()).is_none_or(|(a, b)| {
                let products = self.products(hotspots, **p, a, b);
                // Hotspots are not all the transcripts.
                let size = self.size(**p);
                ruled_out(&products, size, self.shortest_on_chromosomes(size), false)
            })
        });
        Ok(failing.map(|(p, _)| (p.left, p.right)).collect())
    }

    /// Length of the amplicon of `item` on the template.
    fn size(&self, item: Ranked) -> usize {
        let left = self.lefts[item.left as usize].start as usize;
        let right = self.rights[item.right as usize].range().end;
        right.saturating_sub(left)
    }

    /// Shortest product a pair of `size` may have on the chromosomes, where it
    /// may have one; `None` if it may have none. A junction rule is there to
    /// keep genomic DNA out: a spanning primer has no place on it, and across
    /// a long intron only the locus itself is harmless, not a processed
    /// pseudogene.
    fn shortest_on_chromosomes(&self, size: usize) -> Option<u64> {
        match self.designer.config.junction_rule {
            None => Some(0),
            Some(rule) => match rule.mode {
                JunctionMode::Span => None,
                JunctionMode::Intron => Some(size.saturating_add(rule.min_intron) as u64),
            },
        }
    }

    /// What the pair `item` amplifies in `genome` from the sites `a` and `b`.
    fn products(&self, genome: &Genome, item: Ranked, a: &[Site], b: &[Site]) -> Vec<Amplicon> {
        let left = self.lefts[item.left as usize].range();
        let right = self.rights[item.right as usize].range();
        // The intended product may be longer than the limit for the others.
        let max = (self.designer.settings.max_off_target_size).max(self.size(item));
        genome.amplicons(left.len(), a, right.len(), b, max, MAX_PRODUCTS)
    }

    /// Whether the intended amplicon of `item` is in the reference, or `None`
    /// if the pair would amplify something else too, which goes to `places`.
    fn amplifies_only_target(
        &self,
        genome: &Genome,
        item: Ranked,
        found: &GenomeSites,
        places: &mut Vec<Amplicon>,
    ) -> Option<bool> {
        let left = self.lefts[item.left as usize].sequence_id;
        let right = self.rights[item.right as usize].sequence_id;
        let complete = |p: &&Progress| p.is_complete();
        let a = found[0].get(&left).filter(complete)?.sites()?;
        let b = found[1].get(&right).filter(complete)?.sites()?;
        let products = self.products(genome, item, a, b);
        let size = self.size(item);
        let verdict = intended(&products, size, self.shortest_on_chromosomes(size));
        if verdict.is_none() {
            remember(places, products);
        }
        verdict
    }

    /// The best `pool_size` valid pairs, in order of penalty, followed, if those
    /// cannot supply `num_return` compatible ones, by the next ones that do.
    fn pool(
        &mut self,
        checker: Option<&dyn SpecificityChecker>,
        library: Option<&MisprimingLibrary>,
        genome: Option<&Genome>,
        stats: &mut PairStats,
    ) -> Result<Vec<PrimerPair>> {
        let settings = &self.designer.settings;
        let wanted = settings.pool_size;
        // Set once a full pool cannot supply the requested pairs: from then on
        // it only takes pairs that extend this set of compatible ones.
        let mut topping: Option<Greedy> = None;
        let lazy = !settings.exhaustive_statistics;
        let mut capacity = if lazy {
            settings.rank_batch.min(LAZY_RANKED)
        } else {
            settings.rank_batch
        };
        let mut largest = if genome.is_some() {
            GENOME_BATCH
        } else {
            BATCH
        };
        let mut step = if lazy { LAZY_BATCH } else { largest };
        let mut found = GenomeSites::default();
        let mut places: Vec<Amplicon> = Vec::new();
        let mut hotspots: Option<Genome> = None;
        let mut mapped = 0;
        let mut cache = PairCache::with_budget(settings.cache_bytes);
        let mut known = Specific::default();
        let mut pool = Vec::new();
        let mut floor = None;
        let mut stop = EarlyStop::default();
        let mut probe_checks = ProbeChecks {
            sound: vec![None; self.probes.as_ref().map_or(0, |p| p.windows.len())],
            worker: Worker::default(),
        };
        loop {
            let (best, scanned) = self.ranked(floor, capacity, &known, topping.as_ref())?;
            if floor.is_none() {
                *stats = scanned;
            }
            let dropped = best.dropped;
            let ordered = best.heap.into_sorted_vec();
            let mut start = 0;
            // Set when the pairs ranked from here on would be the wrong ones.
            let mut restart = false;
            while start < ordered.len() {
                let mut batch = &ordered[start..ordered.len().min(start + step)];
                start += batch.len();
                // Do not scan the genome for pairs too dear to be chosen.
                let mut last = false;
                if genome.is_some() && lazy && topping.is_none() {
                    let open =
                        batch.partition_point(|p| !self.settled(&pool, p.penalty, true, &mut stop));
                    last = open < batch.len();
                    batch = &batch[..open];
                }
                step = (step * 2).min(largest);
                check_cancel(self.cancel)?;
                self.check_structures(batch)?;
                let passing: Vec<Ranked> = batch
                    .iter()
                    .copied()
                    .filter(|p| {
                        self.checked[0][p.left as usize] == Some(Structures::Clear)
                            && self.checked[1][p.right as usize] == Some(Structures::Clear)
                    })
                    .collect();
                // Specificity first: one scan per primer spares many duplexes.
                if checker.is_some() || library.is_some() {
                    self.check_specificity(checker, library, &passing, &mut known, stats)?;
                }
                let ids = |p: &Ranked| {
                    (
                        self.lefts[p.left as usize].sequence_id,
                        self.rights[p.right as usize].sequence_id,
                    )
                };
                let open: Vec<Ranked> = passing
                    .iter()
                    .copied()
                    .filter(|p| {
                        let (left, right) = ids(p);
                        known[0].get(&left) != Some(&false) && known[1].get(&right) != Some(&false)
                    })
                    .filter(|p| topping.as_ref().is_none_or(|g| g.takes(self.ends(*p))))
                    .collect();
                let missing: Vec<Ranked> = open
                    .iter()
                    .copied()
                    .filter(|p| cache.get(ids(p).0, ids(p).1).is_none())
                    .collect();
                let computed: Vec<CompactPairEval> = missing
                    .par_iter()
                    .map_init(Worker::default, |worker, &p| {
                        let (a, b) = self.sequences(p);
                        self.duplex(worker, &a, &b)
                    })
                    .collect::<Result<_>>()?;
                let fresh: HashMap<(u32, u32), CompactPairEval> = missing
                    .iter()
                    .zip(computed)
                    .map(|(p, value)| ((p.left, p.right), value))
                    .collect();
                // The dearest check last, on the pairs still standing.
                let mut failing = HashSet::new();
                if let Some(genome) = genome {
                    let mut viable: Vec<Ranked> = open
                        .iter()
                        .copied()
                        .filter(|p| {
                            let (left, right) = ids(p);
                            fresh
                                .get(&(p.left, p.right))
                                .copied()
                                .or_else(|| cache.get(left, right))
                                .is_some_and(|eval| eval.flags == 0)
                        })
                        .collect();
                    if let Some(hotspots) = &hotspots {
                        failing = self.fail_within(hotspots, &viable)?;
                        viable.retain(|p| !failing.contains(&(p.left, p.right)));
                        // Few are left to scan for: take more at once.
                        if viable.len() * 4 < failing.len() {
                            largest = GENOME_SIFTED_BATCH;
                        }
                    }
                    failing.extend(self.scan_genome(
                        genome,
                        &viable,
                        &mut found,
                        &mut known,
                        &mut places,
                        stats,
                    )?);
                }
                for item in open {
                    let (left, right) = ids(&item);
                    let Some(eval) = fresh
                        .get(&(item.left, item.right))
                        .copied()
                        .or_else(|| cache.get(left, right))
                    else {
                        continue;
                    };
                    cache.insert(left, right, eval);
                    if eval.flags != 0 {
                        stats.heterodimer += 1;
                        continue;
                    }
                    if topping.as_ref().is_some_and(|g| !g.takes(self.ends(item))) {
                        continue;
                    }
                    let mut in_reference = None;
                    if let Some(genome) = genome {
                        // The scan may have ruled out a primer of this batch.
                        if known[0].get(&left) == Some(&false)
                            || known[1].get(&right) == Some(&false)
                        {
                            continue;
                        }
                        if !failing.contains(&(item.left, item.right)) {
                            in_reference =
                                self.amplifies_only_target(genome, item, &found, &mut places);
                        }
                        if in_reference.is_none() {
                            stats.off_target += 1;
                            continue;
                        }
                    }
                    let (a, b) = self.sequences(item);
                    let probe = if self.probes.is_some() {
                        check_cancel(self.cancel)?;
                        let Some(probe) = self.probe(item, &a, &b, library, &mut probe_checks)?
                        else {
                            stats.no_probe += 1;
                            continue;
                        };
                        Some(probe)
                    } else {
                        None
                    };
                    stats.ok += 1;
                    let mut pair = self.pair(item, &a, &b, eval)?;
                    pair.probe = probe;
                    pair.in_reference = in_reference;
                    pool.push(pair);
                    if let Some(greedy) = &mut topping {
                        greedy.push(self.ends(item));
                        if greedy.ends.len() >= settings.num_return {
                            return Ok(pool);
                        }
                    } else if pool.len() == wanted {
                        let greedy = self.greedy(&pool);
                        if greedy.ends.len() >= settings.num_return || self.fills(&pool) {
                            return Ok(pool);
                        }
                        topping = Some(greedy);
                        restart = true;
                    }
                }
                if let Some(genome) = genome.filter(|_| places.len() > mapped) {
                    hotspots = genome.around(&places, settings.max_off_target_size);
                    mapped = places.len();
                }
                if lazy
                    && topping.is_none()
                    && (last
                        || batch.last().is_some_and(|p| {
                            self.settled(&pool, p.penalty, genome.is_some(), &mut stop)
                        }))
                {
                    return Ok(pool);
                }
                if restart {
                    break;
                }
            }
            if restart {
                floor = Some(ordered[ordered.len().min(start) - 1]);
                continue;
            }
            floor = ordered.last().copied();
            if !dropped || floor.is_none() {
                return Ok(pool);
            }
            // Grow, so that a template where almost everything fails is not
            // rescanned once per few thousand pairs.
            capacity = capacity.saturating_mul(4).min(MAX_RANKED.max(capacity));
        }
    }

    fn pair(
        &self,
        item: Ranked,
        a: &[Base],
        b: &[Base],
        eval: CompactPairEval,
    ) -> Result<PrimerPair> {
        let left = self.lefts[item.left as usize];
        let right = self.rights[item.right as usize];
        let lower = if left.tm_c <= right.tm_c { left } else { right };
        let ta_c = self
            .designer
            .config
            .polymerase
            .annealing_temperature_c(f64::from(lower.tm_c), lower.len as usize)?;
        Ok(PrimerPair {
            left,
            right,
            left_sequence: text(a),
            right_sequence: text(b),
            product_size: right.range().end - left.start as usize,
            ta_c,
            cross_dimer_dg: f64::from(eval.dg),
            penalty: item.penalty,
            probe: None,
            in_reference: None,
            junctions: self.junction_uses(&left.range(), &right.range()),
        })
    }

    /// See [`PrimerPair::junctions`].
    fn junction_uses(&self, left: &Range<usize>, right: &Range<usize>) -> Vec<JunctionUse> {
        let rule = self.designer.config.junction_rule;
        let rule = rule.unwrap_or_else(|| JunctionRule::new(JunctionMode::Span));
        let site = |j: usize| {
            if rule.spans_left(left, j) {
                Some(JunctionSite::Left)
            } else if rule.spans_right(right, j) {
                Some(JunctionSite::Right)
            } else {
                (left.end <= j && j <= right.start).then_some(JunctionSite::Between)
            }
        };
        self.context
            .target
            .junctions
            .iter()
            .filter_map(|&junction| site(junction.position).map(|by| JunctionUse { junction, by }))
            .collect()
    }

    /// The best probe between the two primers that folds on itself or pairs
    /// with them no more than the primers may.
    fn probe(
        &self,
        item: Ranked,
        a: &[Base],
        b: &[Base],
        library: Option<&MisprimingLibrary>,
        checks: &mut ProbeChecks,
    ) -> Result<Option<Probe>> {
        let from = self.lefts[item.left as usize].range().end;
        let to = self.rights[item.right as usize].start as usize;
        let settings = &self.designer.settings;
        let model = &self.designer.model;
        let context = &self.context;
        let Some(probes) = self.probes.as_ref() else {
            return Ok(None);
        };
        let mut oligo = Vec::new();
        for index in probes.within(from, to) {
            let window = probes.windows[index];
            let (start, len) = (window.start as usize, window.len as usize);
            let side = if window.reverse {
                Side::Right
            } else {
                Side::Left
            };
            primer_into(context.template, start..start + len, side, &mut oligo);
            let sound = match checks.sound[index] {
                Some(sound) => sound,
                None => {
                    let structures = context.structures(&mut checks.worker.thal, &oligo)?;
                    let sound = structures == Structures::Clear
                        && match library {
                            Some(library) => !library.rejects(&oligo)?,
                            None => true,
                        };
                    checks.sound[index] = Some(sound);
                    sound
                }
            };
            if !sound {
                continue;
            }
            let mut clashes = false;
            for primer in [a, b] {
                let thal = &mut checks.worker.thal;
                let any = thal.dimer(model, primer, &oligo, AlignMode::Any)?;
                let dg = any.map_or(0.0, |d| d.dg);
                clashes |= dg < settings.min_dimer_dg;
                // A primer's 3' end on the probe would be extended.
                if !clashes && end_can_break(dg, settings.min_end_dimer_dg) {
                    let end = thal.dimer(model, primer, &oligo, AlignMode::End3)?;
                    clashes = end.is_some_and(|d| d.dg < settings.min_end_dimer_dg);
                }
            }
            if clashes {
                continue;
            }
            return Ok(Some(Probe {
                start,
                len,
                reverse: window.reverse,
                sequence: text(&oligo),
                tm_c: f64::from(window.tm_c),
                gc_percent: f64::from(window.gc_percent),
                penalty: f64::from(window.penalty),
            }));
        }
        Ok(None)
    }
}

fn text(sequence: &[Base]) -> String {
    sequence
        .iter()
        .map(|&base| char::from(b"ACGTN"[base as usize]))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    // The locus with its intron is harmless across a long intron only.
    #[test]
    fn what_the_chromosomes_may_hold() {
        let product = |length: u64| Amplicon {
            start: 0,
            end: length,
            mismatches: 0,
            perfect: true,
            gene: None,
        };
        let (size, across) = (100, Some(1100));
        // Without a rule one exact product of any length.
        assert!(!ruled_out(&[product(100)], size, Some(0), true));
        // A spanning primer: none at all.
        assert!(ruled_out(&[product(1600)], size, None, true));
        assert!(!ruled_out(&[], size, None, true));
        // A long intron: the locus, not a copy without it.
        assert!(!ruled_out(&[product(1600)], size, across, true));
        assert!(ruled_out(&[product(100)], size, across, true));
        assert!(ruled_out(&[product(1099)], size, across, true));
        assert!(ruled_out(
            &[product(1600), product(100)],
            size,
            across,
            true
        ));
        assert_eq!(intended(&[product(1600)], size, across), Some(true));
    }
}
