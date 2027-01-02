//! Every filter, counter and penalty recomputed independently through the
//! public APIs of the lower crates, then compared with the engine.

#![allow(clippy::single_range_in_vec_init)] // lists that hold one range

use primerdesign_core::{
    Base, Chemistry, DesignConfig, DnaSequence, Junction, JunctionMode, JunctionRule, SeqTarget,
    Warning,
};
use primerdesign_dp::{AlignMode, DimerScoringMode, EnergyModel, ThalScratchpad};
use primerdesign_engine::{
    Conflict, Designer, EngineSettings, HairpinLimit, JunctionSite, Objective, OligoStats,
    PairStats, PrimerPair, Quality, Sites, select_pairs,
};
use primerdesign_masker::{Mask, SnpSet};
use primerdesign_thermo::{DuplexThermo, T37_KELVIN, nearest_neighbor};

fn random_dna(len: usize, seed: u64) -> String {
    let mut state = seed;
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect()
}

fn bases(s: &str) -> Vec<Base> {
    DnaSequence::parse(s).unwrap().concrete().unwrap()
}

/// The complementarity score of `a` against `b`, from the whole matrix: the
/// best stretch anywhere (`local`), or one that holds the 3' end of `a`.
fn score(a: &[Base], b: &[Base], local: bool) -> usize {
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
    let rows = if local { &h[..] } else { &h[a.len()..] };
    rows.iter().flatten().copied().max().unwrap_or(0).max(0) as usize
}

/// Whether a primer over `start..end` of `side` spans one of the junctions.
fn spans(s: &Scenario, side: usize, start: usize, end: usize) -> bool {
    let Some(rule) = s.config.junction_rule else {
        return false;
    };
    s.template.junctions.iter().any(|j| {
        let (before, after) = (
            j.position as isize - start as isize,
            end as isize - j.position as isize,
        );
        let (five, three) = if side == 0 {
            (before, after)
        } else {
            (after, before)
        };
        five >= rule.min_five_prime as isize && three >= rule.min_three_prime as isize
    })
}

fn long_introns(s: &Scenario) -> Vec<usize> {
    let least = s.config.junction_rule.map_or(usize::MAX, |r| r.min_intron);
    let long = |j: &&Junction| j.intron_len.is_some_and(|l| l >= least);
    s.template
        .junctions
        .iter()
        .filter(long)
        .map(|j| j.position)
        .collect()
}

struct Primer {
    start: usize,
    end: usize,
    sequence: Vec<Base>,
    tm: f64,
    penalty: f64,
}

struct Scenario {
    config: DesignConfig,
    settings: EngineSettings,
    template: SeqTarget,
    mask: Mask,
    snps: SnpSet,
}

struct Expected {
    stats: [OligoStats; 2],
    pairs: PairStats,
    /// Every valid pair as `(penalty, left start, left end, right start, right end)`.
    valid: Vec<(f64, usize, usize, usize, usize)>,
}

fn expected(s: &Scenario) -> Expected {
    let chemistry = s.config.polymerase.apply(&Chemistry::default()).unwrap();
    let model = EnergyModel::new(&chemistry, DimerScoringMode::ConditionIndependent37C).unwrap();
    let ta = s.config.tm_c.opt - 5.0;
    let hot_c = match s.settings.hairpin_limit {
        HairpinLimit::Annealing => Some(ta),
        HairpinLimit::Celsius(temp_c) => Some(temp_c),
        HairpinLimit::Off => None,
    };
    let hot = hot_c.map(|temp_c| {
        let mode = DimerScoringMode::ReactionConditions { temp_c };
        EnergyModel::new(&chemistry, mode).unwrap()
    });
    let quality = s.settings.quality.as_ref();
    let tm_chemistry = quality.map_or(&chemistry, |q| &q.tm_chemistry);
    let template = bases(&s.template.sequence);
    let n = template.len();
    let mut pad = ThalScratchpad::new();
    let mut dimer =
        |a: &[Base], b: &[Base], mode| pad.dimer(&model, a, b, mode).unwrap().map_or(0.0, |d| d.dg);
    let mut fold = ThalScratchpad::new();
    let mut stats = [OligoStats::default(); 2];
    let mut primers = [Vec::new(), Vec::new()];
    // The ideal primer of the ΔG objective, rebuilt from its definition.
    let ideal = {
        use primerdesign_thermo::{GAS_CONSTANT, HELIX_INITIATION, KELVIN_OFFSET, tables};
        let dh = tables::WATSON_CRICK.iter().map(|p| p.dh).sum::<f64>() / 16.0
            * (s.config.primer_len.opt - 1) as f64
            + HELIX_INITIATION.dh;
        let ds = dh * 1000.0 / (s.config.tm_c.opt + KELVIN_OFFSET)
            - GAS_CONSTANT * (chemistry.dna_nm * 1e-9 / 4.0).ln();
        dh - (ta + KELVIN_OFFSET) * ds / 1000.0
    };
    let mode = s.config.junction_rule.map(|r| r.mode);
    let sizes = &s.config.product_size_ranges;
    let longest = sizes.iter().map(|r| *r.end()).max().unwrap();
    let shortest = s.config.primer_len.min;
    // With the span mode, the primers that span come first: what they leave
    // behind decides which others can be used.
    let passes: &[u8] = if mode == Some(JunctionMode::Span) {
        &[1, 2]
    } else {
        &[0]
    };
    // Where the other primer must be, by side of the primer in hand.
    let mut anchors = [long_introns(s), long_introns(s)];
    for &pass in passes {
        if pass == 2 {
            anchors = [
                primers[1].iter().map(|p: &Primer| p.start).collect(),
                primers[0].iter().map(|p: &Primer| p.end).collect(),
            ];
        }
        for side in 0..2 {
            let st = &mut stats[side];
            for start in 0..n {
                for len in s.config.primer_len.min..=s.config.primer_len.max {
                    let end = start + len;
                    if end > n {
                        break;
                    }
                    if (pass == 1 && !spans(s, side, start, end))
                        || (pass == 2 && spans(s, side, start, end))
                    {
                        continue;
                    }
                    st.considered += 1;
                    let reached = anchors[side].iter().any(|&a| {
                        if side == 0 {
                            a >= end && a + shortest <= start + longest
                        } else {
                            a <= start && a + longest >= end + shortest
                        }
                    });
                    if (pass == 2 || mode == Some(JunctionMode::Intron)) && !reached {
                        st.junction += 1;
                        continue;
                    }
                    let touches = |list: &[std::ops::Range<usize>]| {
                        list.iter().any(|r| r.start < end && start < r.end)
                    };
                    if touches(&s.template.excluded) || touches(&s.template.introns) {
                        st.excluded_region += 1;
                        continue;
                    }
                    let region = &template[start..end];
                    let primer: Vec<Base> = if side == 0 {
                        region.to_vec()
                    } else {
                        region.iter().rev().map(|b| b.complement()).collect()
                    };
                    let gc = primer
                        .iter()
                        .filter(|b| matches!(b, Base::G | Base::C))
                        .count() as f64
                        * 100.0
                        / len as f64;
                    if gc < s.config.min_gc_percent || gc > s.config.max_gc_percent {
                        st.gc += 1;
                        continue;
                    }
                    // The 3' bases, read from the template: the reverse primer
                    // ends at the left edge of its region, on the other strand.
                    let clamp = s.config.gc_clamp;
                    let three_prime = if side == 0 {
                        &template[end - clamp..end]
                    } else {
                        &template[start..start + clamp]
                    };
                    if three_prime.iter().any(|b| matches!(b, Base::A | Base::T)) {
                        st.gc_clamp += 1;
                        continue;
                    }
                    let end_gc = primer[len - 5..]
                        .iter()
                        .filter(|b| matches!(b, Base::G | Base::C))
                        .count();
                    if quality.is_some_and(|q| end_gc > q.max_end_gc) {
                        st.end_gc += 1;
                        continue;
                    }
                    if primer
                        .windows(s.config.max_poly_x + 1)
                        .any(|w| w.iter().all(|&b| b == w[0]))
                    {
                        st.poly_x += 1;
                        continue;
                    }
                    let thermo = DuplexThermo::new(&primer, &chemistry).unwrap();
                    let tm = DuplexThermo::new(&primer, tm_chemistry).unwrap().tm_c();
                    if tm < s.config.tm_c.min || tm > s.config.tm_c.max {
                        st.tm += 1;
                        continue;
                    }
                    let masked = if side == 0 {
                        s.mask.forward[end - 1]
                    } else {
                        s.mask.reverse[start]
                    };
                    if masked {
                        st.masked += 1;
                        continue;
                    }
                    let variant = if side == 0 {
                        s.snps.overlaps(end - s.settings.snp_three_prime_bases..end)
                    } else {
                        s.snps
                            .overlaps(start..start + s.settings.snp_three_prime_bases)
                    };
                    if variant {
                        st.snp += 1;
                        continue;
                    }
                    let tail = nearest_neighbor(&primer[len - 5..])
                        .unwrap()
                        .delta_g(T37_KELVIN);
                    if s.settings.min_end_stability_dg.is_some_and(|l| tail < l) {
                        st.end_stability += 1;
                        continue;
                    }
                    if quality.is_some_and(|q| {
                        score(&primer, &primer, true) > q.max_self_any
                            || score(&primer, &primer, false) > q.max_self_end
                    }) {
                        st.self_complementarity += 1;
                        continue;
                    }
                    if fold
                        .fold(&model, &primer)
                        .unwrap()
                        .is_some_and(|f| f.dg < s.settings.min_hairpin_dg)
                        || hot.as_ref().is_some_and(|hot| {
                            fold.fold(hot, &primer).unwrap().is_some_and(|f| f.dg < 0.0)
                        })
                    {
                        st.hairpin += 1;
                        continue;
                    }
                    if dimer(&primer, &primer, AlignMode::Any) < s.settings.min_dimer_dg
                        || dimer(&primer, &primer, AlignMode::End3) < s.settings.min_end_dimer_dg
                    {
                        st.homodimer += 1;
                        continue;
                    }
                    st.ok += 1;
                    let distance = match (quality, s.settings.objective) {
                        (None, Objective::DeltaGAtTa) => {
                            (thermo.delta_g_at(ta).unwrap() - ideal).abs()
                        }
                        _ => (tm - s.config.tm_c.opt).abs(),
                    };
                    let gc_weight = quality.map_or(s.settings.gc_weight, |q| q.gc_weight);
                    let flaws = quality.map_or(0.0, |q| {
                        let above_two = |x: usize| x.saturating_sub(2) as f64;
                        q.end_gc_weight * above_two(end_gc)
                            + q.self_any_weight * above_two(score(&primer, &primer, true))
                            + q.self_end_weight * score(&primer, &primer, false) as f64
                    });
                    primers[side].push(Primer {
                        start,
                        end,
                        tm,
                        penalty: distance
                            + s.settings.length_weight
                                * len.abs_diff(s.config.primer_len.opt) as f64
                            + gc_weight * (gc - s.config.opt_gc_percent).abs()
                            + flaws,
                        sequence: primer,
                    });
                }
            }
        }
    }
    for side in &mut primers {
        side.sort_by_key(|p| (p.start, p.end));
    }
    let mut pairs = PairStats::default();
    let mut valid = Vec::new();
    for l in &primers[0] {
        for r in &primers[1] {
            if r.end <= l.start {
                continue;
            }
            let size = r.end - l.start;
            let Some(priority) = s
                .config
                .product_size_ranges
                .iter()
                .position(|range| range.contains(&size))
            else {
                continue;
            };
            if mode == Some(JunctionMode::Span)
                && !spans(s, 0, l.start, l.end)
                && !spans(s, 1, r.start, r.end)
            {
                continue;
            }
            pairs.considered += 1;
            let inside = |t: &std::ops::Range<usize>| l.end <= t.start && t.end <= r.start;
            if l.end > r.start
                || !s.template.targets.iter().all(inside)
                || (!s.template.introns.is_empty() && !s.template.introns.iter().any(inside))
            {
                pairs.geometry += 1;
                continue;
            }
            if mode == Some(JunctionMode::Intron)
                && !long_introns(s).iter().any(|&j| l.end <= j && j <= r.start)
            {
                pairs.junction += 1;
                continue;
            }
            // The engine stores Tm in single precision.
            let difference = f64::from((l.tm as f32 - r.tm as f32).abs());
            if difference > s.settings.max_tm_difference {
                pairs.tm_difference += 1;
                continue;
            }
            let clash = quality.is_some_and(|q| {
                let (a, b) = (&l.sequence, &r.sequence);
                score(a, b, true) > q.max_cross_any
                    || score(a, b, false).max(score(b, a, false)) > q.max_cross_end
            });
            if clash
                || dimer(&l.sequence, &r.sequence, AlignMode::Any) < s.settings.min_dimer_dg
                || dimer(&l.sequence, &r.sequence, AlignMode::End3) < s.settings.min_end_dimer_dg
                || dimer(&r.sequence, &l.sequence, AlignMode::End3) < s.settings.min_end_dimer_dg
            {
                pairs.heterodimer += 1;
                continue;
            }
            pairs.ok += 1;
            let penalty = f64::from(l.penalty as f32)
                + f64::from(r.penalty as f32)
                + s.settings.tm_difference_weight * difference
                + s.settings.range_priority_penalty * priority as f64;
            valid.push((penalty, l.start, l.end, r.start, r.end));
        }
    }
    valid.sort_by(|a, b| a.0.total_cmp(&b.0));
    Expected {
        stats,
        pairs,
        valid,
    }
}

fn check(s: &Scenario) -> (Expected, Vec<PrimerPair>) {
    let want = expected(s);
    // A pool large enough to examine every pair, so that all counters match.
    let settings = EngineSettings {
        pool_size: 10_000,
        exhaustive_statistics: true,
        cache_bytes: s.settings.cache_bytes,
        ..s.settings.clone()
    };
    assert!(want.pairs.ok < 10_000, "{}", want.pairs.ok);
    let designer = Designer::new(&s.config, &Chemistry::default(), &settings).unwrap();
    let sites = Sites {
        mask: Some(&s.mask),
        snps: Some(&s.snps),
        specificity: None,
        ..Sites::default()
    };
    let got = designer.design(&s.template, sites, None).unwrap();
    assert_eq!([got.left_stats, got.right_stats], want.stats);
    assert_eq!(got.pair_stats, want.pairs);
    // Asked for one pair, the engine returns the cheapest valid one. (A larger
    // set minimizes the total, and may leave the cheapest out.)
    let single = EngineSettings {
        num_return: 1,
        ..settings
    };
    let single = Designer::new(&s.config, &Chemistry::default(), &single)
        .unwrap()
        .design(&s.template, sites, None)
        .unwrap();
    match (single.pairs.first(), want.valid.first()) {
        (Some(pair), Some(best)) => assert!((pair.penalty - best.0).abs() < 1e-6),
        (None, None) => {}
        other => panic!("{other:?}"),
    }
    for pair in &got.pairs {
        let key = (
            pair.left.range().start,
            pair.left.range().end,
            pair.right.range().start,
            pair.right.range().end,
        );
        let found = want
            .valid
            .iter()
            .find(|v| (v.1, v.2, v.3, v.4) == key)
            .unwrap_or_else(|| panic!("{key:?} is not valid"));
        assert!((found.0 - pair.penalty).abs() < 1e-6);
        let lower = pair.left.tm_c.min(pair.right.tm_c);
        assert!((pair.ta_c - (f64::from(lower) - 5.0)).abs() < 1e-6);
    }
    (want, got.pairs)
}

fn scenario(len: usize, seed: u64) -> Scenario {
    let mut config = DesignConfig {
        product_size_ranges: vec![60..=90],
        ..DesignConfig::default()
    };
    // Few lengths, so that the valid pairs fit in one pool.
    config.primer_len.min = 19;
    config.primer_len.max = 21;
    Scenario {
        config,
        settings: EngineSettings::default(),
        template: SeqTarget {
            sequence: random_dna(len, seed),
            ..SeqTarget::default()
        },
        mask: Mask::clear(len),
        snps: SnpSet::default(),
    }
}

#[test]
fn defaults_match_the_brute_force() {
    for seed in [1, 2] {
        let (want, _) = check(&scenario(260, seed));
        assert!(want.pairs.ok > 0);
    }
}

// Limits tight enough that each filter rejects something, on both strands.
#[test]
fn every_filter_matches_the_brute_force() {
    // Long enough that every filter still rejects something behind the clamp.
    let mut s = scenario(1000, 3);
    s.settings.min_hairpin_dg = -0.2;
    s.settings.min_dimer_dg = -5.5;
    s.settings.min_end_dimer_dg = -3.0;
    s.settings.min_end_stability_dg = Some(-5.0);
    s.config.max_poly_x = 3;
    s.config.min_gc_percent = 40.0;
    s.config.max_gc_percent = 60.0;
    s.config.gc_clamp = 2;
    for i in (0..995).step_by(17) {
        s.mask.forward[i] = true;
        s.mask.reverse[i + 5] = true;
    }
    let variants: Vec<_> = (50..1000).step_by(41).map(|i| i..i + 1).collect();
    s.snps = SnpSet::new(&variants, 1000).unwrap();
    let (want, _) = check(&s);
    for st in want.stats {
        let counts = [
            st.gc,
            st.gc_clamp,
            st.poly_x,
            st.tm,
            st.masked,
            st.snp,
            st.end_stability,
            st.hairpin,
            st.homodimer,
            st.ok,
        ];
        assert!(counts.iter().all(|&c| c > 0), "{st:?}");
    }
    assert!(
        want.pairs.heterodimer > 0 && want.pairs.ok > 0,
        "{:?}",
        want.pairs
    );
}

// Primer3's fixed limit, and none; the other scenarios cover the default.
#[test]
fn fixed_and_disabled_hairpin_limits_match() {
    for limit in [HairpinLimit::Celsius(47.0), HairpinLimit::Off] {
        let mut s = scenario(260, 1);
        s.settings.hairpin_limit = limit;
        let (want, _) = check(&s);
        assert!(want.pairs.ok > 0);
    }
}

#[test]
fn tm_objective_and_overlapping_ranges_with_priority_match() {
    let mut s = scenario(300, 4);
    s.settings.objective = Objective::Tm;
    s.settings.range_priority_penalty = 2.0;
    s.settings.cache_bytes = 100;
    s.config.product_size_ranges = vec![80..=90, 60..=100];
    let (want, pairs) = check(&s);
    assert!(want.pairs.ok > 0);
    assert!((80..=90).contains(&pairs[0].product_size));
}

#[test]
fn all_targets_and_one_intron_must_be_inside() {
    let mut s = scenario(320, 5);
    s.config.product_size_ranges = vec![100..=150];
    s.template.targets = vec![90..100, 170..180];
    s.template.introns = vec![120..121, 260..261];
    s.template.excluded = vec![230..240];
    let (want, pairs) = check(&s);
    assert!(want.pairs.geometry > 0 && !pairs.is_empty());
    for pair in pairs {
        assert!(pair.left.range().end <= 90 && pair.right.range().start >= 180);
    }
}

#[test]
fn targets_that_cannot_fit_are_reported() {
    let mut s = scenario(600, 6);
    s.template.targets = vec![100..110, 500..510];
    let designer = Designer::new(&s.config, &Chemistry::default(), &s.settings).unwrap();
    let got = designer
        .design(&s.template, Sites::default(), None)
        .unwrap();
    assert!(got.pairs.is_empty());
    assert_eq!(got.warnings, [Warning::TargetsExceedProductSize]);
}

#[test]
fn unequal_concentrations_keep_the_objective_calibrated() {
    let s = scenario(1500, 8);
    let chemistry = Chemistry {
        template_nm: 1.0,
        ..Chemistry::default()
    };
    let settings = EngineSettings {
        length_weight: 0.0,
        ..EngineSettings::default()
    };
    let got = Designer::new(&s.config, &chemistry, &settings)
        .unwrap()
        .design(&s.template, Sites::default(), None)
        .unwrap();
    // The best primer sits near the optimal Tm, not a degree away from it.
    for primer in [got.pairs[0].left, got.pairs[0].right] {
        assert!((primer.tm_c - 60.0).abs() < 0.8, "{}", primer.tm_c);
    }
}

// Every returned primer and pair obeys the quality rules: the counters, the
// valid pairs and the cheapest one are those of the brute force.
#[test]
fn quality_rules_match_the_brute_force() {
    for (seed, quality) in [(1, Quality::default()), (2, Quality::relaxed())] {
        let mut s = scenario(700, seed);
        s.settings.quality = Some(quality);
        let (want, pairs) = check(&s);
        assert!(!pairs.is_empty() && want.pairs.ok > 0, "{:?}", want.pairs);
        assert!(want.pairs.heterodimer > 0);
        for st in want.stats {
            assert!(st.end_gc > 0 && st.self_complementarity > 0, "{st:?}");
        }
    }
}

fn junctions(list: &[(usize, usize)]) -> Vec<Junction> {
    let junction = |&(position, intron): &(usize, usize)| Junction {
        position,
        intron_len: Some(intron),
    };
    list.iter().map(junction).collect()
}

/// Sparse and dense junctions, introns long and short.
fn ruled(seed: u64, mode: JunctionMode) -> Scenario {
    let mut s = scenario(420, seed);
    s.config.product_size_ranges = vec![80..=90, 60..=100];
    s.config.junction_rule = Some(JunctionRule::new(mode));
    s.settings.range_priority_penalty = 0.5;
    s.template.junctions = if seed % 2 == 0 {
        junctions(&[(130, 2000), (300, 90)])
    } else {
        let dense: Vec<_> = (1..14)
            .map(|i| (i * 29, if i % 3 == 0 { 1000 } else { 999 }))
            .collect();
        junctions(&dense)
    };
    s
}

#[test]
fn junction_rules_match_the_brute_force() {
    for mode in [JunctionMode::Span, JunctionMode::Intron] {
        for seed in [1, 2] {
            let mut s = ruled(seed, mode);
            if seed == 2 {
                s.template.excluded = vec![200..210];
                s.config.max_poly_x = 3;
            }
            let (want, pairs) = check(&s);
            assert!(!pairs.is_empty(), "{mode:?} {seed}");
            assert!(
                want.stats.iter().all(|st| st.junction > 0),
                "{:?}",
                want.stats
            );
            // With one long intron every surviving primer is on its own side of
            // it; with several, some pairs have none between them.
            if mode == JunctionMode::Intron && seed == 1 {
                assert!(want.pairs.junction > 0);
            }
            for pair in pairs {
                let sites: Vec<_> = pair.junctions.iter().map(|j| j.by).collect();
                if mode == JunctionMode::Span {
                    let left = spans(&s, 0, pair.left.range().start, pair.left.range().end);
                    let right = spans(&s, 1, pair.right.range().start, pair.right.range().end);
                    assert_eq!(left, sites.contains(&JunctionSite::Left));
                    assert_eq!(right, sites.contains(&JunctionSite::Right));
                    assert!(left || right);
                } else {
                    assert!(pair.junctions.iter().any(|j| {
                        j.by == JunctionSite::Between && j.junction.intron_len >= Some(1000)
                    }));
                }
            }
        }
    }
}

/// Generating around the junctions, and searching lazily, gives what filtering
/// every pair afterwards would.
#[test]
fn junction_rules_equal_filtering_every_pair() {
    for mode in [JunctionMode::Span, JunctionMode::Intron] {
        let mut answered = 0;
        for seed in 11..17 {
            let s = ruled(seed, mode);
            let unruled = Scenario {
                config: DesignConfig {
                    junction_rule: None,
                    ..s.config.clone()
                },
                ..ruled(seed, mode)
            };
            let long = long_introns(&s);
            let valid: Vec<_> = expected(&unruled)
                .valid
                .into_iter()
                .filter(|v| match mode {
                    JunctionMode::Span => spans(&s, 0, v.1, v.2) || spans(&s, 1, v.3, v.4),
                    JunctionMode::Intron => long.iter().any(|&j| v.2 <= j && j <= v.3),
                })
                .collect();
            let settings = EngineSettings {
                pool_size: 10_000,
                ..s.settings.clone()
            };
            assert!(valid.len() < 10_000);
            let conflicts: Vec<Conflict> = valid
                .iter()
                .map(|v| Conflict {
                    left: v.2 - 1,
                    right: v.3,
                    penalty: v.0,
                })
                .collect();
            let best = select_pairs(
                &conflicts,
                settings.num_return,
                settings.min_three_prime_distance,
            );
            assert!(best.optimal);
            let sites = Sites {
                mask: Some(&s.mask),
                snps: Some(&s.snps),
                ..Sites::default()
            };
            let got = Designer::new(&s.config, &Chemistry::default(), &settings)
                .unwrap()
                .design(&s.template, sites, None)
                .unwrap();
            assert_eq!(got.pairs.len(), best.chosen.len(), "{mode:?} {seed}");
            let total: f64 = got.pairs.iter().map(|p| p.penalty).sum();
            let wanted: f64 = best.chosen.iter().map(|&i| valid[i].0).sum();
            assert!((total - wanted).abs() < 1e-6, "{mode:?} {seed}");
            for pair in &got.pairs {
                let (l, r) = (pair.left.range(), pair.right.range());
                let key = (l.start, l.end, r.start, r.end);
                assert!(valid.iter().any(|v| (v.1, v.2, v.3, v.4) == key));
            }
            answered += usize::from(!got.pairs.is_empty());
        }
        assert!(answered >= 5, "{mode:?} {answered}");
    }
}

#[test]
fn junction_rules_need_junctions_they_can_use() {
    let mut s = ruled(2, JunctionMode::Intron);
    for list in [
        Vec::new(),
        junctions(&[(100, 999)]),
        junctions(&[(0, 2000)]),
    ] {
        s.template.junctions = list;
        assert!(s.template.validate(&s.config).is_err());
    }
    s.template.junctions = junctions(&[(100, 2000), (100, 2001)]);
    assert!(s.template.validate(&s.config).is_err());
    s.template.junctions = junctions(&[(100, 2000), (100, 2000)]);
    assert_eq!(s.template.normalize(&s.config).unwrap().junctions.len(), 1);
    let rule = JunctionRule::new(JunctionMode::Span);
    // 7 bases 5' of the junction and 4 3' of it: exactly enough.
    assert!(rule.spans_left(&(93..104), 100));
    assert!(!rule.spans_left(&(94..104), 100));
    assert!(!rule.spans_left(&(93..103), 100));
    assert!(rule.spans_right(&(96..107), 100));
    assert!(!rule.spans_right(&(97..107), 100));
    assert!(!rule.spans_right(&(96..106), 100));
}
