//! Milestone 4 gate and behaviour of the whole pipeline.

use primerdesign_core::{Chemistry, DesignConfig, PrimerError, SeqTarget};
use primerdesign_dp::{AlignMode, DimerScoringMode, EnergyModel, ThalScratchpad};
use primerdesign_engine::{
    Conflict, DesignResult, Designer, EngineSettings, OligoStats, SaddleSettings, Sites, badness,
    optimize_multiplex, select_pairs,
};
use primerdesign_masker::{Mask, ReferenceScan, SnpSet};
use proptest::prelude::*;

fn random_dna(len: usize, seed: u64) -> String {
    let mut state = seed;
    (0..len)
        .map(|_| {
            state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = state;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            b"ACGT"[((z ^ (z >> 31)) % 4) as usize] as char
        })
        .collect()
}

fn target(sequence: String) -> SeqTarget {
    SeqTarget {
        id: "t".into(),
        sequence,
        ..SeqTarget::default()
    }
}

#[allow(clippy::single_range_in_vec_init)] // a list that holds one range
fn config(products: std::ops::RangeInclusive<usize>) -> DesignConfig {
    DesignConfig {
        product_size_ranges: vec![products],
        ..DesignConfig::default()
    }
}

fn designer(config: &DesignConfig, settings: &EngineSettings) -> Designer {
    // These tests read the rejection counts, so every candidate is checked;
    // `lazy.rs` holds the default search to the same pairs.
    let settings = EngineSettings {
        exhaustive_statistics: true,
        ..settings.clone()
    };
    Designer::new(config, &Chemistry::default(), &settings).unwrap()
}

fn run(config: &DesignConfig, settings: &EngineSettings, target: &SeqTarget) -> DesignResult {
    designer(config, settings)
        .design(target, Sites::default(), None)
        .unwrap()
}

fn rejected_and_ok(s: &OligoStats) -> u64 {
    s.excluded_region
        + s.ambiguous
        + s.gc
        + s.gc_clamp
        + s.end_gc
        + s.self_complementarity
        + s.poly_x
        + s.tm
        + s.masked
        + s.snp
        + s.end_stability
        + s.hairpin
        + s.homodimer
        + s.ok
}

fn revcomp(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            other => other,
        })
        .collect()
}

// F13 gate: a repetitive template yields nothing, and EXPLAIN agrees.
#[test]
fn gatc_repeat_has_no_phantom_primer() {
    let template = target("GATC".repeat(13));
    assert_eq!(template.sequence.len(), 52);
    for products in [40..=52, 100..=300] {
        let result = run(&config(products), &EngineSettings::default(), &template);
        assert!(result.pairs.is_empty());
        assert_eq!(result.pair_stats.ok, 0);
        for stats in [result.left_stats, result.right_stats] {
            assert!(stats.considered > 0);
            assert_eq!(stats.considered, rejected_and_ok(&stats));
            assert_eq!(stats.ok, 0, "{stats:?}");
        }
    }
}

#[test]
fn designed_pairs_satisfy_every_constraint() {
    let template = target(random_dna(1500, 1));
    let settings = EngineSettings::default();
    let config = config(100..=300);
    let result = run(&config, &settings, &template);
    assert_eq!(result.pairs.len(), settings.num_return);
    assert!(result.selection_optimal);
    for stats in [result.left_stats, result.right_stats] {
        assert_eq!(stats.considered, rejected_and_ok(&stats));
    }
    let chemistry = config.polymerase.apply(&Chemistry::default()).unwrap();
    let model = EnergyModel::new(&chemistry, DimerScoringMode::ConditionIndependent37C).unwrap();
    let mut pad = ThalScratchpad::new();
    let mut previous: Vec<(usize, usize)> = Vec::new();
    for pair in &result.pairs {
        let (l, r) = (pair.left.range(), pair.right.range());
        assert_eq!(pair.left_sequence, template.sequence[l.clone()]);
        assert_eq!(pair.right_sequence, revcomp(&template.sequence[r.clone()]));
        assert_eq!(pair.product_size, r.end - l.start);
        assert!((100..=300).contains(&pair.product_size) && l.end <= r.start);
        for primer in [pair.left, pair.right] {
            assert!((57.0..=63.0).contains(&primer.tm_c));
            assert!((18..=25).contains(&primer.len));
        }
        assert!((pair.left.tm_c - pair.right.tm_c).abs() <= 3.0);
        let bases = |s: &str| {
            primerdesign_core::DnaSequence::parse(s)
                .unwrap()
                .concrete()
                .unwrap()
        };
        let any = pad
            .dimer(
                &model,
                &bases(&pair.left_sequence),
                &bases(&pair.right_sequence),
                AlignMode::Any,
            )
            .unwrap();
        assert!(any.is_none_or(|d| d.dg >= settings.min_dimer_dg));
        for &(left3, right3) in &previous {
            assert!(left3.abs_diff(l.end - 1) >= 3 && right3.abs_diff(r.start) >= 3);
        }
        previous.push((l.end - 1, r.start));
    }
}

// The pool is the exact best-first list: a small pool is a prefix of a large
// one, also across the rescans that rejected pairs force.
#[test]
fn best_pairs_do_not_depend_on_the_pool_size() {
    let template = target(random_dna(1500, 7));
    let config = config(80..=400);
    let base = EngineSettings {
        num_return: 1,
        ..EngineSettings::default()
    };
    let small = run(
        &config,
        &EngineSettings {
            pool_size: 1,
            ..base.clone()
        },
        &template,
    );
    let large = run(
        &config,
        &EngineSettings {
            pool_size: 3000,
            ..base.clone()
        },
        &template,
    );
    assert_eq!(small.pairs, large.pairs);

    // Rounds of one pair, of a few, and all at once give the same list.
    let ranked = |rank_batch| {
        let settings = EngineSettings {
            rank_batch,
            pool_size: 40,
            ..base.clone()
        };
        run(&config, &settings, &template)
    };
    assert_eq!(ranked(1), ranked(1 << 20));
    assert_eq!(ranked(7), ranked(1 << 20));

    // Every primer binds twice: each is looked up once and its pairs dropped.
    let bases = bases(&template.sequence);
    let mut twice = ReferenceScan::new(0, 0).unwrap();
    for _ in 0..2 {
        twice.add(bases.clone(), SnpSet::default()).unwrap();
    }
    let sites = Sites {
        specificity: Some(&twice),
        ..Sites::default()
    };
    let none = designer(&config, &base)
        .design(&template, sites, None)
        .unwrap();
    assert!(none.pairs.is_empty());
    assert_eq!((none.pair_stats.ok, none.pair_stats.heterodimer), (0, 0));
    let primers = none.left_stats.ok + none.right_stats.ok;
    assert!(none.pair_stats.unspecific_primers > 0);
    assert!(none.pair_stats.unspecific_primers <= primers);
}

#[test]
fn a_cache_without_memory_changes_nothing() {
    let template = target(random_dna(800, 3));
    let base = EngineSettings::default();
    let none = EngineSettings {
        cache_bytes: 0,
        ..base.clone()
    };
    let config = config(100..=300);
    assert_eq!(
        run(&config, &base, &template),
        run(&config, &none, &template)
    );
}

#[test]
fn targets_exclusions_and_included_region_are_honoured() {
    let mut template = target(random_dna(2000, 11));
    template.included_region = Some(200..1800);
    #[allow(clippy::single_range_in_vec_init)] // one target
    let targets = vec![900..950];
    template.targets = targets;
    template.excluded = vec![800..890, 960..1000];
    let result = run(&config(100..=500), &EngineSettings::default(), &template);
    assert!(!result.pairs.is_empty());
    for pair in &result.pairs {
        let (l, r) = (pair.left.range(), pair.right.range());
        assert!(l.start >= 200 && r.end <= 1800);
        assert!(l.end <= 900 && r.start >= 950, "{l:?} {r:?}");
        for primer in [l, r] {
            for excluded in &template.excluded {
                assert!(primer.end <= excluded.start || primer.start >= excluded.end);
            }
        }
    }
    assert!(result.left_stats.excluded_region > 0);
}

#[test]
fn masks_variants_and_specificity_reject_primers() {
    let sequence = random_dna(1000, 5);
    let template = target(sequence.clone());
    let designer = designer(&config(100..=300), &EngineSettings::default());
    let design = |sites: Sites<'_>| designer.design(&template, sites, None).unwrap();

    let mut mask = Mask::clear(1000);
    mask.forward.fill(true);
    let masked = design(Sites {
        mask: Some(&mask),
        ..Sites::default()
    });
    assert!(masked.pairs.is_empty());
    assert!(masked.left_stats.masked > 0 && masked.right_stats.ok > 0);

    let everywhere = SnpSet::new(
        &(0..1000).step_by(4).map(|i| i..i + 1).collect::<Vec<_>>(),
        1000,
    )
    .unwrap();
    let variants = design(Sites {
        snps: Some(&everywhere),
        ..Sites::default()
    });
    assert!(variants.pairs.is_empty() && variants.left_stats.snp > 0);

    let bases = primerdesign_core::DnaSequence::parse(&sequence)
        .unwrap()
        .concrete()
        .unwrap();
    let mut once = ReferenceScan::new(0, 0).unwrap();
    once.add(bases.clone(), SnpSet::default()).unwrap();
    let unique = design(Sites {
        specificity: Some(&once),
        ..Sites::default()
    });
    assert!(!unique.pairs.is_empty());
    let mut twice = once.clone();
    twice.add(bases, SnpSet::default()).unwrap();
    let repeated = design(Sites {
        specificity: Some(&twice),
        ..Sites::default()
    });
    assert!(repeated.pairs.is_empty() && repeated.pair_stats.unspecific_primers > 0);

    let wrong = Mask::clear(999);
    assert!(
        designer
            .design(
                &template,
                Sites {
                    mask: Some(&wrong),
                    ..Sites::default()
                },
                None
            )
            .is_err()
    );
}

// F04 gate: 16 concurrent runs on one designer give one answer.
#[test]
fn sixteen_threads_agree() {
    let designer = designer(&config(100..=300), &EngineSettings::default());
    let templates: Vec<SeqTarget> = (0..4).map(|s| target(random_dna(600, s))).collect();
    let expected: Vec<DesignResult> = templates
        .iter()
        .map(|t| designer.design(t, Sites::default(), None).unwrap())
        .collect();
    std::thread::scope(|scope| {
        for thread in 0..16 {
            let (designer, templates, expected) = (&designer, &templates, &expected);
            scope.spawn(move || {
                for round in 0..3 {
                    let i = (thread + round) % templates.len();
                    let got = designer
                        .design(&templates[i], Sites::default(), None)
                        .unwrap();
                    assert_eq!(got, expected[i]);
                }
            });
        }
    });
}

#[test]
fn inputs_are_validated_first_and_runs_can_be_cancelled() {
    let designer = designer(&config(100..=300), &EngineSettings::default());
    let mut bad = target("ACGT".repeat(100));
    #[allow(clippy::single_range_in_vec_init)] // one interval
    let excluded = vec![10..1000];
    bad.excluded = excluded;
    assert!(matches!(
        designer.design(&bad, Sites::default(), None),
        Err(PrimerError::RangeOutOfBounds { .. })
    ));
    let stop = std::sync::atomic::AtomicBool::new(true);
    let good = target(random_dna(500, 2));
    assert!(matches!(
        designer.design(&good, Sites::default(), Some(&stop)),
        Err(PrimerError::Cancelled)
    ));
    let settings = EngineSettings {
        length_weight: -1.0,
        ..EngineSettings::default()
    };
    assert!(Designer::new(&config(100..=300), &Chemistry::default(), &settings).is_err());
}

/// Largest and then cheapest compatible set, by trying every subset.
fn brute(items: &[Conflict], count: usize, distance: usize) -> (usize, f64) {
    let mut best = (0, 0.0);
    for set in 0u32..1 << items.len() {
        let chosen: Vec<&Conflict> = (0..items.len())
            .filter(|i| (set >> i) & 1 == 1)
            .map(|i| &items[i])
            .collect();
        let fits = chosen.len() <= count
            && chosen.iter().enumerate().all(|(i, a)| {
                chosen[i + 1..].iter().all(|b| {
                    a.left.abs_diff(b.left) >= distance && a.right.abs_diff(b.right) >= distance
                })
            });
        let sum: f64 = chosen.iter().map(|c| c.penalty).sum();
        if fits && (chosen.len() > best.0 || (chosen.len() == best.0 && sum < best.1)) {
            best = (chosen.len(), sum);
        }
    }
    best
}

proptest! {
    #[test]
    fn selection_matches_brute_force(
        raw in proptest::collection::vec((0usize..20, 0usize..20, 0u32..100), 0..12),
        count in 1usize..5,
        distance in 0usize..5,
    ) {
        let items: Vec<Conflict> = raw
            .iter()
            .map(|&(left, right, p)| Conflict { left, right, penalty: f64::from(p) })
            .collect();
        let found = select_pairs(&items, count, distance);
        let (size, sum) = brute(&items, count, distance);
        prop_assert!(found.optimal);
        prop_assert_eq!(found.chosen.len(), size);
        let got: f64 = found.chosen.iter().map(|&i| items[i].penalty).sum();
        prop_assert!((got - sum).abs() < 1e-9, "{} {}", got, sum);
    }
}

#[test]
fn dense_conflicts_end_within_the_budget() {
    // 500 pairs that all share one of two left ends: at most 2 of 5.
    let items: Vec<Conflict> = (0..500)
        .map(|i| Conflict {
            left: (i % 2) * 100,
            right: i * 10,
            penalty: i as f64,
        })
        .collect();
    let found = select_pairs(&items, 5, 3);
    assert!(found.optimal);
    assert_eq!(found.chosen, [0, 1]);
}

fn bases(s: &str) -> Vec<primerdesign_core::Base> {
    primerdesign_core::DnaSequence::parse(s)
        .unwrap()
        .concrete()
        .unwrap()
}

#[test]
fn badness_follows_the_published_function() {
    // One 4 nt stem, 4 G/C, at both 3' ends: 2^4 * 2^4.
    assert_eq!(badness(&bases("AAAAGGCC"), &bases("AAAAGGCC")), 256.0);
    // The same stem 2 nt away from one 3' end.
    assert_eq!(
        badness(&bases("AAAAGGCCAA"), &bases("AAAAGGCC")),
        256.0 / 3.0
    );
    assert_eq!(badness(&bases("AAAAAAAA"), &bases("AAAAAAAA")), 0.0);
}

#[test]
fn multiplex_finds_the_set_without_dimers() {
    let clean = [bases("ACACACACACACACACAC"), bases("CACACACAACACACACCA")];
    let sticky = [bases("ACACACACACAGGCCGGC"), bases("CACACACAACAGCCGGCC")];
    let targets: Vec<Vec<_>> = (0..5)
        .map(|_| vec![sticky.clone(), sticky.clone(), clean.clone()])
        .collect();
    let settings = SaddleSettings {
        iterations: 3_000,
        annealing_iterations: 2_000,
        ..SaddleSettings::default()
    };
    let found = optimize_multiplex(&targets, settings, None).unwrap();
    assert_eq!(found.choice, [2; 5]);
    assert_eq!(found.loss, 0.0);
    assert_eq!(found, optimize_multiplex(&targets, settings, None).unwrap());
    // The loss counts every unordered couple of primers once.
    let one = optimize_multiplex(&[vec![sticky.clone()]], settings, None).unwrap();
    let [a, b] = sticky;
    assert_eq!(
        one.loss,
        badness(&a, &a) + badness(&a, &b) + badness(&b, &b)
    );
    assert!(optimize_multiplex(&[], settings, None).is_err());
}
