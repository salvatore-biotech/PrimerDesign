//! The default search computes only what it needs. It must return exactly the
//! pairs of the exhaustive one.

#![allow(clippy::single_range_in_vec_init)] // lists that hold one range

use primerdesign_core::{
    Base, Chemistry, DesignConfig, DnaSequence, Junction, JunctionMode, JunctionRule, ProbeConfig,
    SeqTarget,
};
use primerdesign_dp::{DimerScoringMode, EnergyModel, ThalScratchpad};
use primerdesign_engine::{
    DesignResult, Designer, EngineSettings, HairpinLimit, MisprimingLibrary, OligoStats,
    PrimerPair, Quality, Sites, complementarity,
};
use primerdesign_masker::{ReferenceScan, SnpSet};
use primerdesign_thermo::DuplexThermo;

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

fn run(
    config: &DesignConfig,
    settings: &EngineSettings,
    sequence: &str,
    sites: Sites<'_>,
    exhaustive: bool,
) -> DesignResult {
    let settings = EngineSettings {
        exhaustive_statistics: exhaustive,
        ..settings.clone()
    };
    let target = SeqTarget {
        sequence: sequence.to_owned(),
        // A junction every 97 bp, for the runs that have a rule.
        junctions: config.junction_rule.map_or_else(Vec::new, |_| {
            (97..sequence.len())
                .step_by(97)
                .map(|position| Junction {
                    position,
                    intron_len: Some(if position % 2 == 0 { 2000 } else { 90 }),
                })
                .collect()
        }),
        ..SeqTarget::default()
    };
    Designer::new(config, &Chemistry::default(), &settings)
        .unwrap()
        .design(&target, sites, None)
        .unwrap()
}

/// Everything a caller can use of a pair.
fn keys(pairs: &[PrimerPair]) -> Vec<(u32, u8, u32, u8, f64, f64, f64)> {
    pairs
        .iter()
        .map(|p| {
            (
                p.left.start,
                p.left.len,
                p.right.start,
                p.right.len,
                p.penalty,
                p.cross_dimer_dg,
                p.ta_c,
            )
        })
        .collect()
}

fn accounted(s: &OligoStats) -> u64 {
    s.junction
        + s.excluded_region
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
        + s.unchecked
}

fn same(config: &DesignConfig, settings: &EngineSettings, sequence: &str, sites: Sites<'_>) {
    let lazy = run(config, settings, sequence, sites, false);
    let full = run(config, settings, sequence, sites, true);
    assert_eq!(keys(&lazy.pairs), keys(&full.pairs), "{sequence}");
    assert_eq!(lazy.selection_optimal, full.selection_optimal);
    for (l, f) in [
        (lazy.left_stats, full.left_stats),
        (lazy.right_stats, full.right_stats),
    ] {
        assert_eq!(accounted(&l), l.considered);
        assert_eq!(accounted(&f), f.considered);
        assert_eq!(f.unchecked, 0);
        // Never a primer counted as good without having been checked.
        assert!(l.ok <= f.ok && l.hairpin <= f.hairpin && l.homodimer <= f.homodimer);
    }
}

#[test]
fn random_templates_and_settings() {
    for seed in 0..60 {
        let config = DesignConfig {
            product_size_ranges: if seed % 4 == 0 {
                vec![150..=220, 80..=260]
            } else {
                vec![80..=240]
            },
            ..DesignConfig::default()
        };
        let mut settings = EngineSettings {
            num_return: 1 + (seed as usize % 9),
            ..EngineSettings::default()
        };
        if seed % 3 == 0 {
            // Strict structures: most of the best primers fail.
            settings.min_hairpin_dg = -0.3;
            settings.min_dimer_dg = -5.0;
            settings.min_end_dimer_dg = -3.0;
        }
        if seed % 5 == 0 {
            settings.min_three_prime_distance = 25;
            settings.range_priority_penalty = 0.5;
        }
        same(
            &config,
            &settings,
            &random_dna(400 + 37 * seed as usize, seed),
            Sites::default(),
        );
    }
}

#[test]
fn repeats_palindromes_and_a_small_pool() {
    let config = DesignConfig {
        product_size_ranges: vec![60..=200],
        ..DesignConfig::default()
    };
    let unit = random_dna(90, 7);
    let repetitive = unit.repeat(8);
    let palindromic = "GATCGGATCCGATATCGGATCCGATCAAGCTTGGCCAAGCTT".repeat(10);
    for pool_size in [5, 20, 500] {
        let settings = EngineSettings {
            pool_size,
            ..EngineSettings::default()
        };
        same(&config, &settings, &repetitive, Sites::default());
        same(&config, &settings, &palindromic, Sites::default());
    }
}

#[test]
fn with_a_specificity_reference() {
    let sequence = random_dna(1500, 11);
    let genome = format!("{sequence}{}{}", random_dna(500, 12), &sequence[..700]);
    let mut reference = ReferenceScan::new(2, 5).unwrap();
    let bases = DnaSequence::parse(&genome).unwrap().concrete().unwrap();
    reference.add(bases, SnpSet::default()).unwrap();
    let sites = Sites {
        specificity: Some(&reference),
        ..Sites::default()
    };
    same(
        &DesignConfig::default(),
        &EngineSettings::default(),
        &sequence,
        sites,
    );
}

#[test]
fn with_probes_and_a_mispriming_library() {
    let mut with_probe = 0;
    for seed in 100..112 {
        let sequence = random_dna(1200, seed);
        let config = DesignConfig {
            product_size_ranges: vec![90..=220],
            probe: Some(ProbeConfig::default()),
            ..DesignConfig::default()
        };
        let repeat = DnaSequence::parse(&sequence[200..500])
            .unwrap()
            .concrete()
            .unwrap();
        // 11, so that 12 nt shared with the repeat already reject a primer.
        let library = MisprimingLibrary::new(vec![repeat], 11.0).unwrap();
        let sites = Sites {
            library: Some(&library),
            ..Sites::default()
        };
        let settings = EngineSettings::default();
        same(&config, &settings, &sequence, sites);
        let found = run(&config, &settings, &sequence, sites, false);
        let full = run(&config, &settings, &sequence, sites, true);
        for (pair, other) in found.pairs.iter().zip(&full.pairs) {
            assert_eq!(pair.probe, other.probe);
            let probe = pair.probe.as_ref().unwrap();
            with_probe += 1;
            // Inside the amplicon, clear of both primers.
            assert!(probe.start >= pair.left.range().end);
            assert!(probe.start + probe.len <= pair.right.range().start);
            assert!((65.0..=73.0).contains(&probe.tm_c));
            assert!(!probe.sequence.starts_with('G'));
            let count = |b| probe.sequence.chars().filter(|&c| c == b).count();
            assert!(count('C') >= count('G'), "{}", probe.sequence);
            let text = &sequence[probe.start..probe.start + probe.len];
            let complement: String = text
                .chars()
                .rev()
                .map(|c| match c {
                    'A' => 'T',
                    'C' => 'G',
                    'G' => 'C',
                    _ => 'A',
                })
                .collect();
            let expected = if probe.reverse {
                complement
            } else {
                text.into()
            };
            assert_eq!(probe.sequence, expected);
            // No primer from inside the library sequence.
            for range in [pair.left.range(), pair.right.range()] {
                assert!(
                    range.end <= 200 + 11 || range.start >= 500 - 11,
                    "{range:?}"
                );
            }
        }
    }
    assert!(with_probe > 20, "{with_probe}");
}

/// Large requests make the pool run short and take the paths that extend it.
#[test]
fn large_requests() {
    let mut extended = 0;
    for seed in 0..24 {
        let config = DesignConfig {
            product_size_ranges: vec![80..=240],
            ..DesignConfig::default()
        };
        let settings = EngineSettings {
            num_return: 12 + 4 * (seed as usize % 8), // at most 40
            pool_size: [44, 90, 500][seed as usize % 3],
            min_three_prime_distance: [0, 3, 9][seed as usize / 3 % 3],
            ..EngineSettings::default()
        };
        let sequence = random_dna(500 + 41 * seed as usize, 1000 + seed);
        same(&config, &settings, &sequence, Sites::default());
        let pairs = run(&config, &settings, &sequence, Sites::default(), false).pairs;
        for (i, a) in pairs.iter().enumerate() {
            for b in &pairs[i + 1..] {
                let apart = |x: usize, y: usize| x.abs_diff(y) >= settings.min_three_prime_distance;
                assert!(apart(a.left.range().end, b.left.range().end));
                assert!(apart(a.right.range().start, b.right.range().start));
            }
        }
        extended += usize::from(pairs.len() > settings.pool_size / 4);
    }
    assert!(extended > 8, "{extended}");
}

/// A pool that was extended and still falls short proves nothing optimal.
#[test]
fn short_results_from_an_extended_pool_are_not_called_optimal() {
    let config = DesignConfig {
        product_size_ranges: vec![80..=240],
        ..DesignConfig::default()
    };
    let settings = EngineSettings {
        num_return: 8,
        pool_size: 8,
        min_three_prime_distance: 25,
        ..EngineSettings::default()
    };
    let mut short = 0;
    for seed in 0..30 {
        let sequence = random_dna(300 + 13 * seed as usize, 500 + seed);
        let result = run(&config, &settings, &sequence, Sites::default(), false);
        if result.pairs.len() < 8 && !result.pairs.is_empty() {
            short += 1;
            assert!(!result.selection_optimal, "seed {seed}");
        }
    }
    assert!(short > 3, "{short}");
}

/// With the quality rules the lazy search still returns what the exhaustive one
/// does, and nothing that breaks them.
#[test]
fn quality_rules() {
    let mut found = 0;
    for seed in 0..30 {
        let config = DesignConfig {
            probe: (seed % 5 == 0).then(ProbeConfig::default),
            ..DesignConfig::default()
        };
        let quality = if seed % 2 == 0 {
            Quality::default()
        } else {
            Quality::relaxed()
        };
        let settings = EngineSettings {
            quality: Some(quality.clone()),
            pool_size: [5, 500][seed as usize % 3 / 2],
            ..EngineSettings::default()
        };
        let sequence = random_dna(700 + 29 * seed as usize, 300 + seed);
        same(&config, &settings, &sequence, Sites::default());
        for pair in run(&config, &settings, &sequence, Sites::default(), false).pairs {
            let bases = |s| DnaSequence::parse(s).unwrap().concrete().unwrap();
            let (a, b) = (bases(&pair.left_sequence), bases(&pair.right_sequence));
            for primer in [&a, &b] {
                let own = complementarity(primer, primer);
                assert!(own.any <= quality.max_self_any && own.end <= quality.max_self_end);
                let tail = primer.iter().rev().take(5);
                let gc = tail.filter(|x| matches!(x, Base::G | Base::C)).count();
                assert!(gc <= quality.max_end_gc);
            }
            let (forward, back) = (complementarity(&a, &b), complementarity(&b, &a));
            assert!(forward.any <= quality.max_cross_any);
            assert!(forward.end.max(back.end) <= quality.max_cross_end);
            for (primer, sequence) in [(pair.left, &a), (pair.right, &b)] {
                let tm = DuplexThermo::new(sequence, &quality.tm_chemistry).unwrap();
                assert!((f64::from(primer.tm_c) - tm.tm_c()).abs() < 1e-3);
                assert!((57.0..=63.0).contains(&tm.tm_c()));
            }
            found += 1;
        }
    }
    assert!(found > 50, "{found}");
}

/// Every returned primer and probe is free of hairpins at the limit.
#[test]
fn no_returned_oligo_keeps_a_hairpin_at_the_temperature_limit() {
    // The default limit is the annealing temperature, 55 °C here.
    for (limit, temp_c) in [
        (HairpinLimit::default(), 55.0),
        (HairpinLimit::Celsius(47.0), 47.0),
    ] {
        no_hairpin_at(limit, temp_c);
    }
}

fn no_hairpin_at(limit: HairpinLimit, temp_c: f64) {
    let hot = DimerScoringMode::ReactionConditions { temp_c };
    let model = EnergyModel::new(&Chemistry::default(), hot).unwrap();
    let mut scratch = ThalScratchpad::new();
    let config = DesignConfig {
        probe: Some(ProbeConfig::default()),
        ..DesignConfig::default()
    };
    let mut checked = 0;
    for seed in 0..10 {
        let sequence = random_dna(1500, 900 + seed);
        let pairs = run(
            &config,
            &EngineSettings {
                hairpin_limit: limit,
                ..EngineSettings::default()
            },
            &sequence,
            Sites::default(),
            false,
        )
        .pairs;
        for pair in pairs {
            let probe = pair.probe.unwrap().sequence;
            for oligo in [
                pair.left_sequence.as_str(),
                pair.right_sequence.as_str(),
                &probe,
            ] {
                let bases = DnaSequence::parse(oligo).unwrap().concrete().unwrap();
                let fold = scratch.fold(&model, &bases).unwrap();
                assert!(fold.is_none_or(|f| f.dg >= 0.0), "{oligo}");
                checked += 1;
            }
        }
    }
    assert!(checked > 100, "{checked}");
}

/// Junction rules, with pools small enough to be extended.
#[test]
fn junction_rules() {
    for seed in 0..16 {
        let mode = [JunctionMode::Span, JunctionMode::Intron][seed as usize % 2];
        let config = DesignConfig {
            product_size_ranges: vec![80..=240],
            junction_rule: Some(JunctionRule::new(mode)),
            ..DesignConfig::default()
        };
        let settings = EngineSettings {
            num_return: 5 + seed as usize % 20,
            pool_size: [25, 90, 500][seed as usize % 3],
            ..EngineSettings::default()
        };
        let sequence = random_dna(700 + 53 * seed as usize, 2000 + seed);
        same(&config, &settings, &sequence, Sites::default());
    }
}
