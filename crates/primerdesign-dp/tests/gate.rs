//! Milestone 2 gate and audit regressions, through the public API.

use primerdesign_core::{Base, Chemistry, DnaSequence, PrimerError};
use primerdesign_dp::{
    AlignMode, DimerScoringMode, DpalMode, DpalScores, DpalScratchpad, EnergyModel, SeedStrand,
    ThalScratchpad, seed_hits,
};
use primerdesign_thermo::{
    DuplexThermo, GAS_CONSTANT, KELVIN_OFFSET, NnParam, T37_KELVIN, adjusted_entropy,
    dangling_end_3p, dangling_end_5p, owczarzy_correction, terminal_mismatch,
    von_ahsen_sodium_equivalent_mm,
};
use proptest::prelude::*;

fn bases(s: &str) -> Vec<Base> {
    DnaSequence::parse(s).unwrap().concrete().unwrap()
}

/// Like `bases`, keeping `N`.
fn with_n(s: &str) -> Vec<Base> {
    s.chars()
        .map(|c| match c {
            'A' => Base::A,
            'C' => Base::C,
            'G' => Base::G,
            'T' => Base::T,
            _ => Base::N,
        })
        .collect()
}

fn reverse_complement(s: &[Base]) -> Vec<Base> {
    s.iter().rev().map(|b| b.complement()).collect()
}

fn model(mode: DimerScoringMode) -> EnergyModel {
    EnergyModel::new(&Chemistry::default(), mode).unwrap()
}

const CI: DimerScoringMode = DimerScoringMode::ConditionIndependent37C;
const AT_60: DimerScoringMode = DimerScoringMode::ReactionConditions { temp_c: 60.0 };

proptest! {
    #![proptest_config(ProptestConfig::with_cases(10_000))]

    #[test]
    fn heterodimer_is_symmetric_and_finite(
        a in "[ACGT]{1,30}",
        b in "[ACGT]{1,30}",
        reaction in any::<bool>(),
    ) {
        let model = model(if reaction { AT_60 } else { CI });
        let (a, b) = (bases(&a), bases(&b));
        let mut pad = ThalScratchpad::new();
        let ab = pad.dimer(&model, &a, &b, AlignMode::Any).unwrap();
        let ba = pad.dimer(&model, &b, &a, AlignMode::Any).unwrap();
        match (ab, ba) {
            (Some(x), Some(y)) => {
                prop_assert!((x.dg - y.dg).abs() <= 1e-12);
                prop_assert!(x.dg.is_finite() && x.dh.is_finite() && x.ds.is_finite());
                prop_assert!(x.tm_c.is_none_or(f64::is_finite));
            }
            (None, None) => {}
            other => prop_assert!(false, "{other:?}"),
        }
    }
}

proptest! {
    #[test]
    fn folds_are_finite_and_pairs_are_nested(s in "[ACGTN]{1,60}") {
        let s: Vec<Base> = s.bytes().map(|b| Base::from_ascii(b).unwrap()).collect();
        let mut pad = ThalScratchpad::new();
        let found = pad.fold(&model(AT_60), &s).unwrap();
        if let Some(f) = found {
            prop_assert!(f.dg.is_finite());
            prop_assert_eq!(f.base_pairs, pad.pairs().len());
        }
        for &(i, j) in pad.pairs() {
            prop_assert!(j >= i + 4 && s[i].complement() == s[j]);
            for &(k, l) in pad.pairs() {
                prop_assert!(!(i < k && k < j && j < l), "pseudoknot");
            }
        }
    }

    #[test]
    fn dpal_modes_agree(a in "[ACGTN]{1,40}", b in "[ACGTN]{1,40}") {
        let parse = |s: &str| s.bytes().map(|c| Base::from_ascii(c).unwrap()).collect::<Vec<_>>();
        let (a, b) = (parse(&a), parse(&b));
        let mut pad = DpalScratchpad::new();
        let s = DpalScores::default();
        for mode in [DpalMode::Local, DpalMode::End3] {
            let score = pad.score(s, &a, &b, mode).unwrap();
            prop_assert_eq!(score, pad.align(s, &a, &b, mode).unwrap());
            prop_assert!(score >= 0);
        }
        let local = pad.score(s, &a, &b, DpalMode::Local).unwrap();
        prop_assert_eq!(local, pad.score(s, &b, &a, DpalMode::Local).unwrap());
    }
}

#[test]
fn perfect_duplex_tm_agrees_with_duplex_thermo() {
    let a = bases("AGCGTACCTGAAGTCATGCA");
    let b = reverse_complement(&a);
    for chemistry in [
        Chemistry::default(),
        Chemistry {
            dmso_pct: 5.0,
            ..Chemistry::default()
        },
        Chemistry {
            template_nm: 10.0,
            ..Chemistry::default()
        },
    ] {
        let model = EnergyModel::new(&chemistry, AT_60).unwrap();
        let mut pad = ThalScratchpad::new();
        let dp = pad.dimer(&model, &a, &b, AlignMode::Any).unwrap().unwrap();
        let exact = DuplexThermo::new(&a, &chemistry).unwrap();
        assert_eq!(dp.base_pairs, a.len());
        assert!((dp.tm_c.unwrap() - exact.tm_c()).abs() < 1e-9);
    }
}

#[test]
fn self_complementary_dimer_gets_the_symmetry_term() {
    let a = bases("CGCGAATTCGCG");
    let mut pad = ThalScratchpad::new();
    let dp = pad
        .dimer(&model(CI), &a, &a, AlignMode::Any)
        .unwrap()
        .unwrap();
    let exact = DuplexThermo::new(&a, &Chemistry::default()).unwrap();
    assert!((dp.dg - exact.delta_g37_1m()).abs() < 1e-9);
}

#[test]
fn hairpin_is_found_with_its_stem() {
    let s = bases("GCGCGCTTTTGCGCGC");
    let mut pad = ThalScratchpad::new();
    let f = pad.fold(&model(CI), &s).unwrap().unwrap();
    assert_eq!(f.base_pairs, 6);
    assert_eq!(pad.pairs()[0], (0, 15));
    assert!(f.dg < -5.0 && f.tm_c.unwrap() > 60.0);
}

#[test]
fn three_way_junction_is_found() {
    // Two strong hairpins inside one outer helix.
    let s = bases("GCGGCGAAGGCCGTTTTCGGCCAAGACCGCTTTTGCGGTCAACGCCGC");
    let mut pad = ThalScratchpad::new();
    let f = pad.fold(&model(CI), &s).unwrap().unwrap();
    assert!(f.dg < -10.0, "{f:?}");
    let pairs = pad.pairs();
    assert!(pairs.contains(&(0, s.len() - 1)), "{pairs:?}");
    assert!(
        pairs.contains(&(8, 21)) || pairs.contains(&(9, 20)),
        "{pairs:?}"
    );
}

#[test]
fn end3_requires_the_3_prime_base() {
    let a = bases("GGGGCCTTTTTT");
    let b = bases("GGCCCC");
    let mut pad = ThalScratchpad::new();
    let any = pad
        .dimer(&model(CI), &a, &b, AlignMode::Any)
        .unwrap()
        .unwrap();
    assert!(pad.pairs().iter().all(|&(i, _)| i < a.len() - 1));
    let end = pad.dimer(&model(CI), &a, &b, AlignMode::End3).unwrap();
    if let Some(end) = end {
        assert!(end.dg > any.dg);
        assert_eq!(pad.pairs().last().unwrap().0, a.len() - 1);
    }
}

#[test]
fn template_window_and_mispriming() {
    let primer = bases("AGCGTACCTGAAGTCATGCA");
    let filler = "TTTTTTTTTT".repeat(20);
    let template = bases(&format!(
        "{filler}TGCATGACTTCAGGTACGCT{filler}AGCGTACCTGAAGTCATGCA{filler}"
    ));
    let mut pad = ThalScratchpad::new();
    let hits: Vec<_> = seed_hits(&primer, &template, 6).unwrap().collect();
    assert!(hits.iter().any(|h| h.strand == SeedStrand::Given));
    assert!(hits.iter().any(|h| h.strand == SeedStrand::Complement));
    let (best, hit) = pad
        .mispriming(&model(AT_60), &primer, &template, 6)
        .unwrap()
        .unwrap();
    assert_eq!(best.base_pairs, primer.len());
    assert!(hit.position >= 200);

    let folded = pad
        .fold_window(&model(CI), &template, 200..220, 150)
        .unwrap();
    assert_eq!(folded.window, 50..370);
    assert!(folded.site_paired <= 20);
}

// F11/F12: no size limits from static buffers; 1 nt inputs work.
#[test]
fn degenerate_inputs_are_handled() {
    let mut thal = ThalScratchpad::new();
    let mut dpal = DpalScratchpad::new();
    let one = bases("A");
    let long = vec![Base::A; 5000];
    assert!(
        thal.dimer(&model(CI), &one, &one, AlignMode::Any)
            .unwrap()
            .is_none()
    );
    assert!(thal.fold(&model(CI), &one).unwrap().is_none());
    assert_eq!(
        dpal.score(DpalScores::default(), &one, &bases("T"), DpalMode::Local)
            .unwrap(),
        100
    );
    assert_eq!(
        dpal.score(DpalScores::default(), &long, &one, DpalMode::Local)
            .unwrap(),
        0
    );
    assert!(matches!(
        thal.dimer(&model(CI), &long, &long, AlignMode::Any),
        Err(PrimerError::SequenceTooLong { .. })
    ));
    assert!(matches!(
        thal.fold(&model(CI), &long),
        Err(PrimerError::SequenceTooLong { .. })
    ));
    assert!(thal.dimer(&model(CI), &[], &one, AlignMode::Any).is_err());
    assert!(seed_hits(&one, &long, 2).is_err());
}

#[test]
fn scoring_modes_differ_as_specified() {
    let a = bases("GCGCATGCGC");
    let chemistry = Chemistry::default();
    let mut pad = ThalScratchpad::new();
    let ci = pad
        .dimer(&model(CI), &a, &a, AlignMode::Any)
        .unwrap()
        .unwrap();
    let salty = Chemistry {
        k_mm: 500.0,
        dmso_pct: 10.0,
        ..chemistry
    };
    let other = EnergyModel::new(&salty, CI).unwrap();
    let ci_salty = pad.dimer(&other, &a, &a, AlignMode::Any).unwrap().unwrap();
    assert_eq!(ci.dg, ci_salty.dg);
    assert_eq!(ci.temp_c, 37.0);
    let hot = pad
        .dimer(&model(AT_60), &a, &a, AlignMode::Any)
        .unwrap()
        .unwrap();
    assert!(hot.dg > ci.dg);
    assert!(
        EnergyModel::new(
            &chemistry,
            DimerScoringMode::ReactionConditions { temp_c: f64::NAN }
        )
        .is_err()
    );
}

/// ΔG of the duplex `top`/`bottom` in the condition-independent mode.
fn ci_dg(top: &str, bottom: &str) -> (f64, usize) {
    let mut pad = ThalScratchpad::new();
    let found = pad
        .dimer(&model(CI), &bases(top), &bases(bottom), AlignMode::Any)
        .unwrap()
        .unwrap();
    (found.dg, found.base_pairs)
}

// Each end term against the published table, with its arguments written out.
#[test]
fn dangling_ends_and_terminal_mismatch_enter_in_the_right_orientation() {
    let core = "GCGCAGTCGG";
    let strand = bases(core);
    let other = String::from_iter(
        reverse_complement(&strand)
            .iter()
            .map(|b| b"ACGTN"[*b as usize] as char),
    );
    let blunt = DuplexThermo::new(&strand, &Chemistry::default())
        .unwrap()
        .delta_g37_1m();
    let (first, last) = (strand[0], strand[strand.len() - 1]);
    let at = |p: NnParam| p.delta_g(T37_KELVIN);

    let (dg, pairs) = ci_dg(&format!("{core}A"), &other);
    assert_eq!(pairs, core.len());
    assert!((dg - blunt - at(dangling_end_3p(last, Base::A).unwrap())).abs() < 1e-9);

    let (dg, pairs) = ci_dg(&format!("A{core}"), &other);
    assert_eq!(pairs, core.len());
    assert!((dg - blunt - at(dangling_end_5p(first, Base::A).unwrap())).abs() < 1e-9);

    let (dg, pairs) = ci_dg(&format!("{core}A"), &format!("C{other}"));
    assert_eq!(pairs, core.len());
    let mismatch = terminal_mismatch(last, Base::A, last.complement(), Base::C).unwrap();
    assert!((dg - blunt - at(mismatch)).abs() < 1e-9);
}

// Eq. 5: ΔS changes by 0.368·ln[Na+] per stack.
#[test]
fn reaction_dg_carries_the_published_salt_term_per_stack() {
    let a = bases("GCGCAGTCGG");
    let b = reverse_complement(&a);
    let chemistry = Chemistry::default();
    let at_37 = model(DimerScoringMode::ReactionConditions { temp_c: 37.0 });
    let mut pad = ThalScratchpad::new();
    let found = pad.dimer(&at_37, &a, &b, AlignMode::Any).unwrap().unwrap();
    let sodium = von_ahsen_sodium_equivalent_mm(&chemistry) * 1e-3;
    let salt = -T37_KELVIN * 0.368 * (a.len() - 1) as f64 * sodium.ln() / 1000.0;
    let blunt = DuplexThermo::new(&a, &chemistry).unwrap().delta_g37_1m();
    assert!((found.dg - blunt - salt).abs() < 1e-9);
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(2_000))]

    // A restriction of the search can never give a more stable structure.
    #[test]
    fn end3_is_never_more_stable_than_any(a in "[ACGT]{8,24}", b in "[ACGT]{8,24}") {
        let (a, b) = (bases(&a), bases(&b));
        let chemistry = Chemistry { dmso_pct: 10.0, ..Chemistry::default() };
        let hot = EnergyModel::new(&chemistry, AT_60).unwrap();
        let mut pad = ThalScratchpad::new();
        for model in [model(CI), model(AT_60), hot] {
            let any = pad.dimer(&model, &a, &b, AlignMode::Any).unwrap();
            let end = pad.dimer(&model, &a, &b, AlignMode::End3).unwrap();
            if let Some(end) = end {
                prop_assert!(end.dg >= any.unwrap().dg - 1e-9);
            }
        }
    }

    // Whenever both modes pick the same pairs, the reaction Tm must be
    // Owczarzy's correction of the 1 M entropy: no salt left from ranking.
    #[test]
    fn reaction_tm_removes_the_ranking_salt(a in "[GC]{6,10}[ACGT]{0,8}", tail in "[ACGT]{0,4}") {
        let a = bases(&a);
        let mut b = reverse_complement(&a);
        b.extend(bases(&format!("{tail}A")));
        let chemistry = Chemistry::default();
        let mut pad = ThalScratchpad::new();
        let ci = pad.dimer(&model(CI), &a, &b, AlignMode::Any).unwrap().unwrap();
        let ci_pairs = pad.pairs().to_vec();
        let hot = pad.dimer(&model(AT_60), &a, &b, AlignMode::Any).unwrap().unwrap();
        if ci_pairs == pad.pairs() {
            let gc = ci_pairs.iter().filter(|p| matches!(a.get(p.0), Some(Base::G | Base::C)));
            // Pairs are reported as (a, b) whatever the internal order.
            let salt = owczarzy_correction(
                gc.count() as f64 / ci_pairs.len() as f64,
                ci_pairs.len(),
                chemistry.monovalent_molar(),
                chemistry.free_mg_molar(),
            )
            .unwrap();
            let ds = adjusted_entropy(ci.dh, ci.ds, salt.inverse_kelvin);
            let c = chemistry.dna_nm * 1e-9 / 4.0;
            let tm = ci.dh * 1000.0 / (ds + GAS_CONSTANT * c.ln()) - KELVIN_OFFSET;
            prop_assert!((hot.tm_c.unwrap() - tm).abs() < 1e-9);
        }
    }

    // The traced columns, with the gaps they imply, reproduce the score.
    #[test]
    fn dpal_traceback_reproduces_its_score(a in "[ACGTN]{1,40}", b in "[ACGTN]{1,40}", end3 in any::<bool>()) {
        let (a, b) = (with_n(&a), with_n(&b));
        let scores = DpalScores::default();
        let mode = if end3 { DpalMode::End3 } else { DpalMode::Local };
        let mut pad = DpalScratchpad::new();
        let score = pad.align(scores, &a, &b, mode).unwrap();
        prop_assert_eq!(score, pad.score(scores, &a, &b, mode).unwrap());
        let mut total = 0;
        for (n, &(i, j)) in pad.pairs().iter().enumerate() {
            total += if a[i] == Base::N || b[j] == Base::N {
                scores.unknown
            } else if a[i] == b[j].complement() {
                scores.pair
            } else {
                scores.mismatch
            };
            if let Some(&(pi, pj)) = n.checked_sub(1).and_then(|p| pad.pairs().get(p)) {
                total += scores.gap * ((i - pi - 1) + (pj - j - 1)) as i32;
            }
        }
        prop_assert_eq!(total, score);
    }
}

#[test]
fn dpal_extreme_scores_do_not_overflow() {
    let scores = DpalScores {
        pair: i32::MAX,
        mismatch: i32::MIN,
        unknown: i32::MIN,
        gap: i32::MIN,
    };
    let (a, b) = (bases("ACGTACGT"), bases("ACGTACGT"));
    let mut pad = DpalScratchpad::new();
    assert_eq!(
        pad.align(scores, &a, &b, DpalMode::Local).unwrap(),
        i32::MAX
    );
}

// The reported site and pairs are in template coordinates, on either strand.
#[test]
fn mispriming_reports_the_best_site_where_it_is() {
    let primer = bases("AGCGTACCTGAAGTCATGCA");
    let site = "AGCGTACCTGAAGTCATGCA";
    let revcomp = "TGCATGACTTCAGGTACGCT";
    // The same site with a mismatch in the middle binds less well.
    let weaker = "TGCATGACTTAAGGTACGCT";
    let filler = |n: usize| "T".repeat(n);
    let mut pad = ThalScratchpad::new();
    for total in [120, 900] {
        let template = bases(&format!("{}{revcomp}{}", filler(60), filler(total - 80)));
        let (found, hit) = pad
            .mispriming(&model(AT_60), &primer, &template, 5)
            .unwrap()
            .unwrap();
        assert_eq!(found.base_pairs, 20);
        assert_eq!((hit.position, hit.strand), (60, SeedStrand::Given));
        let expected: Vec<_> = (0..20).map(|p| (p, 79 - p)).collect();
        assert_eq!(pad.pairs(), expected);
    }
    let template = bases(&format!(
        "{}{weaker}{}{site}{}",
        filler(100),
        filler(300),
        filler(100)
    ));
    let (_, hit) = pad
        .mispriming(&model(AT_60), &primer, &template, 5)
        .unwrap()
        .unwrap();
    assert_eq!((hit.position, hit.strand), (435, SeedStrand::Complement));
    assert_eq!(pad.pairs().last(), Some(&(19, 439)));
    assert_eq!(pad.pairs().first(), Some(&(0, 420)));
}

// A 4 nt bulge needs the template kept beyond the primer's length.
#[test]
fn mispriming_window_is_padded_for_bulges() {
    let primer = bases("GCGGCCGACGAGCCGTGCGC");
    let bound = reverse_complement(&primer);
    let mut template = vec![Base::T; 300];
    template.extend_from_slice(&bound[..10]);
    template.extend(bases("TTTT"));
    template.extend_from_slice(&bound[10..]);
    template.extend(vec![Base::T; 300]);
    let mut pad = ThalScratchpad::new();
    let (found, _) = pad
        .mispriming(&model(CI), &primer, &template, 5)
        .unwrap()
        .unwrap();
    assert_eq!(found.base_pairs, 20);
}

#[test]
fn mispriming_merges_dense_seeds() {
    let primer = vec![Base::T; 20];
    let template = vec![Base::A; 50_000];
    let mut pad = ThalScratchpad::new();
    let (found, _) = pad
        .mispriming(&model(CI), &primer, &template, 4)
        .unwrap()
        .unwrap();
    assert_eq!(found.base_pairs, 20);
}

#[test]
fn unfavorable_structure_does_not_count_as_a_paired_site() {
    let template = bases("GCTTTGC");
    let mut pad = ThalScratchpad::new();
    let folded = pad.fold_window(&model(CI), &template, 0..7, 150).unwrap();
    assert!(folded.structure.unwrap().dg > 0.0);
    assert_eq!(folded.site_paired, 0);
}

// An `N` in a loop counts as a zero mismatch instead of forbidding the hairpin.
#[test]
fn n_next_to_a_stem_keeps_the_hairpin() {
    let mut pad = ThalScratchpad::new();
    let f = pad
        .fold(&model(CI), &with_n("GCGCGCNTTTGCGCGC"))
        .unwrap()
        .unwrap();
    assert_eq!(f.base_pairs, 6);
    assert!(f.dg < -5.0);
}

/// Reaction Tm rebuilt from the condition-independent ΔH and ΔS of the same
/// structure: any ranking salt left in the Tm breaks the equality.
fn check_reaction_tm(a: &str, b: &str) {
    let (a, b) = (bases(a), bases(b));
    let chemistry = Chemistry::default();
    let mut pad = ThalScratchpad::new();
    let ci = pad
        .dimer(&model(CI), &a, &b, AlignMode::Any)
        .unwrap()
        .unwrap();
    let ci_pairs = pad.pairs().to_vec();
    let hot = pad
        .dimer(&model(AT_60), &a, &b, AlignMode::Any)
        .unwrap()
        .unwrap();
    assert_eq!(ci_pairs, pad.pairs());
    let gc = ci_pairs
        .iter()
        .filter(|p| matches!(a[p.0], Base::G | Base::C));
    let salt = owczarzy_correction(
        gc.count() as f64 / ci_pairs.len() as f64,
        ci_pairs.len(),
        chemistry.monovalent_molar(),
        chemistry.free_mg_molar(),
    )
    .unwrap();
    let ds = adjusted_entropy(ci.dh, ci.ds, salt.inverse_kelvin);
    let c = chemistry.dna_nm * 1e-9 / if a == b { 1.0 } else { 4.0 };
    let tm = ci.dh * 1000.0 / (ds + GAS_CONSTANT * c.ln()) - KELVIN_OFFSET;
    assert!((hot.tm_c.unwrap() - tm).abs() < 1e-9, "{a:?} {b:?}");
}

#[test]
fn reaction_tm_is_free_of_ranking_salt_in_every_loop_type() {
    let (left, right) = ("GCGGCAGCGC", "CCGCGACGGC");
    let partner = |mid: &str| {
        let (l, r) = (bases(left), bases(right));
        let text = |s: &[Base]| {
            String::from_iter(
                reverse_complement(s)
                    .iter()
                    .map(|b| b"ACGTN"[*b as usize] as char),
            )
        };
        format!("{}{mid}{}", text(&r), text(&l))
    };
    // Single mismatch, tandem G·T, and a general 3x3 loop.
    for (top, bottom) in [("A", "A"), ("GG", "TT"), ("AAA", "AAA")] {
        check_reaction_tm(&format!("{left}{top}{right}"), &partner(bottom));
    }
}

// One strand pairing with itself uses C_T, palindrome or not.
#[test]
fn homodimer_tm_uses_the_total_concentration() {
    check_reaction_tm("GCGGCAGCTGCCGCAA", "GCGGCAGCTGCCGCAA");
    let palindrome = bases("CGCGAATTCGCG");
    let mut pad = ThalScratchpad::new();
    let found = pad
        .dimer(&model(AT_60), &palindrome, &palindrome, AlignMode::Any)
        .unwrap()
        .unwrap();
    let exact = DuplexThermo::new(&palindrome, &Chemistry::default()).unwrap();
    assert!((found.tm_c.unwrap() - exact.tm_c()).abs() < 1e-9);
}

// DMSO moves ΔG by ΔH·δ/T, and ΔG stays consistent with ΔH and ΔS.
#[test]
fn cosolvent_shift_of_delta_g_is_first_order_in_tm() {
    let a = bases("AGCGTACCTGAAGTCATGCA");
    let b = reverse_complement(&a);
    let chemistry = Chemistry {
        dmso_pct: 10.0,
        ..Chemistry::default()
    };
    let mut pad = ThalScratchpad::new();
    let dry = pad
        .dimer(&model(AT_60), &a, &b, AlignMode::Any)
        .unwrap()
        .unwrap();
    let wet_model = EnergyModel::new(&chemistry, AT_60).unwrap();
    let wet = pad
        .dimer(&wet_model, &a, &b, AlignMode::Any)
        .unwrap()
        .unwrap();
    let kelvin = 60.0 + KELVIN_OFFSET;
    let delta = -chemistry.dmso_factor * chemistry.dmso_pct;
    assert!((wet.dg - dry.dg - dry.dh * delta / kelvin).abs() < 1e-9);
    assert!((wet.dg - (wet.dh - kelvin * wet.ds / 1000.0)).abs() < 1e-9);
}

// Only the paired bases of the site are counted, not the whole structure.
#[test]
fn site_paired_counts_only_the_site() {
    let template = bases("GCGCGCTTTTGCGCGC");
    let mut pad = ThalScratchpad::new();
    let folded = pad.fold_window(&model(CI), &template, 0..3, 150).unwrap();
    assert_eq!(folded.structure.unwrap().base_pairs, 6);
    assert_eq!(folded.site_paired, 3);
}
