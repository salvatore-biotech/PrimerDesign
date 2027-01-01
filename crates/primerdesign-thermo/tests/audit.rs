//! Regression tests for the audit defects covered by this milestone.

use primerdesign_core::{
    Base, Chemistry, DMSO_FACTOR_CHESTER_MARSHAK, DesignConfig, DnaSequence, FreeMgModel,
    MAX_EXPANDED_BASES, PolymeraseProfile, PrimerError, SeqTarget, TmModel,
};
use primerdesign_thermo::{
    Concentration, DuplexThermo, LoopKind, SaltRegime, T37_KELVIN, hairpin_loop, internal_mismatch,
    loop_dg37, owczarzy_correction, primer_tm_c, special_hairpin, tables, terminal_mismatch,
    tm_range_c, von_ahsen_sodium_equivalent_mm,
};
use proptest::prelude::*;

fn bases(s: &str) -> Vec<Base> {
    DnaSequence::parse(s).unwrap().concrete().unwrap()
}

const PRIMER: &str = "AGCGTACCTGAAGTCATGCA";

// F02: the length term of the 2008 equations must not vanish.
#[test]
fn f02_divalent_length_term_is_floating_point() {
    for (mon, mg, regime) in [
        (0.05, 0.000_1, SaltRegime::Monovalent),
        (0.05, 0.001_5, SaltRegime::Mixed),
        (0.001, 0.01, SaltRegime::Divalent),
        (0.0, 0.0015, SaltRegime::Divalent),
    ] {
        let short = owczarzy_correction(0.5, 8, mon, mg).unwrap();
        let long = owczarzy_correction(0.5, 40, mon, mg).unwrap();
        assert_eq!(short.regime, regime);
        if regime != SaltRegime::Monovalent {
            assert!((short.inverse_kelvin - long.inverse_kelvin).abs() > 1e-6);
        }
    }
    // Divalent regime written out by hand (Owczarzy 2008, eq. 16).
    let (mg, n, f_gc): (f64, usize, f64) = (0.01, 20, 0.4);
    let ln = mg.ln();
    let expected = 3.92e-5 - 9.11e-6 * ln
        + f_gc * (6.26e-5 + 1.42e-5 * ln)
        + (-4.82e-4 + 5.25e-4 * ln + 8.31e-5 * ln * ln) / 38.0;
    let got = owczarzy_correction(f_gc, n, 0.0, mg).unwrap();
    assert!((got.inverse_kelvin - expected).abs() < 1e-15);
}

#[test]
fn f08_zero_ionic_strength_is_an_error() {
    let none = Chemistry {
        k_mm: 0.0,
        mg_mm: 0.0,
        dntp_mm: 0.0,
        ..Chemistry::default()
    };
    // All Mg2+ chelated counts as zero too.
    let chelated = Chemistry {
        k_mm: 0.0,
        mg_mm: 0.8,
        ..Chemistry::default()
    };
    for chemistry in [none, chelated] {
        assert!(matches!(
            DuplexThermo::new(&bases(PRIMER), &chemistry),
            Err(PrimerError::ZeroIonicStrength)
        ));
    }
    assert!(matches!(
        owczarzy_correction(0.5, 20, 0.0, 0.0),
        Err(PrimerError::ZeroIonicStrength)
    ));
}

#[test]
fn f08_non_finite_inputs_are_rejected() {
    for bad in [f64::NAN, f64::INFINITY, -1.0] {
        let chemistry = Chemistry {
            k_mm: bad,
            ..Chemistry::default()
        };
        assert!(DuplexThermo::new(&bases(PRIMER), &chemistry).is_err());
    }
    let t = DuplexThermo::new(&bases(PRIMER), &Chemistry::default()).unwrap();
    for bad in [f64::NAN, f64::INFINITY, -273.15] {
        assert!(t.delta_g_at(bad).is_err());
        assert!(t.fraction_bound(bad).is_err());
    }
}

#[test]
fn f10_sequences_below_two_nt_are_errors() {
    for s in ["", "A"] {
        for model in [
            TmModel::NearestNeighbor,
            TmModel::LegacyGcAbove { max_nn_len: 0 },
        ] {
            assert!(matches!(
                primer_tm_c(&bases(s), &Chemistry::default(), model),
                Err(PrimerError::SequenceTooShort { .. })
            ));
        }
    }
}

#[test]
fn f10_no_jump_between_35_and_38_nt() {
    let long = "AGCGTACCTGAAGTCATGCAGGTACCATGAAGCTTGCA";
    let chemistry = Chemistry::default();
    let tm = |n: usize, model| primer_tm_c(&bases(&long[..n]), &chemistry, model).unwrap();
    let nn = TmModel::NearestNeighbor;
    assert_eq!(DesignConfig::default().tm_model, nn);
    // Independent nearest-neighbor values (Biopython 1.89, same chemistry): the
    // default model follows them on both sides of 36 nt.
    for (n, expected) in [(35, 72.4220), (36, 72.7421), (37, 74.1296), (38, 74.7772)] {
        assert!((tm(n, nn) - expected).abs() < 0.05, "{n}: {}", tm(n, nn));
    }
    // The legacy model is opt-in and leaves the NN curve above its threshold.
    let legacy = TmModel::LegacyGcAbove { max_nn_len: 36 };
    assert_eq!(tm(36, legacy), tm(36, nn));
    assert!((tm(37, legacy) - tm(37, nn)).abs() > 1.0);
}

#[test]
fn regime_boundaries() {
    let regime = |ratio: f64| {
        let mon = 0.05;
        owczarzy_correction(0.5, 20, mon, (ratio * mon).powi(2))
            .unwrap()
            .regime
    };
    assert_eq!(regime(0.2199), SaltRegime::Monovalent);
    assert_eq!(regime(0.2201), SaltRegime::Mixed);
    assert_eq!(regime(5.999), SaltRegime::Mixed);
    assert_eq!(regime(6.001), SaltRegime::Divalent);
}

#[test]
fn numerical_residues_and_absurd_values_are_rejected() {
    let residue = Chemistry {
        k_mm: 0.0,
        mg_mm: 0.1 + 0.2,
        dntp_mm: 0.3,
        ..Chemistry::default()
    };
    let trace = Chemistry {
        k_mm: 1e-9,
        mg_mm: 0.0,
        ..Chemistry::default()
    };
    for c in [residue, trace] {
        assert!(matches!(c.validate(), Err(PrimerError::ZeroIonicStrength)));
    }
    for c in [
        Chemistry {
            na_mm: 1e308,
            ..Chemistry::default()
        },
        Chemistry {
            dna_nm: 1e30,
            ..Chemistry::default()
        },
        Chemistry {
            free_mg_model: FreeMgModel::Equilibrium { ka: 1e300 },
            ..Chemistry::default()
        },
    ] {
        assert!(c.validate().is_err());
    }
    let config = DesignConfig {
        polymerase: PolymeraseProfile::Custom {
            ta_offset_c: 0.0,
            salt_override: Some(primerdesign_core::SaltOverride {
                mg_mm: Some(f64::NAN),
                ..Default::default()
            }),
        },
        ..DesignConfig::default()
    };
    assert!(config.validate().is_err());
}

#[test]
fn legacy_formula_follows_the_chelation_model() {
    let linear = Chemistry {
        k_mm: 0.0,
        mg_mm: 0.8,
        ..Chemistry::default()
    };
    let equilibrium = Chemistry {
        free_mg_model: FreeMgModel::Equilibrium { ka: 3e4 },
        ..linear.clone()
    };
    let legacy = TmModel::LegacyGcAbove { max_nn_len: 0 };
    assert!(primer_tm_c(&bases(PRIMER), &equilibrium, legacy).is_ok());
}

#[test]
fn degenerate_expansions_are_bounded() {
    let huge = DnaSequence::parse(format!("{}{}", "N".repeat(10), "A".repeat(100_000))).unwrap();
    assert!(matches!(
        huge.expansions(2_000_000),
        Err(PrimerError::TooManyExpansions { .. })
    ));
    let all: Vec<_> = DnaSequence::parse("RAY")
        .unwrap()
        .expansions(4)
        .unwrap()
        .collect();
    let expected: Vec<_> = ["AAC", "AAT", "GAC", "GAT"].map(bases).to_vec();
    assert_eq!(all, expected);
    assert!(DnaSequence::parse("").unwrap().expansions(1).is_err());
    let long = DnaSequence::parse(vec![b'A'; MAX_EXPANDED_BASES + 1]).unwrap();
    assert!(matches!(
        long.expansions(1),
        Err(PrimerError::SequenceTooLong { .. })
    ));
}

#[test]
fn terminal_mismatches_are_their_own_table() {
    use Base::{A, T};
    let terminal = terminal_mismatch(A, A, T, A).unwrap();
    assert_eq!((terminal.dh, terminal.ds), (-3.1, -7.8));
    let internal = internal_mismatch(A, A, T, A).unwrap();
    assert_eq!((internal.dh, internal.ds), (1.2, 1.7));
}

#[test]
fn f20_modern_defaults() {
    let c = Chemistry::default();
    assert_eq!(c.dmso_factor, 0.75);
    assert_eq!(
        (c.mg_mm, c.dntp_mm, c.na_mm + c.k_mm, c.dna_nm),
        (1.5, 0.8, 50.0, 250.0)
    );
    c.validate().unwrap();
}

#[test]
fn f20_cosolvents_shift_tm_and_stay_coherent() {
    let base = DuplexThermo::new(&bases(PRIMER), &Chemistry::default()).unwrap();
    let chemistry = Chemistry {
        dmso_pct: 5.0,
        formamide_pct: 2.0,
        ..Chemistry::default()
    };
    let t = DuplexThermo::new(&bases(PRIMER), &chemistry).unwrap();
    assert!((base.tm_c() - t.tm_c() - (5.0 * 0.75 + 2.0 * 0.65)).abs() < 1e-9);
    let primer3_like = Chemistry {
        dmso_factor: DMSO_FACTOR_CHESTER_MARSHAK,
        ..chemistry.clone()
    };
    let old = DuplexThermo::new(&bases(PRIMER), &primer3_like).unwrap();
    assert!((base.tm_c() - old.tm_c() - (5.0 * 0.6 + 2.0 * 0.65)).abs() < 1e-9);
    assert!((t.fraction_bound(t.tm_c()).unwrap() - 0.5).abs() < 1e-9);
    assert!(t.delta_g_at(60.0).unwrap() > base.delta_g_at(60.0).unwrap());
    // ΔG°37 at 1 M Na+ ignores the reaction.
    assert_eq!(t.delta_g37_1m(), base.delta_g37_1m());
}

#[test]
fn f20_polymerase_presets() {
    let c = Chemistry::default();
    for (preset, mg) in [
        (PolymeraseProfile::StandardTaq, 1.5),
        (PolymeraseProfile::NebQ5, 2.0),
        (PolymeraseProfile::Phusion, 1.5),
    ] {
        assert_eq!(preset.apply(&c).unwrap().mg_mm, mg);
    }
    // Taq keeps the Mg2+ the user sets; the two others impose their own.
    let six = Chemistry { mg_mm: 6.0, ..c };
    for (preset, mg) in [
        (PolymeraseProfile::StandardTaq, 6.0),
        (PolymeraseProfile::NebQ5, 2.0),
        (PolymeraseProfile::Phusion, 1.5),
    ] {
        assert_eq!(preset.apply(&six).unwrap().mg_mm, mg);
    }
    let ta = |p: PolymeraseProfile, n| p.annealing_temperature_c(60.0, n).unwrap();
    assert_eq!(ta(PolymeraseProfile::StandardTaq, 20), 55.0);
    assert_eq!(ta(PolymeraseProfile::NebQ5, 20), 63.0);
    assert_eq!(ta(PolymeraseProfile::Phusion, 20), 60.0);
    assert_eq!(ta(PolymeraseProfile::Phusion, 21), 63.0);
    let custom = PolymeraseProfile::Custom {
        ta_offset_c: 1.5,
        salt_override: None,
    };
    assert_eq!(ta(custom, 20), 61.5);
}

#[test]
fn f20_iupac_primers() {
    let seq = DnaSequence::parse("AGCGTACCTGRAGTCATGYA").unwrap();
    assert!(matches!(
        seq.concrete(),
        Err(PrimerError::AmbiguousBase { position: 10 })
    ));
    let (lo, hi) = tm_range_c(&seq, &Chemistry::default(), 16).unwrap();
    assert!(lo < hi);
    assert!(matches!(
        tm_range_c(&seq, &Chemistry::default(), 3),
        Err(PrimerError::TooManyExpansions { max: 3 })
    ));
}

#[test]
fn chelation_models() {
    let linear = Chemistry::default();
    assert!((linear.free_mg_molar() - 0.0007).abs() < 1e-12);
    let eq = Chemistry {
        free_mg_model: FreeMgModel::Equilibrium { ka: 3e4 },
        ..Chemistry::default()
    };
    let x = eq.free_mg_molar();
    // Mass balance: K = [MgdNTP] / ([Mg][dNTP]).
    let bound = 0.0015 - x;
    assert!((bound / (x * (0.0008 - bound)) / 3e4 - 1.0).abs() < 1e-9);
    assert!(x > linear.free_mg_molar());
    assert!(
        (von_ahsen_sodium_equivalent_mm(&linear) - (50.0 + 120.0 * 0.7f64.sqrt())).abs() < 1e-9
    );
}

#[test]
fn concentration_models() {
    let self_comp = DuplexThermo::new(&bases("CGCGAATTCGCG"), &Chemistry::default()).unwrap();
    assert!(matches!(
        self_comp.concentration(),
        Concentration::SelfComplementary(_)
    ));
    let unequal = Chemistry {
        template_nm: 10.0,
        ..Chemistry::default()
    };
    let t = DuplexThermo::new(&bases(PRIMER), &unequal).unwrap();
    assert!((t.concentration().effective_molar() - 245e-9).abs() < 1e-18);
    for d in [self_comp, t] {
        assert!((d.fraction_bound(d.tm_c()).unwrap() - 0.5).abs() < 1e-9);
    }
}

#[test]
fn loop_and_hairpin_lookups() {
    assert_eq!(loop_dg37(LoopKind::Hairpin, 3), Some(3.5));
    assert_eq!(loop_dg37(LoopKind::Hairpin, 2), None);
    assert_eq!(loop_dg37(LoopKind::Bulge, 1), Some(4.0));
    let extrapolated = loop_dg37(LoopKind::Internal, 40).unwrap();
    assert!((extrapolated - (6.6 + 2.44 * 1.9872e-3 * 310.15 * (40f64 / 30.0).ln())).abs() < 1e-12);
    assert!(special_hairpin(&bases("CGAAAG")).is_some());
    assert!(special_hairpin(&bases("CGAAG")).is_some());
    assert!(special_hairpin(&bases("CCCCCC")).is_none());
}

// Table S1 of the supplement: every bonus must give back the published numbers.
#[test]
fn special_loops_reproduce_table_s1() {
    let data = include_str!("../../../scripts/data/santalucia2004_table_s1.txt");
    let mut count = 0;
    for line in data.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split(' ').collect();
        let (dg, dh): (f64, f64) = (f[1].parse().unwrap(), f[2].parse().unwrap());
        let bonus = special_hairpin(&bases(f[0])).unwrap();
        assert!((bonus.delta_g(T37_KELVIN) - dg).abs() < 1e-9, "{line}");
        assert!((bonus.dh - dh).abs() < 1e-12, "{line}");
        count += 1;
    }
    assert_eq!(count, tables::TRILOOPS.len() + tables::TETRALOOPS.len());
    assert_eq!(
        (tables::TRILOOPS.len(), tables::TETRALOOPS.len()),
        (16, 115)
    );
    // The sign that was inverted: a loop more stable than its enthalpy.
    let stable = special_hairpin(&bases("ACTTGT")).unwrap();
    assert!(stable.ds > 4.0 && stable.delta_g(T37_KELVIN) < -1.2);
}

#[test]
fn hairpin_loop_follows_equations_8_to_10() {
    let dg = |s: &str| hairpin_loop(&bases(s)).unwrap().delta_g(T37_KELVIN);
    // Worked example of the paper: CGCAAG = +3.5 - 1.6 - 1.23 = +0.67.
    assert!((dg("CGCAAG") - 0.67).abs() < 0.05, "{}", dg("CGCAAG"));
    // Triloops: the A·T penalty applies, and only here.
    assert!((dg("ACCCT") - (3.5 + 0.5)).abs() < 1e-9);
    assert!((dg("GCCCC") - 3.5).abs() < 1e-9);
    assert!((dg("AGAAT") - (3.5 - 1.5 + 0.5)).abs() < 1e-9);
    // Special tetraloop closed by A·T: bonus, mismatch and the calibrated
    // 1.0 kcal/mol that the paper does not have.
    let mismatch = terminal_mismatch(Base::A, Base::G, Base::T, Base::A)
        .unwrap()
        .delta_g(T37_KELVIN);
    assert!((dg("AGAAAT") - (3.5 - 1.6 + mismatch + 1.0)).abs() < 1e-9);
    // Longer loops: length and mismatch only.
    let long = terminal_mismatch(Base::A, Base::C, Base::T, Base::C)
        .unwrap()
        .delta_g(T37_KELVIN);
    assert!((dg("ACCCCCT") - (3.3 + long)).abs() < 1e-9);
    // Complementary loop ends: no mismatch; special and A·T-closed, so 1.0,
    // and C·G ends in a loop of four, so -1.0.
    assert!((dg("ACTTGT") - (3.5 - 1.3 + 1.0 - 1.0)).abs() < 1e-9);
    // `N` next to the stem: no mismatch term.
    let with_n = hairpin_loop(&bases_or_n("ANCCCCT")).unwrap();
    assert!((with_n.delta_g(T37_KELVIN) - 3.3).abs() < 1e-9);
    for none in ["CAAG", "CAAAA", "NAAAG", "GAAAAT"] {
        assert!(hairpin_loop(&bases_or_n(none)).is_none(), "{none}");
    }
}

#[test]
fn every_watson_crick_closed_table_s1_loop_is_reachable() {
    let data = include_str!("../../../scripts/data/santalucia2004_table_s1.txt");
    let (mut reachable, mut gt_closed) = (0, 0);
    for line in data.lines().filter(|l| !l.starts_with('#')) {
        let seq = bases(line.split(' ').next().unwrap());
        let watson_crick = seq[0].complement() == seq[seq.len() - 1];
        assert_eq!(hairpin_loop(&seq).is_some(), watson_crick, "{line}");
        if watson_crick {
            reachable += 1;
        } else {
            gt_closed += 1;
        }
    }
    assert_eq!((reachable, gt_closed), (93, 38));
}

fn bases_or_n(s: &str) -> Vec<Base> {
    s.bytes().map(|b| Base::from_ascii(b).unwrap()).collect()
}

#[test]
fn f23_inputs_are_validated_first_and_never_modified() {
    let config = DesignConfig::default();
    let target = SeqTarget {
        id: "x".into(),
        sequence: "acgtacgtacgtacgtacgtacgtacgtacgt".into(),
        targets: vec![10..12, 2..4],
        excluded: vec![5..9, 8..10],
        ..SeqTarget::default()
    };
    let before = target.clone();
    let first = target.normalize(&config).unwrap();
    let second = target.normalize(&config).unwrap();
    assert_eq!(target, before);
    assert_eq!(first, second);
    assert_eq!(first.targets, vec![2..4, 10..12]);
    assert_eq!(first.excluded, vec![5..10]);

    // An invalid config is reported before the (also invalid) template.
    let bad = SeqTarget {
        sequence: "!!".into(),
        ..SeqTarget::default()
    };
    let mut broken = config.clone();
    broken.max_poly_x = 0;
    assert!(matches!(
        bad.normalize(&broken),
        Err(PrimerError::InvalidParameter {
            name: "max_poly_x",
            ..
        })
    ));
}

proptest! {
    #[test]
    fn duplex_is_strand_symmetric_and_finite(
        s in "[ACGT]{2,80}",
        k in 1.0f64..1000.0,
        mg in 0.0f64..20.0,
        dntp in 0.0f64..5.0,
        dmso in 0.0f64..15.0,
        temp in 0.0f64..100.0,
    ) {
        let chemistry = Chemistry { k_mm: k, mg_mm: mg, dntp_mm: dntp, dmso_pct: dmso, ..Chemistry::default() };
        let fwd = DnaSequence::parse(&s).unwrap();
        let a = DuplexThermo::new(&fwd.concrete().unwrap(), &chemistry).unwrap();
        let b = DuplexThermo::new(&fwd.reverse_complement().concrete().unwrap(), &chemistry).unwrap();
        prop_assert!((a.tm_c() - b.tm_c()).abs() < 1e-9);
        prop_assert!(a.tm_c().is_finite() && a.delta_g_at(temp).unwrap().is_finite());
        let theta = a.fraction_bound(temp).unwrap();
        prop_assert!((0.0..=1.0).contains(&theta));
    }

    #[test]
    fn parsing_never_panics(bytes in proptest::collection::vec(any::<u8>(), 0..64)) {
        let _ = DnaSequence::parse(&bytes);
    }
}

#[test]
fn without_free_magnesium_the_default_salt_term_is_equation_5() {
    let seq = bases("AGCGGATAACAATTTCACAC");
    let chemistry = Chemistry {
        mg_mm: 0.0,
        dntp_mm: 0.0,
        ..Chemistry::default()
    };
    let thermo = primerdesign_thermo::DuplexThermo::new(&seq, &chemistry).unwrap();
    let expected = 0.368 * 19.0 * 0.05_f64.ln();
    assert!((thermo.ds_salt() - expected).abs() < 1e-12);
    // With free Mg2+ the choice changes nothing.
    let other = Chemistry {
        monovalent_salt: primerdesign_core::MonovalentSalt::Owczarzy,
        ..Chemistry::default()
    };
    let tm = |c: &Chemistry| {
        primerdesign_thermo::DuplexThermo::new(&seq, c)
            .unwrap()
            .tm_c()
    };
    assert!((tm(&Chemistry::default()) - tm(&other)).abs() < 1e-12);
}
