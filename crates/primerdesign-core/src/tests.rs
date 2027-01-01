//! Unit tests of the core types.

use crate::*;
use proptest::prelude::*;

#[test]
fn iupac_masks_and_complements() {
    for &letter in b"ACGTRYSWKMBDHVN" {
        let code = IupacBase::from_ascii(letter).unwrap();
        assert_eq!(code.to_ascii(), letter);
        assert_eq!(code.complement().complement(), code);
        let complements: Vec<Base> = code.complement().expand().collect();
        assert!(code.expand().all(|b| complements.contains(&b.complement())));
    }
    assert!(IupacBase::from_ascii(b'U').is_none());
    assert!(IupacBase::from_ascii(0).is_none());
}

#[test]
fn poly_x_counts_n_as_the_worst_case() {
    let run = |s| DnaSequence::parse(s).unwrap().max_poly_x();
    assert_eq!(run("AAANAAAC"), 7);
    assert_eq!(run("GGCC"), 2);
    assert_eq!(run("NNNN"), 4);
    assert_eq!(run(""), 0);
}

#[test]
fn oversized_interval_list_is_rejected_before_parsing() {
    let config = DesignConfig {
        max_intervals: 3,
        ..DesignConfig::default()
    };
    let target = SeqTarget {
        sequence: "!".into(),
        introns: (0..4).map(|i| i..i + 1).collect(),
        ..SeqTarget::default()
    };
    assert!(matches!(
        target.validate(&config),
        Err(PrimerError::TooManyIntervals {
            what: "intron",
            count: 4,
            max: 3
        })
    ));
}

#[test]
#[allow(clippy::reversed_empty_ranges, clippy::single_range_in_vec_init)]
fn bad_intervals_and_short_templates() {
    let config = DesignConfig::default();
    let mut target = SeqTarget {
        sequence: "A".repeat(30),
        targets: vec![5..3],
        ..SeqTarget::default()
    };
    assert!(matches!(
        target.validate(&config),
        Err(PrimerError::RangeOutOfBounds { .. })
    ));
    target.targets = vec![0..31];
    assert!(target.validate(&config).is_err());
    target.sequence = "ACG".into();
    assert!(matches!(
        target.validate(&config),
        Err(PrimerError::SequenceTooShort { .. })
    ));
}

#[test]
fn inconsistent_annotations_are_reported() {
    let target = SeqTarget {
        sequence: "A".repeat(200),
        included_region: Some(0..50),
        targets: std::iter::once(60..70).collect(),
        ..SeqTarget::default()
    };
    let normalized = target.normalize(&DesignConfig::default()).unwrap();
    assert_eq!(
        normalized.warnings,
        vec![
            Warning::TargetOutsideIncludedRegion { index: 0 },
            Warning::IncludedRegionShorterThanProducts,
        ]
    );
}

#[test]
fn types_are_send_and_sync() {
    fn check<T: Send + Sync>() {}
    check::<Chemistry>();
    check::<DesignConfig>();
    check::<SeqTarget>();
    check::<PrimerError>();
}

proptest! {
    #[test]
    fn reverse_complement_is_an_involution(s in "[ACGTRYSWKMBDHVNacgtn]{0,100}") {
        let seq = DnaSequence::parse(&s).unwrap();
        prop_assert_eq!(seq.reverse_complement().reverse_complement(), seq);
    }
}

#[test]
fn gc_optimum_and_clamp_are_validated() {
    let check = |change: fn(&mut DesignConfig)| {
        let mut config = DesignConfig::default();
        change(&mut config);
        match config.validate() {
            Ok(()) => None,
            Err(PrimerError::InvalidParameter { name, .. }) => Some(name),
            Err(other) => panic!("{other:?}"),
        }
    };
    assert_eq!(check(|_| {}), None);
    assert_eq!(check(|c| c.opt_gc_percent = 20.0), None);
    assert_eq!(check(|c| c.opt_gc_percent = 19.0), Some("gc_percent"));
    assert_eq!(check(|c| c.opt_gc_percent = 81.0), Some("gc_percent"));
    assert_eq!(check(|c| c.opt_gc_percent = f64::NAN), Some("gc_percent"));
    assert_eq!(check(|c| c.gc_clamp = 0), None);
    assert_eq!(check(|c| c.gc_clamp = c.primer_len.min), None);
    assert_eq!(
        check(|c| c.gc_clamp = c.primer_len.min + 1),
        Some("gc_clamp")
    );
}
