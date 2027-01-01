//! The layer both bindings share.

use primerdesign_bindings::api::{Limits, Session};
use primerdesign_core::Chemistry;
use primerdesign_thermo::DuplexThermo;

#[test]
fn a_session_answers_like_the_libraries() {
    let chemistry = Chemistry::default();
    let session = Session::new(chemistry.clone()).unwrap();
    let oligo = "AGCGGATAACAATTTCACAC";
    let bases: Vec<_> = oligo
        .bytes()
        .filter_map(primerdesign_core::Base::from_ascii)
        .collect();
    let direct = DuplexThermo::new(&bases, &chemistry).unwrap().tm_c();
    assert_eq!(session.calc_tm(oligo).unwrap(), direct);
    assert!(
        session
            .hairpin("GGGCGCTTTTGCGCCC", None)
            .unwrap()
            .unwrap()
            .dg
            < -1.0
    );
    assert!(session.dimer("AAAA", "AAAA", None).unwrap().is_none());
    assert!(session.calc_tm("ACGTN").is_err());
    assert!(
        session
            .design("ACGT", (100, 300), 5, false, Limits::default(), None)
            .is_err()
    );
    let none = session
        .design(
            &"GATC".repeat(13),
            (40, 52),
            5,
            false,
            Limits::default(),
            None,
        )
        .unwrap();
    assert!(none.pairs.is_empty());
}

/// The default polymerase designs with the session's Mg2+, not its own.
#[test]
fn design_uses_the_magnesium_of_the_session() {
    let mut state = 1_u64;
    let template: String = (0..600)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect();
    for mg_mm in [1.5, 3.0, 6.0] {
        let chemistry = Chemistry {
            mg_mm,
            ..Chemistry::default()
        };
        let session = Session::new(chemistry).unwrap();
        let design = session
            .design(&template, (100, 300), 3, false, Limits::default(), None)
            .unwrap();
        assert!(!design.pairs.is_empty(), "{mg_mm}");
        for pair in design.pairs {
            // The engine keeps single precision.
            let tm = session.calc_tm(&pair.left).unwrap();
            assert!((pair.left_tm - tm).abs() < 1e-4, "{mg_mm}: {tm}");
        }
    }
}

#[test]
fn design_takes_the_primer_limits() {
    let mut state = 5_u64;
    let template: String = (0..600)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect();
    let session = Session::new(Chemistry::default()).unwrap();
    let design = |limits| session.design(&template, (100, 300), 3, false, limits, None);
    let pairs = design(Limits {
        gc_clamp: Some(2),
        max_poly_x: Some(3),
        ..Limits::default()
    })
    .unwrap()
    .pairs;
    assert!(!pairs.is_empty());
    for primer in pairs.iter().flat_map(|p| [&p.left, &p.right]) {
        assert!(
            primer[primer.len() - 2..]
                .bytes()
                .all(|b| b"GC".contains(&b))
        );
    }
    // An optimum outside the GC bounds, 20 to 80 %, is refused.
    let outside = Limits {
        opt_gc: Some(90.0),
        ..Limits::default()
    };
    assert!(design(outside).is_err());
}
