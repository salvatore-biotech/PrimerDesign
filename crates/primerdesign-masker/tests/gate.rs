//! Milestone 3 gate: files, masking, variants and specificity.

// A list of variant intervals with a single entry is intentional.
#![allow(clippy::single_range_in_vec_init)]

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use primerdesign_core::{Base, DnaSequence, PrimerError};
use primerdesign_masker::{
    FailureModel, KmerList, Mask, MaskExtent, Masker, OffTarget, ReferenceScan, SnpSet,
    SpecificityChecker, Strand, canonical, encode, read_counts, reverse_complement, write_list,
};
use proptest::prelude::*;

fn bases(s: &str) -> Vec<Base> {
    DnaSequence::parse(s).unwrap().concrete().unwrap()
}

/// A fresh directory for one test, under the build's own temporary folder.
fn scratch(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("{name}-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

// F05: no fixed path buffers. Components are limited by the filesystem, so the
// length comes from nesting.
#[test]
fn paths_longer_than_500_characters_work() {
    let mut dir = scratch("long-path");
    while dir.as_os_str().len() <= 600 {
        dir.push("a".repeat(100));
    }
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("list_11.pdkmer");
    write_list(&path, 11, [(5, 3)]).unwrap();
    assert!(path.as_os_str().len() > 500);
    let list = KmerList::open(&path).unwrap();
    assert_eq!(list.table().unwrap().frequency(5), Some(3));
    let missing = dir.join("absent");
    match KmerList::open(&missing) {
        Err(PrimerError::Io { path, .. }) => assert_eq!(path, missing),
        other => panic!("{other:?}"),
    }
}

#[test]
fn truncated_and_corrupt_files_are_errors() {
    let dir = scratch("corrupt");
    let good = dir.join("good");
    write_list(&good, 8, (0..100).map(|w| (w, 2))).unwrap();
    let data = std::fs::read(&good).unwrap();
    let bad = dir.join("bad");
    for len in [0, 1, 8, 23, 24, 25, data.len() - 12, data.len() - 1] {
        std::fs::write(&bad, &data[..len]).unwrap();
        match KmerList::open(&bad) {
            Err(PrimerError::CorruptIndex { path, .. }) => assert_eq!(path.unwrap(), bad),
            other => panic!("{len}: {other:?}"),
        }
    }
    std::fs::write(&bad, [0xff; 100]).unwrap();
    assert!(KmerList::open(&bad).is_err());
    assert!(KmerList::open(&dir).is_err());
    // Sizes are consistent but the order is not: opens, fails verification.
    let mut shuffled = data.clone();
    shuffled[24..32].copy_from_slice(&90u64.to_le_bytes());
    std::fs::write(&bad, &shuffled).unwrap();
    assert!(KmerList::open(&bad).unwrap().verify().is_err());
}

#[test]
fn writing_merges_both_strands_and_replaces_open_lists_safely() {
    let dir = scratch("write");
    let path = dir.join("list");
    let word = encode(&bases("AAAACCCC")).unwrap();
    write_list(
        &path,
        8,
        [(word, 2), (reverse_complement(word, 8), 5), (7, 0)],
    )
    .unwrap();
    let old = KmerList::open(&path).unwrap();
    old.verify().unwrap();
    assert_eq!(old.table().unwrap().len(), 1);
    assert_eq!(old.table().unwrap().frequency(word), Some(7));
    // Windows does not let a mapped file be replaced.
    if cfg!(windows) {
        return;
    }
    write_list(&path, 8, [(word, 9)]).unwrap();
    assert_eq!(old.table().unwrap().frequency(word), Some(7));
    let new = KmerList::open(&path).unwrap();
    assert_eq!(new.table().unwrap().frequency(word), Some(9));
    // Nothing temporary is left behind.
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
    assert!(write_list(&path, 8, [(1 << 16, 1)]).is_err());
    assert!(write_list(&path, 0, []).is_err());
    assert!(write_list(&path, 33, []).is_err());
}

#[test]
fn text_counts_are_parsed_strictly() {
    let good = "ACGT\t3\n\n aaaa 4 \r\n";
    assert_eq!(
        read_counts(good.as_bytes(), 4).unwrap(),
        vec![(encode(&bases("ACGT")).unwrap(), 3), (0, 4)]
    );
    let endless = "A".repeat(5000);
    for bad in [
        "ACG 1",
        "ACGN 1",
        "ACGT",
        "ACGT -1",
        "ACGT 1 2",
        "ACGT 4294967296",
        &endless,
    ] {
        assert!(read_counts(bad.as_bytes(), 4).is_err(), "{bad:.20}");
    }
}

#[test]
fn model_reproduces_the_published_equation() {
    let model = FailureModel::default();
    let expected = |z: f64| z.exp() / (1.0 + z.exp());
    assert!((model.probability(1, 1) - expected(-4.336)).abs() < 1e-12);
    assert_eq!(model.probability(0, 0), model.probability(1, 1));
    let z = -4.336 + 0.1772 * 1000f64.ln() + 0.239 * 50f64.ln();
    assert!((model.probability(1000, 50) - expected(z)).abs() < 1e-12);
    let broken = FailureModel {
        cutoff: f64::NAN,
        ..model
    };
    assert!(broken.validate().is_err());
}

/// Lists in which one 16-mer site and its 3' 11-mers are very frequent.
fn masker(dir: &Path, site: &str, extent: MaskExtent) -> Masker {
    let site = bases(site);
    let (p11, p16) = (dir.join("11"), dir.join("16"));
    let forward_end = encode(&site[5..]).unwrap();
    write_list(&p11, 11, [(forward_end, 100_000)]).unwrap();
    write_list(&p16, 16, [(encode(&site).unwrap(), 1000)]).unwrap();
    Masker::new(
        KmerList::open(p11).unwrap(),
        KmerList::open(p16).unwrap(),
        FailureModel::default(),
        extent,
    )
    .unwrap()
}

#[test]
fn masking_is_strand_specific_and_marks_the_3_prime_end() {
    let site = "GATTACAGATTACAGG";
    let template = DnaSequence::parse(format!("TTTTT{site}CCCCC")).unwrap();
    let m = masker(&scratch("mask"), site, MaskExtent::ThreePrimeBase);
    let mask = m.mask(&template).unwrap();
    // Only the 11-mer at the forward primer's 3' end is frequent.
    let on: Vec<usize> = (0..mask.forward.len())
        .filter(|&i| mask.forward[i])
        .collect();
    assert_eq!(on, [20]);
    assert!(mask.reverse.iter().all(|&x| !x));
    // The reverse complemented template mirrors the two strands.
    let mirrored = m.mask(&template.reverse_complement()).unwrap();
    let mut back = mirrored.reverse.clone();
    back.reverse();
    assert_eq!(back, mask.forward);

    let window = masker(&scratch("window"), site, MaskExtent::Window);
    let mask = window.mask(&template).unwrap();
    assert_eq!(mask.forward.iter().filter(|&&x| x).count(), 16);
}

#[test]
fn masking_skips_short_and_degenerate_templates() {
    let site = "GATTACAGATTACAGG";
    let m = masker(&scratch("degenerate"), site, MaskExtent::ThreePrimeBase);
    for text in [
        "",
        "ACGT",
        "GATTACAGATTACAG",
        "GATTACAGATTNCAGG",
        "GATTACAGATTRCAGG",
    ] {
        let template = DnaSequence::parse(text).unwrap();
        assert_eq!(
            m.mask(&template).unwrap(),
            Mask::clear(text.len()),
            "{text}"
        );
    }
}

#[test]
fn lists_of_the_wrong_length_are_refused() {
    let dir = scratch("wrong-k");
    write_list(dir.join("a"), 12, []).unwrap();
    write_list(dir.join("b"), 16, []).unwrap();
    let open = |name: &str| KmerList::open(dir.join(name)).unwrap();
    let result = Masker::new(
        open("a"),
        open("b"),
        FailureModel::default(),
        MaskExtent::default(),
    );
    assert!(matches!(result, Err(PrimerError::InvalidParameter { .. })));
}

#[test]
fn snps_mask_both_strands() {
    let snps = SnpSet::new(&[8..9, 2..4, 3..6], 10).unwrap();
    for (position, expected) in [(1, false), (2, true), (5, true), (6, false), (8, true)] {
        assert_eq!(snps.contains(position), expected, "{position}");
    }
    assert!(snps.overlaps(0..3) && !snps.overlaps(6..8) && !snps.overlaps(3..3));
    let mut mask = Mask::clear(10);
    snps.apply(&mut mask, 1);
    assert_eq!(mask.forward, mask.reverse);
    assert_eq!(mask.forward.iter().filter(|&&x| x).count(), 5);
    assert!(SnpSet::new(&[9..11], 10).is_err());
    assert!(SnpSet::new(&[4..4], 10).is_err());
}

#[test]
fn off_targets_respect_mismatches_variants_and_the_3_prime_end() {
    let primer = bases("ACGTTGCAAC");
    //                   exact       | 1 mismatch at 3' | minus strand
    let reference = bases("TTACGTTGCAACTTACGTTGCAAGTTGTTGCAACGTTT");
    let mut scan = ReferenceScan::new(1, 0).unwrap();
    scan.add(reference.clone(), SnpSet::default()).unwrap();
    let found = scan.sites(&primer, 10).unwrap();
    let site = |position, strand, mismatches| OffTarget {
        sequence: 0,
        position,
        strand,
        mismatches,
    };
    assert_eq!(
        found.sites,
        [
            site(2, Strand::Plus, 0),
            site(4, Strand::Minus, 1),
            site(14, Strand::Plus, 1),
            site(26, Strand::Minus, 0),
        ]
    );
    assert!(!found.truncated);
    assert!(scan.sites(&primer, 2).unwrap().truncated);

    let mut strict = ReferenceScan::new(1, 1).unwrap();
    strict.add(reference.clone(), SnpSet::default()).unwrap();
    // Only the site with the mismatch on the last base is lost.
    assert_eq!(strict.sites(&primer, 10).unwrap().sites.len(), 3);

    // A variant under the mismatch makes the site exact.
    let mut variant = ReferenceScan::new(0, 0).unwrap();
    let len = reference.len();
    assert!(
        variant
            .add(reference.clone(), SnpSet::new(&[0..1], len + 1).unwrap())
            .is_err()
    );
    variant
        .add(reference, SnpSet::new(&[23..24], len).unwrap())
        .unwrap();
    assert!(
        variant
            .sites(&primer, 10)
            .unwrap()
            .sites
            .contains(&site(14, Strand::Plus, 0))
    );

    assert!(ReferenceScan::new(3, 0).is_err());
    assert!(scan.sites(&[], 1).is_err());
    assert!(scan.sites(&[Base::N, Base::A], 1).is_err());
}

fn word_of(length: usize) -> impl Strategy<Value = Vec<Base>> {
    proptest::collection::vec(
        prop_oneof![Just(Base::A), Just(Base::C), Just(Base::G), Just(Base::T)],
        length,
    )
}

proptest! {
    #[test]
    fn reverse_complement_of_words_matches_bases(word in (1usize..=32).prop_flat_map(word_of)) {
        let k = word.len();
        let flipped: Vec<Base> = word.iter().rev().map(|b| b.complement()).collect();
        let code = encode(&word).unwrap();
        prop_assert_eq!(reverse_complement(code, k), encode(&flipped).unwrap());
        prop_assert_eq!(canonical(code, k), canonical(encode(&flipped).unwrap(), k));
    }

    #[test]
    fn lookups_match_a_hash_map(entries in proptest::collection::vec((0u64..65536, 1u32..50), 0..200),
                                probes in proptest::collection::vec(0u64..65536, 50)) {
        let dir = scratch("lookups");
        static SERIAL: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        let path = dir.join(SERIAL.fetch_add(1, std::sync::atomic::Ordering::Relaxed).to_string());
        let mut expected: HashMap<u64, u32> = HashMap::new();
        for &(w, c) in &entries {
            *expected.entry(canonical(w, 8)).or_default() += c;
        }
        write_list(&path, 8, entries.iter().copied()).unwrap();
        let list = KmerList::open(&path).unwrap();
        list.verify().unwrap();
        for w in probes.into_iter().chain(entries.iter().map(|e| e.0)) {
            prop_assert_eq!(list.table().unwrap().frequency(w), expected.get(&canonical(w, 8)).copied());
        }
    }
}

#[test]
fn loaded_lists_survive_truncation_of_the_file() {
    let path = scratch("load").join("list");
    write_list(&path, 8, [(5, 3)]).unwrap();
    let list = KmerList::load(&path).unwrap();
    std::fs::File::options()
        .write(true)
        .open(&path)
        .unwrap()
        .set_len(0)
        .unwrap();
    assert_eq!(list.table().unwrap().frequency(5), Some(3));
    assert!(KmerList::load(&path).is_err());
}

#[test]
fn limits_of_words_counts_and_primers() {
    assert!(encode(&[Base::T; 32]).is_some());
    assert!(encode(&[Base::T; 33]).is_none());
    let path = scratch("saturate").join("list");
    write_list(&path, 8, [(5, u32::MAX), (5, 2)]).unwrap();
    let list = KmerList::open(&path).unwrap();
    assert_eq!(list.table().unwrap().frequency(5), Some(u32::MAX));
    let mut scan = ReferenceScan::new(2, 0).unwrap();
    scan.add(bases("ACGT"), SnpSet::default()).unwrap();
    assert!(scan.sites(&bases("AC"), 9).is_err());
    assert!(scan.sites(&bases("ACG"), 9).is_ok());
}

#[test]
fn touching_snps_merge_and_cover_the_primer_3_prime_end() {
    let touching = SnpSet::new(&[2..4, 4..6], 10).unwrap();
    assert_eq!(touching, SnpSet::new(&[2..6], 10).unwrap());
    let snp = SnpSet::new(&[5..6], 10).unwrap();
    let mut mask = Mask::clear(10);
    snp.apply(&mut mask, 3);
    let on = |strand: &[bool]| (0..10).filter(|&i| strand[i]).collect::<Vec<_>>();
    assert_eq!(on(&mask.forward), [5, 6, 7]);
    assert_eq!(on(&mask.reverse), [3, 4, 5]);
}

// The cutoff itself is allowed: only probabilities above it are masked.
#[test]
fn a_probability_equal_to_the_cutoff_is_not_masked() {
    let dir = scratch("cutoff");
    write_list(dir.join("11"), 11, []).unwrap();
    write_list(dir.join("16"), 16, []).unwrap();
    let base = FailureModel::default();
    let template = DnaSequence::parse("GATTACAGATTACAGG").unwrap();
    for (cutoff, masked) in [(base.probability(0, 0), false), (0.0, true)] {
        let masker = Masker::new(
            KmerList::open(dir.join("11")).unwrap(),
            KmerList::open(dir.join("16")).unwrap(),
            FailureModel { cutoff, ..base },
            MaskExtent::default(),
        )
        .unwrap();
        let mask = masker.mask(&template).unwrap();
        assert_eq!(mask.forward[15], masked);
        assert_eq!(mask.reverse[0], masked);
    }
    let huge = FailureModel {
        weight_11: 1e308,
        ..base
    };
    assert!(huge.validate().is_err());
}
