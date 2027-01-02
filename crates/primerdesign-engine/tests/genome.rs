//! Pair specificity against a reference genome.

use primerdesign_core::{Chemistry, DesignConfig, Junction, JunctionMode, JunctionRule, SeqTarget};
use primerdesign_engine::{DesignResult, Designer, EngineSettings, PrimerPair, Sites};
use primerdesign_masker::Genome;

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

fn design(template: &str, genome: &Genome, exhaustive: bool) -> DesignResult {
    let settings = EngineSettings {
        exhaustive_statistics: exhaustive,
        ..EngineSettings::default()
    };
    let sites = Sites {
        genome: Some(genome),
        ..Sites::default()
    };
    let target = SeqTarget {
        sequence: template.to_owned(),
        ..SeqTarget::default()
    };
    Designer::new(&DesignConfig::default(), &Chemistry::default(), &settings)
        .unwrap()
        .design(&target, sites, None)
        .unwrap()
}

fn genome(parts: &[&str]) -> (Genome, String) {
    let text = parts.concat();
    let fasta = format!(">g\n{text}\n");
    (Genome::read(fasta.as_bytes(), None).unwrap(), text)
}

fn reverse_complement(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// Every product of the pair, found base by base with the default criteria:
/// 4 mismatches, 1 among the last 5 bases, 4000 bp.
fn products(text: &str, pair: &PrimerPair) -> usize {
    let text = text.as_bytes();
    let (mut plus, mut minus) = (Vec::new(), Vec::new());
    for primer in [&pair.left_sequence, &pair.right_sequence] {
        let primer = primer.as_bytes();
        let reverse = reverse_complement(primer);
        for (at, window) in text.windows(primer.len()).enumerate() {
            let binds = |wanted: &[u8], last: std::ops::Range<usize>| {
                let differ = |i: &usize| window[*i] != wanted[*i];
                (0..wanted.len()).filter(differ).count() <= 4 && last.filter(differ).count() <= 1
            };
            if binds(primer, primer.len() - 5..primer.len()) {
                plus.push((at, primer.len()));
            }
            if binds(&reverse, 0..5) {
                minus.push((at, primer.len()));
            }
        }
    }
    let mut found = 0;
    for &(p, plus_len) in &plus {
        for &(m, minus_len) in &minus {
            found += usize::from(m >= p + plus_len && m + minus_len - p <= 4000);
        }
    }
    found
}

fn keys(r: &DesignResult) -> Vec<(u32, u32, u8, u8, Option<bool>)> {
    r.pairs
        .iter()
        .map(|p| {
            (
                p.left.start,
                p.right.start,
                p.left.len,
                p.right.len,
                p.in_reference,
            )
        })
        .collect()
}

#[test]
fn a_single_copy_template_is_found() {
    let template = random_dna(600, 1);
    let (g, text) = genome(&[&random_dna(100_000, 2), &template, &random_dna(100_000, 3)]);
    let got = design(&template, &g, false);
    assert_eq!(got.pairs.len(), 5);
    for pair in &got.pairs {
        assert_eq!(pair.in_reference, Some(true));
        assert_eq!(products(&text, pair), 1);
    }
}

#[test]
fn pairs_avoid_a_diverged_copy() {
    let template = random_dna(600, 1);
    let mut copy = template[..400].to_owned().into_bytes();
    // 2 % divergence.
    for i in (25..copy.len()).step_by(50) {
        copy[i] = if copy[i] == b'A' { b'C' } else { b'A' };
    }
    let copy = String::from_utf8(copy).unwrap();
    let (g, text) = genome(&[
        &random_dna(50_000, 2),
        &template,
        &random_dna(20_000, 4),
        &copy,
        &random_dna(50_000, 3),
    ]);
    let got = design(&template, &g, false);
    assert!(!got.pairs.is_empty() && got.pair_stats.off_target > 0);
    for pair in &got.pairs {
        assert_eq!(pair.in_reference, Some(true));
        assert_eq!(products(&text, pair), 1);
    }
    assert_eq!(keys(&got), keys(&design(&template, &g, true)));
}

#[test]
fn an_exact_duplicate_leaves_no_pair() {
    let template = random_dna(400, 1);
    let spacer = random_dna(20_000, 2);
    let (g, _) = genome(&[&template, &spacer, &template]);
    let got = design(&template, &g, false);
    assert!(got.pairs.is_empty());
    assert!(got.pair_stats.off_target + got.pair_stats.unspecific_primers > 0);
}

#[test]
fn a_foreign_template_is_reported_absent() {
    let (g, _) = genome(&[&random_dna(100_000, 2)]);
    let template = random_dna(600, 9);
    let got = design(&template, &g, false);
    assert_eq!(got.pairs.len(), 5);
    assert!(got.pairs.iter().all(|p| p.in_reference == Some(false)));
    assert_eq!(keys(&got), keys(&design(&template, &g, true)));
}

fn transcripts(records: &[(&str, &str)]) -> Genome {
    let mut text = String::new();
    for (gene, s) in records {
        text += &format!(">NM x ({gene}), mRNA\n{s}\n");
    }
    Genome::read_transcripts(text.as_bytes(), None).unwrap()
}

#[test]
fn splice_variants_are_allowed_and_other_genes_are_not() {
    let template = random_dna(600, 1);
    // A variant with an extra exon in the middle.
    let variant = [&template[..300], &random_dna(90, 5), &template[300..]].concat();
    let variants = transcripts(&[("A", &template), ("A", &variant)]);
    let got = design(&template, &variants, false);
    assert_eq!(got.pairs.len(), 5);
    assert!(got.pairs.iter().all(|p| p.in_reference == Some(true)));
    // The same with the chromosomes, which must hold one product at most.
    let (mut both, _) = genome(&[&random_dna(50_000, 2), &template]);
    both.append(variants);
    assert_eq!(keys(&design(&template, &both, false)), keys(&got));
    // The same copy in another gene rules everything out.
    let other = transcripts(&[("A", &template), ("B", &template)]);
    assert!(design(&template, &other, false).pairs.is_empty());
    // A variant is not enough without one of the intended size: only the pairs
    // on one side of the extra exon remain.
    let skipped = transcripts(&[("A", &variant)]);
    for pair in design(&template, &skipped, false).pairs {
        let inside = pair.right.start < 300 || pair.left.start >= 300;
        assert!(inside, "{pair:?}");
    }
}

/// A design over a transcript of 600 nt whose exons meet in the middle, where
/// the genome has 1500 bp more.
fn across_exons(mode: JunctionMode, genome: &Genome, exhaustive: bool) -> DesignResult {
    let config = DesignConfig {
        junction_rule: Some(JunctionRule::new(mode)),
        ..DesignConfig::default()
    };
    let settings = EngineSettings {
        exhaustive_statistics: exhaustive,
        ..EngineSettings::default()
    };
    let target = SeqTarget {
        sequence: random_dna(600, 1),
        junctions: vec![Junction {
            position: 300,
            intron_len: Some(1500),
        }],
        ..SeqTarget::default()
    };
    let sites = Sites {
        genome: Some(genome),
        ..Sites::default()
    };
    Designer::new(&config, &Chemistry::default(), &settings)
        .unwrap()
        .design(&target, sites, None)
        .unwrap()
}

#[test]
fn junction_rules_tell_the_locus_from_a_processed_pseudogene() {
    let transcript = random_dna(600, 1);
    let (first, second) = transcript.split_at(300);
    let (intron, flank) = (random_dna(1500, 7), random_dna(50_000, 2));
    let (locus, _) = genome(&[&flank, first, &intron, second, &flank[..20_000]]);
    // Across the long intron the locus itself is the one harmless product.
    let got = across_exons(JunctionMode::Intron, &locus, false);
    assert_eq!(got.pairs.len(), 5);
    assert!(got.pairs.iter().all(|p| p.in_reference == Some(true)));
    assert_eq!(
        keys(&got),
        keys(&across_exons(JunctionMode::Intron, &locus, true))
    );
    // A primer across the junction has nothing to bind to on the locus.
    let got = across_exons(JunctionMode::Span, &locus, false);
    assert_eq!(got.pairs.len(), 5);
    assert!(got.pairs.iter().all(|p| p.in_reference == Some(false)));
    assert_eq!(
        keys(&got),
        keys(&across_exons(JunctionMode::Span, &locus, true))
    );
    // A copy without the intron amplifies from genomic DNA as the cDNA does.
    let (copy, _) = genome(&[&flank, &transcript, &flank[..20_000]]);
    let (both, _) = genome(&[
        &flank,
        first,
        &intron,
        second,
        &flank[..20_000],
        &transcript,
        &flank[30_000..],
    ]);
    for mode in [JunctionMode::Span, JunctionMode::Intron] {
        for reference in [&copy, &both] {
            let got = across_exons(mode, reference, false);
            assert!(got.pairs.is_empty(), "{mode:?}");
            assert!(got.pair_stats.off_target + got.pair_stats.unspecific_primers > 0);
        }
    }
}
