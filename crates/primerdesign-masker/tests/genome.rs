//! The bit-parallel search against a base by base one.

use std::io::{BufReader, Write};
use std::sync::atomic::AtomicBool;

use primerdesign_core::{Base, PrimerError};
use primerdesign_masker::{Amplicon, Genome, Progress, Site, SiteSearch, Strand};
use proptest::prelude::*;

const BASES: [Base; 4] = [Base::A, Base::C, Base::G, Base::T];

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1);
        ((self.0 >> 33) as usize) % n
    }
}

/// Sequences with some `N`, as text.
fn contigs(rng: &mut Rng) -> Vec<Vec<u8>> {
    (0..1 + rng.below(5))
        .map(|_| {
            let len = match rng.below(3) {
                0 => 1 + rng.below(80),
                1 => 64 * (1 + rng.below(5)) + rng.below(3) - 1,
                _ => 500 + rng.below(1500),
            };
            (0..len)
                .map(|_| match rng.below(60) {
                    0 => b'N',
                    _ => b"ACGTacgt"[rng.below(8)],
                })
                .collect()
        })
        .collect()
}

fn fasta(contigs: &[Vec<u8>], width: usize, newline: &str) -> String {
    let mut out = String::new();
    for (i, c) in contigs.iter().enumerate() {
        out.push_str(&format!(">c{i} x>y{newline}"));
        for line in c.chunks(width) {
            out.push_str(std::str::from_utf8(line).unwrap());
            out.push_str(newline);
        }
    }
    out
}

fn base(byte: u8) -> Base {
    Base::from_ascii(byte).unwrap()
}

/// A slice of the genome on either strand with mutations, or random.
fn primer(rng: &mut Rng, contigs: &[Vec<u8>], len: usize) -> Vec<Base> {
    let mut out: Vec<Base> = match contigs.iter().find(|c| c.len() >= len) {
        Some(c) => {
            let start = match rng.below(4) {
                0 => 0,
                1 => c.len() - len,
                _ => rng.below(c.len() - len + 1),
            };
            c[start..start + len].iter().map(|&b| base(b)).collect()
        }
        None => Vec::new(),
    };
    out.resize_with(len, || BASES[rng.below(4)]);
    for b in &mut out {
        if *b == Base::N {
            *b = BASES[rng.below(4)];
        }
    }
    for _ in 0..rng.below(7) {
        let at = rng.below(len);
        out[at] = BASES[rng.below(4)];
    }
    if rng.below(2) == 0 {
        out = out.iter().rev().map(|b| b.complement()).collect();
    }
    out
}

/// `blast` adds the sites with up to 5 mismatches and an exact run of 7: in
/// sequences this short no other BLAST condition can fail.
fn naive(contigs: &[Vec<u8>], primer: &[Base], max: u8, blast: bool) -> Vec<Site> {
    let mut out = Vec::new();
    let mut offset = 0;
    let len = primer.len();
    for c in contigs {
        for (at, window) in c.windows(len).enumerate() {
            for strand in [Strand::Plus, Strand::Minus] {
                let (mut all, mut end, mut run, mut longest) = (0, 0, 0, 0);
                for from_end in 0..len {
                    let wanted = primer[len - 1 - from_end];
                    let same = match strand {
                        Strand::Plus => base(window[len - 1 - from_end]) == wanted,
                        Strand::Minus => base(window[from_end]) == wanted.complement(),
                    };
                    if !same {
                        all += 1;
                        end += u8::from(from_end < 5);
                    }
                    run = if same { run + 1 } else { 0 };
                    longest = longest.max(run);
                }
                if (all <= max || (blast && all <= 5 && longest >= 7)) && end <= 1 {
                    out.push(Site {
                        start: (offset + at) as u64,
                        strand,
                        mismatches: all,
                    });
                }
            }
        }
        offset += c.len() + 1;
    }
    out
}

fn naive_amplicons(
    contigs: &[Vec<u8>],
    sites: [(usize, &[Site]); 2],
    max_size: usize,
) -> Vec<Amplicon> {
    let contig = |at: u64| {
        let mut end = 0;
        contigs.iter().position(|c| {
            end += c.len() as u64 + 1;
            at < end
        })
    };
    let distinct = if sites[0] == sites[1] { 1 } else { 2 };
    let mut out = Vec::new();
    for &(plus_len, plus) in &sites[..distinct] {
        for &(minus_len, minus) in &sites[..distinct] {
            for p in plus.iter().filter(|s| s.strand == Strand::Plus) {
                for m in minus.iter().filter(|s| s.strand == Strand::Minus) {
                    let end = m.start + minus_len as u64;
                    if m.start >= p.start + plus_len as u64
                        && end - p.start <= max_size as u64
                        && contig(p.start) == contig(m.start)
                    {
                        out.push(Amplicon {
                            start: p.start,
                            end,
                            mismatches: p.mismatches + m.mismatches,
                            perfect: p.mismatches + m.mismatches == 0,
                            gene: None,
                        });
                    }
                }
            }
        }
    }
    out
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(150))]

    #[test]
    fn matches_the_naive_search(seed in any::<u64>(), max in 0u8..=5, blast in any::<bool>()) {
        let mut rng = Rng(seed);
        let contigs = contigs(&mut rng);
        let text = fasta(&contigs, 1 + rng.below(200), ["\n", "\r\n"][rng.below(2)]);
        // A tiny buffer cuts headers and lines anywhere.
        let reader = BufReader::with_capacity(1 + rng.below(100), text.as_bytes());
        let genome = Genome::read(reader, None).unwrap();
        let primers: Vec<Vec<Base>> = [6, 18, 20, 25, 36, 63, 64]
            .iter()
            .map(|&len| primer(&mut rng, &contigs, len))
            .collect();
        let search = SiteSearch { max_mismatches: max, blast, ..SiteSearch::default() };
        let found = genome.sites(&primers, &search, None).unwrap();
        for (p, sites) in primers.iter().zip(&found) {
            prop_assert_eq!(sites.as_ref().unwrap(), &naive(&contigs, p, max, blast));
        }
        // The 6-mer has many sites: a good load for the products.
        let a = found[0].as_deref().unwrap();
        for other in [0, 1] {
            let b = found[other].as_deref().unwrap();
            let (la, lb) = (primers[0].len(), primers[other].len());
            let max_size = rng.below(400);
            let got = genome.amplicons(la, a, lb, b, max_size, usize::MAX);
            let want = naive_amplicons(&contigs, [(la, a), (lb, b)], max_size);
            prop_assert_eq!(&got, &want);
            prop_assert_eq!(genome.amplicons(la, a, lb, b, max_size, 1).len(), want.len().min(1));
        }
    }
}

#[test]
fn large_genomes_and_thread_counts_agree() {
    let mut rng = Rng(7);
    // Longer than one parallel task (2 Mi bases).
    let contigs: Vec<Vec<u8>> = (0..3)
        .map(|_| (0..1_100_003).map(|_| b"ACGT"[rng.below(4)]).collect())
        .collect();
    let genome = Genome::read(fasta(&contigs, 60, "\n").as_bytes(), None).unwrap();
    let primers = vec![
        primer(&mut rng, &contigs, 20),
        primer(&mut rng, &contigs, 9),
    ];
    let search = SiteSearch {
        max_mismatches: 3,
        blast: false,
        ..SiteSearch::default()
    };
    let one = rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build()
        .unwrap();
    let found = genome.sites(&primers, &search, None).unwrap();
    assert_eq!(
        found,
        one.install(|| genome.sites(&primers, &search, None))
            .unwrap()
    );
    let want = naive(&contigs, &primers[1], 3, false);
    assert_eq!(found[1].as_ref().unwrap(), &want);
    let few = SiteSearch {
        max_sites: found[1].as_ref().unwrap().len() - 1,
        ..search
    };
    assert_eq!(genome.sites(&primers, &few, None).unwrap()[1], None);
}

#[test]
fn gzip_equals_plain_and_bad_input_is_refused() {
    let dir = std::env::temp_dir().join(format!("pd-genome-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let text = ">a\nACGTACGGTTAACCGGATCGNRY\n>empty\n>b\nttgacgtagctagctaacg";
    let plain = dir.join("g.fa");
    std::fs::write(&plain, text).unwrap();
    let packed = dir.join("g.fa.gz");
    let mut bytes = Vec::new();
    // Two members, as bgzip writes them.
    for part in [&text[..10], &text[10..]] {
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        gz.write_all(part.as_bytes()).unwrap();
        bytes.extend(gz.finish().unwrap());
    }
    std::fs::write(&packed, &bytes).unwrap();
    let primers = vec![b"ACGGTTAA".iter().map(|&b| base(b)).collect()];
    let sites = |path: &std::path::Path| {
        let genome = Genome::open(path, None).unwrap();
        genome
            .sites(&primers, &SiteSearch::default(), None)
            .unwrap()
    };
    assert_eq!(sites(&plain), sites(&packed));
    assert!(!sites(&plain)[0].as_ref().unwrap().is_empty());
    std::fs::write(&packed, &bytes[..bytes.len() - 4]).unwrap();
    assert!(matches!(
        Genome::open(&packed, None),
        Err(PrimerError::Io { .. })
    ));
    assert!(matches!(
        Genome::open(&dir.join("no"), None),
        Err(PrimerError::Io { .. })
    ));
    for bad in [
        "",
        "ACGT\n>a\nACGT",
        ">a\n",
        ">a\nAC!T",
        ">a\nAC>b\nGT",
        "x",
    ] {
        assert!(Genome::read(bad.as_bytes(), None).is_err(), "{bad:?}");
    }
    assert!(matches!(
        Genome::read(text.as_bytes(), Some(&AtomicBool::new(true))),
        Err(PrimerError::Cancelled)
    ));
    let genome = Genome::read(text.as_bytes(), None).unwrap();
    assert!(matches!(
        genome.sites(
            &primers,
            &SiteSearch::default(),
            Some(&AtomicBool::new(true))
        ),
        Err(PrimerError::Cancelled)
    ));
    let short = vec![vec![Base::A; 5]];
    assert!(genome.sites(&short, &SiteSearch::default(), None).is_err());
    std::fs::remove_dir_all(dir).unwrap();
}

fn packed(genome: &Genome) -> Vec<u8> {
    let mut out = Vec::new();
    genome.write_packed(&mut out).unwrap();
    out
}

fn reopen(name: &str, bytes: &[u8]) -> primerdesign_core::Result<Genome> {
    let path = std::env::temp_dir().join(format!("pd-{name}-{}.pdg", std::process::id()));
    std::fs::write(&path, bytes).unwrap();
    let read = Genome::open(&path, None);
    std::fs::remove_file(path).unwrap();
    read
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(60))]

    #[test]
    fn packed_files_give_the_genome_back(seed in any::<u64>()) {
        let mut rng = Rng(seed);
        let mut contigs = contigs(&mut rng);
        // Runs of N across words and at both ends.
        for c in &mut contigs {
            if rng.below(2) == 0 {
                let from = rng.below(c.len());
                let to = (from + rng.below(200)).min(c.len());
                c[from..to].fill(b'N');
            }
        }
        let genome = Genome::read(fasta(&contigs, 70, "\n").as_bytes(), None).unwrap();
        let bytes = packed(&genome);
        let back = reopen("round", &bytes).unwrap();
        prop_assert_eq!(back.checksum(), genome.checksum());
        prop_assert!(back == genome);
        // Any flipped bit and any cut are noticed.
        let mut flipped = bytes.clone();
        flipped[rng.below(bytes.len())] ^= 1 << rng.below(8);
        prop_assert!(reopen("flip", &flipped).map_or(true, |g| g != genome));
        prop_assert!(reopen("cut", &bytes[..8 + rng.below(bytes.len() - 8)]).is_err());
    }
}

#[test]
fn hostile_packed_headers_are_refused() {
    let genome = Genome::read(">a\nACGTNACGT\n>b\nGGGG\n".as_bytes(), None).unwrap();
    let bytes = packed(&genome);
    // Length, sequence count, second start, run count, first run.
    for at in [8, 16, 32, 40, 48, 56] {
        for value in [0, 1, 1 << 35, 1 << 62, u64::MAX] {
            let mut bad = bytes.clone();
            bad[at..at + 8].copy_from_slice(&u64::to_le_bytes(value));
            if bad != bytes {
                assert!(reopen("hostile", &bad).is_err(), "{at} {value}");
            }
        }
    }
    let mut longer = bytes.clone();
    longer.push(0);
    assert!(reopen("longer", &longer).is_err());
    assert!(reopen("magic", b"PDGENOM1").is_err());
}

#[test]
fn a_search_by_parts_finds_the_same_sites() {
    let mut rng = Rng(7);
    let mut copy = |text: &[u8]| -> Vec<u8> {
        let mut text = text.to_vec();
        for _ in 0..text.len() / 100 {
            let at = rng.below(text.len());
            text[at] = b"ACGT"[rng.below(4)];
        }
        text
    };
    let mut seed = Rng(11);
    let unit: Vec<u8> = (0..3000).map(|_| b"ACGT"[seed.below(4)]).collect();
    // Long enough for every part, with diverged copies throughout.
    let parts: Vec<Vec<u8>> = (0..100).map(|_| copy(&unit)).collect();
    let text = fasta(&[parts.concat()], 70, "\n");
    let mut genome = Genome::read(text.as_bytes(), None).unwrap();
    let mut records = String::new();
    for i in 0..5 {
        let copy = String::from_utf8(copy(&unit)).unwrap();
        records += &format!(">NM_{i} x (G{i}), mRNA\n{copy}\n");
    }
    genome.append(Genome::read_transcripts(records.as_bytes(), None).unwrap());
    let primers: Vec<Vec<Base>> = (0..4)
        .map(|i| {
            unit[i * 500..i * 500 + 20]
                .iter()
                .map(|&b| base(b))
                .collect()
        })
        .collect();
    for max_sites in [65_536, 20] {
        let search = SiteSearch {
            max_sites,
            ..SiteSearch::default()
        };
        let plain = genome.sites(&primers, &search, None).unwrap();
        let mut progress = vec![Progress::default(); primers.len()];
        // Two primers are given up after a few parts, then taken up again.
        let mut calls = 0;
        genome
            .sites_while(&primers, &mut progress, &search, None, |_| {
                calls += 1;
                vec![true, calls < 3, true, calls < 5]
            })
            .unwrap();
        assert!(max_sites == 20 || !progress[1].is_complete());
        genome
            .sites_while(&primers, &mut progress, &search, None, |p| {
                vec![true; p.len()]
            })
            .unwrap();
        for (one, sites) in progress.iter().zip(&plain) {
            assert!(one.is_complete());
            assert_eq!(one.sites(), sites.as_deref());
        }
    }
}

fn transcripts(records: &[(&str, &[u8])]) -> Genome {
    let mut text = String::new();
    for (header, s) in records {
        text += &format!(">{header}\n{}\n", std::str::from_utf8(s).unwrap());
    }
    let reader = BufReader::with_capacity(5, text.as_bytes());
    Genome::read_transcripts(reader, None).unwrap()
}

#[test]
fn transcripts_keep_their_genes() {
    let mut rng = Rng(3);
    let unit: Vec<u8> = (0..200).map(|_| b"ACGT"[rng.below(4)]).collect();
    let headers = [
        "NM_1 Homo sapiens galactosamine (N-acetyl)-6-sulfatase (GALNS), transcript variant 1, mRNA",
        "NM_2 Homo sapiens galactosamine (GALNS), transcript variant 2, mRNA; nuclear gene",
        "NM_3 Homo sapiens CD36 molecule (CD36 blood group) (CD36), mRNA",
        "NM_4 a sequence without a symbol",
        "NM_5 a sequence without a symbol",
    ];
    let records: Vec<(&str, &[u8])> = headers.iter().map(|&h| (h, &unit[..])).collect();
    let tx = transcripts(&records);
    assert!(tx.has_transcripts());
    let primers = vec![
        unit[..20].iter().map(|&b| base(b)).collect::<Vec<_>>(),
        (unit[180..].iter().rev().map(|&b| base(b).complement())).collect(),
    ];
    let genes = |genome: &Genome| -> Vec<Option<u32>> {
        let sites = genome
            .sites(&primers, &SiteSearch::default(), None)
            .unwrap();
        let (a, b) = (sites[0].as_ref().unwrap(), sites[1].as_ref().unwrap());
        let found = genome.amplicons(20, a, 20, b, 200, 100);
        found.into_iter().map(|p| p.gene).collect()
    };
    let got = genes(&tx);
    assert_eq!(got.len(), 5);
    assert!(got.iter().all(Option::is_some));
    assert_eq!(got[0], got[1]);
    assert!(got[1] != got[2] && got[2] != got[3] && got[3] != got[4]);
    // Appended after a chromosome of any length, and through a packed file.
    for len in [1, 63, 64, 1023, 1024, 5000] {
        let chromosome: Vec<u8> = (0..len).map(|_| b"ACGT"[rng.below(4)]).collect();
        let text = fasta(&[chromosome.clone(), unit.clone()], 70, "\n");
        let mut both = Genome::read(text.as_bytes(), None).unwrap();
        let alone = packed(&both);
        assert!(alone.starts_with(b"PDGENOM1"));
        both.append(tx.clone());
        let mut expected = vec![None];
        expected.extend(&got);
        assert_eq!(genes(&both), expected);
        let sites = both.sites(&primers, &SiteSearch::default(), None).unwrap();
        let mut all = vec![chromosome, unit.clone()];
        all.extend(records.iter().map(|r| r.1.to_vec()));
        for (p, sites) in primers.iter().zip(sites) {
            assert_eq!(sites.unwrap(), naive(&all, p, 4, true), "{len}");
        }
        let bytes = packed(&both);
        assert!(bytes.starts_with(b"PDGENOM2"));
        assert!(reopen("genes", &bytes).unwrap() == both);
        assert!(reopen("genes-cut", &bytes[..bytes.len() - 8]).is_err());
    }
}
