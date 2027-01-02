//! Junctions read from trimmed NCBI files.

use std::collections::HashMap;
use std::sync::atomic::AtomicBool;

use primerdesign_core::PrimerError;
use primerdesign_masker::{
    Transcript, accession, check_length, from_exons, open_annotation, read_annotation,
};

const MMP9: &str = "157:801 390:384 539:290 668:92 842:257 1016:389 1193:113 1349:672 1629:122 \
                    1769:327 1920:96 2024:1775";
const TP53: &str = "114:10754 216:117 238:109 517:757 701:81 814:568 924:343 1061:92 1135:2819 \
                    1242:918";

fn listed(t: &Transcript) -> String {
    let one = |j: &primerdesign_core::Junction| {
        let intron = j.intron_len.map_or_else(|| "?".into(), |l| l.to_string());
        format!("{}:{intron}", j.position)
    };
    t.junctions.iter().map(one).collect::<Vec<_>>().join(" ")
}

fn data(name: &str) -> String {
    format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"))
}

fn open(name: &str, wanted: &[&str]) -> HashMap<String, Transcript> {
    open_annotation(data(name).as_ref(), wanted, None).unwrap()
}

fn read(text: &str, wanted: &[&str]) -> Result<HashMap<String, Transcript>, PrimerError> {
    read_annotation(text.as_bytes(), wanted, None)
}

#[test]
fn the_three_formats_agree() {
    for file in ["mmp9.gff3", "mmp9.gb", "mmp9.tbl"] {
        for wanted in ["NM_004994.3", "NM_004994"] {
            let found = open(file, &[wanted]);
            let t = &found[wanted];
            assert_eq!(t.id, "NM_004994.3", "{file}");
            assert_eq!((t.len, listed(t).as_str()), (2336, MMP9), "{file}");
        }
        // Another version is another sequence.
        assert!(open(file, &["NM_004994.2"]).is_empty(), "{file}");
        assert!(open(file, &["NM_000001.1"]).is_empty(), "{file}");
    }
}

#[test]
fn the_minus_strand() {
    for file in ["tp53.gff3", "tp53.gb", "tp53.tbl"] {
        let found = open(file, &["NM_000546.6"]);
        let t = &found["NM_000546.6"];
        assert_eq!((t.len, listed(t).as_str()), (2512, TP53), "{file}");
    }
}

#[test]
fn a_transcript_record_has_no_intron_lengths() {
    let found = open("nm_004994.gb", &["NM_004994.3"]);
    let t = &found["NM_004994.3"];
    assert_eq!(t.len, 2336);
    let expected: Vec<String> = MMP9
        .split_whitespace()
        .map(|j| format!("{}:?", j.split(':').next().unwrap()))
        .collect();
    assert_eq!(listed(t), expected.join(" "));
}

// The same NM on X and Y: the first placement counts, not both.
#[test]
fn a_transcript_placed_twice_is_taken_once() {
    let found = open("par_twice.gff3", &["NM_001370370.1"]);
    let t = &found["NM_001370370.1"];
    assert_eq!(t.junctions.len(), 7);
    assert_eq!(t.len, 5256);
}

#[test]
fn ensembl_versions_and_shared_exons() {
    // Transcript version 5, from the transcript line; the exons' own differ.
    let found = open("ensembl.gff3", &["ENST00000000001.5", "ENST00000000002.1"]);
    let t = &found["ENST00000000001.5"];
    assert_eq!(t.id, "ENST00000000001.5");
    assert_eq!((t.len, listed(t).as_str()), (600, "200:700 300:700"));
    assert_eq!(found["ENST00000000002.1"].len, 100);
    assert!(open("ensembl.gff3", &["ENST00000000001.4"]).is_empty());
}

#[test]
fn gaps_joins_and_overlaps() {
    let t = from_exons(
        "t",
        vec![(100, 199), (200, 249), (279, 300), (331, 340)],
        false,
    )
    .unwrap();
    // Adjacent and 29 bp apart are one exon; 30 bp are an intron.
    assert_eq!((t.len, listed(&t).as_str()), (182, "172:30"));
    let reverse = from_exons("t", vec![(1, 10), (41, 60)], true).unwrap();
    assert_eq!(listed(&reverse), "20:30");
    assert!(from_exons("t", vec![(1, 10), (10, 20)], false).is_err());
    assert!(from_exons("t", vec![(0, 10)], false).is_err());
    assert!(from_exons("t", vec![], false).is_err());
    assert!(from_exons("t", vec![(1, u64::MAX)], false).is_ok() == (usize::BITS >= 64));
}

#[test]
fn damaged_input_is_an_error_or_nothing() {
    let gff = std::fs::read_to_string(data("mmp9.gff3")).unwrap();
    // Cut in the middle of a line; cut between two, the transcript is short,
    // which the length of the sequence shows.
    let last = gff.trim_end().rfind('\n').unwrap();
    assert!(read(&gff[..last + 30], &["NM_004994.3"]).is_err());
    let short = read(&gff[..last], &["NM_004994.3"]).unwrap();
    assert!(check_length(&short["NM_004994.3"], &"C".repeat(2336)).is_err());
    // A GenBank record cut inside a location gives no transcript.
    let gb = std::fs::read_to_string(data("mmp9.gb")).unwrap();
    let cut = &gb[..gb.find("2667..2840").unwrap()];
    assert!(read(cut, &["NM_004994.3"]).unwrap().is_empty());
    for text in [
        "",
        "\n\n",
        "hello\n",
        ">Feature x\n1\tabc\tmRNA\n",
        "##gff-version 3\nx\ty\texon\n",
    ] {
        assert!(read(text, &["NM_004994.3"]).is_err(), "{text:?}");
    }
    let long = format!("##gff-version 3\n{}\n", "x".repeat(2 << 20));
    assert!(read(&long, &[]).is_err());
    let cancel = AtomicBool::new(true);
    let got = read_annotation(gff.as_bytes(), &[], Some(&cancel));
    assert!(matches!(got, Err(PrimerError::Cancelled)));
}

#[test]
fn headers_and_lengths() {
    for header in [
        "NM_004994.3 Homo sapiens MMP9",
        "NM_004994.3|gene",
        "ref|NM_004994.3|",
    ] {
        assert_eq!(accession(header), "NM_004994.3");
    }
    assert_eq!(accession(""), "");
    let t = from_exons("x", vec![(1, 10)], false).unwrap();
    assert!(check_length(&t, "CCCCCCCCCC").is_ok());
    assert!(check_length(&t, "CCCCCCCCCCaaAA").is_ok());
    for bad in ["CCCCCCCCC", "CCCCCCCCCCAAG"] {
        let error = check_length(&t, bad).unwrap_err().to_string();
        assert!(error.contains("paste the whole transcript"), "{error}");
    }
}
