//! Exon junctions: typed, from a file, and looked up on a small server of
//! their own.

use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use primerdesign_core::{Junction, PrimerError};
use primerdesign_gui::exons::{JunctionRequest, Lookup, Mode, Source, resolve};
use primerdesign_gui::{Conditions, DesignRequest, design, export};

const MMP9: &str = "157:801 390:384 539:290 668:92 842:257 1016:389 1193:113 1349:672 1629:122 \
                    1769:327 1920:96 2024:1775";

fn data(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../crates/primerdesign-masker/tests/data")
        .join(name)
}

fn dna(len: usize) -> String {
    let mut state = 5u64;
    (0..len)
        .map(|_| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            b"ACGT"[(state >> 62) as usize] as char
        })
        .collect()
}

fn request(header: &str, len: usize, text: &str) -> DesignRequest {
    DesignRequest {
        sequence: format!("{header}{}\n", dna(len)),
        conditions: Conditions {
            preset: "taq".into(),
            na_mm: 0.0,
            k_mm: 50.0,
            mg_mm: 1.5,
            dntp_mm: 0.8,
            dna_nm: 250.0,
            dmso_pct: 0.0,
        },
        size: [18, 20, 25],
        tm: [57.0, 60.0, 63.0],
        gc: [20.0, 50.0, 80.0],
        gc_clamp: 1,
        max_poly_x: 4,
        max_tm_difference: 3.0,
        product: [100, 300],
        num_return: 3,
        targets: String::new(),
        probe: None,
        library: None,
        reference: None,
        junctions: Some(JunctionRequest {
            mode: Mode::Span,
            min_intron: 1000,
            source: Source {
                text: text.into(),
                file: None,
            },
        }),
    }
}

fn mmp9() -> DesignRequest {
    request(">NM_004994.3 Homo sapiens MMP9\n", 2336, "")
}

fn listed(junctions: &[Junction]) -> String {
    let one = |j: &Junction| format!("{}:{}", j.position, j.intron_len.unwrap_or(0));
    junctions.iter().map(one).collect::<Vec<_>>().join(" ")
}

/// Status and body for each request; `None` never answers.
type Answer = Option<(u16, String)>;

struct Server {
    url: String,
    /// The path and query of each request.
    seen: Arc<Mutex<Vec<String>>>,
}

impl Server {
    fn new(answer: impl Fn(&str, usize) -> Answer + Send + 'static) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let url = format!("http://{}/", listener.local_addr().unwrap());
        let seen = Arc::new(Mutex::new(Vec::new()));
        let log = Arc::clone(&seen);
        std::thread::spawn(move || {
            let mut open = Vec::new();
            for stream in listener.incoming() {
                let mut stream = stream.unwrap();
                let mut lines = BufReader::new(stream.try_clone().unwrap()).lines();
                let first = lines.next().unwrap().unwrap();
                for line in lines {
                    if line.unwrap().is_empty() {
                        break;
                    }
                }
                let path = first.split(' ').nth(1).unwrap().to_owned();
                let number = {
                    let mut log = log.lock().unwrap();
                    log.push(path.clone());
                    log.len() - 1
                };
                let Some((status, body)) = answer(&path, number) else {
                    open.push(stream);
                    continue;
                };
                let _ = write!(
                    stream,
                    "HTTP/1.1 {status} x\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}",
                    body.len()
                );
            }
        });
        Self { url, seen }
    }

    fn lookup(&self) -> Lookup {
        Lookup::new(&self.url, &self.url, false, Duration::from_millis(2))
    }

    fn requests(&self) -> usize {
        self.seen.lock().unwrap().len()
    }
}

/// NCBI's three answers for a gene at 0-based `start..=stop`.
fn ncbi(path: &str, table: &str, start: u64, stop: u64) -> Answer {
    let body = if path.starts_with("/esearch.fcgi") {
        r#"{"esearchresult":{"idlist":["4318"]}}"#.to_owned()
    } else if path.starts_with("/esummary.fcgi") {
        format!(
            r#"{{"result":{{"4318":{{"genomicinfo":[{{"chraccver":"NC_000020.11",
                "chrstart":{start},"chrstop":{stop}}}]}}}}}}"#
        )
    } else {
        std::fs::read_to_string(data(table)).unwrap()
    };
    Some((200, body))
}

const BUSY: &str = r#"{"error":"API rate limit exceeded","count":"4"}"#;

#[test]
fn refseq_is_asked_once_and_again_when_busy() {
    let server = Server::new(|path, number| match number {
        0 => Some((429, BUSY.into())),
        // The same words with status 200 are a refusal too.
        2 => Some((200, BUSY.into())),
        _ => ncbi(path, "mmp9.tbl", 46_008_907, 46_016_560),
    });
    let lookup = server.lookup();
    let go = AtomicBool::new(false);
    let found = resolve(&mmp9(), &lookup, &go).unwrap();
    assert_eq!(listed(&found), MMP9);
    {
        let seen = server.seen.lock().unwrap();
        assert_eq!(seen.len(), 5, "{seen:?}");
        assert!(seen[1].contains("term=NM_004994%5Baccn%5D"), "{seen:?}");
        assert!(
            seen[4].contains("id=NC_000020.11&seq_start=46008908&seq_stop=46016561&rettype=ft"),
            "{seen:?}"
        );
        assert!(seen.iter().all(|p| !p.contains(&dna(12))), "{seen:?}");
    }
    assert_eq!(resolve(&mmp9(), &lookup, &go).unwrap(), found);
    assert_eq!(server.requests(), 5);
    // A poly-A tail is fine, another length is not.
    let mut tailed = mmp9();
    tailed.sequence.push_str("AAAAAAAA\n");
    assert_eq!(resolve(&tailed, &lookup, &go).unwrap(), found);
    let short = request(">NM_004994.3\n", 2000, "");
    let error = resolve(&short, &lookup, &go).unwrap_err().to_string();
    assert!(error.contains("paste the whole"), "{error}");
}

#[test]
fn refseq_on_the_minus_strand_and_with_another_version() {
    // Given from the higher end to the lower, as NCBI does.
    let server = Server::new(|path, _| ncbi(path, "tp53.tbl", 7_687_537, 7_668_420));
    let lookup = server.lookup();
    let go = AtomicBool::new(false);
    let tp53 = request(">x\n", 2512, "NM_000546.6");
    let found = resolve(&tp53, &lookup, &go).unwrap();
    assert!(
        listed(&found).starts_with("114:10754 216:117 238:109 517:757"),
        "{}",
        listed(&found)
    );
    assert!(server.seen.lock().unwrap()[2].contains("seq_start=7668421&seq_stop=7687538"));
    let old = request(">x\n", 2512, "NM_000546.5");
    let error = resolve(&old, &lookup, &go).unwrap_err().to_string();
    assert!(
        error.contains("NM_000546.5") && error.contains("NM_000546.6"),
        "{error}"
    );
}

#[test]
fn ensembl_is_asked_without_the_version() {
    let server = Server::new(|path, _| {
        if path.starts_with("/lookup/id/ENST00000000000") {
            return Some((400, r#"{"error":"ID 'ENST00000000000' not found"}"#.into()));
        }
        Some((
            200,
            r#"{"version":3,"strand":-1,"Exon":[
                {"start":5000,"end":5099},{"start":1000,"end":1199}]}"#
                .into(),
        ))
    });
    let lookup = server.lookup();
    let go = AtomicBool::new(false);
    let ask = |id: &str| resolve(&request(">x\n", 300, id), &lookup, &go);
    assert_eq!(listed(&ask("ENST00000372330.3").unwrap()), "100:3800");
    assert_eq!(
        *server.seen.lock().unwrap(),
        ["/lookup/id/ENST00000372330?expand=1"]
    );
    let error = ask("ENST00000372330.2").unwrap_err().to_string();
    assert!(
        error.contains("ENST00000372330.2") && error.contains("ENST00000372330.3"),
        "{error}"
    );
    let error = ask("ENST00000000000").unwrap_err().to_string();
    assert!(error.contains("not found"), "{error}");
}

#[test]
fn bad_answers_are_errors_that_offer_another_way() {
    let go = AtomicBool::new(false);
    let fails = |server: &Server| {
        let error = resolve(&mmp9(), &server.lookup(), &go)
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("GFF3") && error.contains("157:801"),
            "{error}"
        );
        error
    };
    let empty = Server::new(|_, _| Some((200, String::new())));
    fails(&empty);
    let unknown = Server::new(|_, _| Some((200, r#"{"esearchresult":{"idlist":[]}}"#.into())));
    assert!(fails(&unknown).contains("no gene"));
    let busy = Server::new(|_, _| Some((429, BUSY.into())));
    assert!(fails(&busy).contains("busy"));
    assert_eq!(busy.requests(), 3);
    let broken = Server::new(|_, _| Some((503, "no".into())));
    assert!(fails(&broken).contains("503"));
    // Nothing listens there any more.
    let port = TcpListener::bind("127.0.0.1:0")
        .unwrap()
        .local_addr()
        .unwrap();
    let url = format!("http://{port}/");
    let off = Lookup::new(&url, &url, false, Duration::ZERO);
    let error = resolve(&mmp9(), &off, &go).unwrap_err().to_string();
    assert!(error.contains("cannot get an answer from NCBI"), "{error}");
}

#[test]
fn stop_does_not_wait_for_a_silent_server() {
    let server = Server::new(|_, _| None);
    let go = Arc::new(AtomicBool::new(false));
    let stop = Arc::clone(&go);
    std::thread::spawn(move || {
        std::thread::sleep(Duration::from_millis(200));
        stop.store(true, Ordering::Relaxed);
    });
    let since = Instant::now();
    let got = resolve(&mmp9(), &server.lookup(), &go);
    assert!(matches!(got, Err(PrimerError::Cancelled)), "{got:?}");
    assert!(since.elapsed() < Duration::from_secs(5));
}

#[test]
fn junctions_are_typed_or_read_from_a_file_without_a_server() {
    let server = Server::new(|_, _| None);
    let lookup = server.lookup();
    let go = AtomicBool::new(false);
    let typed = resolve(&request("", 600, " 157:801, 390 "), &lookup, &go).unwrap();
    assert_eq!(listed(&typed), "157:801 390:0");
    for bad in ["157:", "157-390", "1,x"] {
        assert!(
            resolve(&request("", 600, bad), &lookup, &go).is_err(),
            "{bad}"
        );
    }

    let from_file = |mut request: DesignRequest| {
        request.junctions.as_mut().unwrap().source.file = Some(data("mmp9.gff3"));
        resolve(&request, &lookup, &go)
    };
    assert_eq!(listed(&from_file(mmp9()).unwrap()), MMP9);
    let named = request("", 2336, "NM_004994.3");
    assert_eq!(listed(&from_file(named).unwrap()), MMP9);
    let error = from_file(request("", 2336, "NM_1.1"))
        .unwrap_err()
        .to_string();
    assert!(error.contains("NM_1.1 is not in the annotation"), "{error}");

    // No accession to look for: the header is missing, or names something else.
    for header in ["", ">my gene\n"] {
        let error = resolve(&request(header, 600, ""), &lookup, &go)
            .unwrap_err()
            .to_string();
        assert!(error.contains("accession"), "{error}");
    }
    let mut off = request("", 600, "");
    off.junctions = None;
    assert!(resolve(&off, &lookup, &go).unwrap().is_empty());
    assert_eq!(server.requests(), 0);
}

#[test]
fn pairs_keep_to_the_junction_rule() {
    let go = AtomicBool::new(false);
    // Twelve junctions, as MMP9 has, one with a long intron.
    let mut request = request("", 2336, &MMP9.replace("1016:389", "1016:1500"));
    let junctions = resolve(&request, &Lookup::default(), &go).unwrap();
    let got = design(&request, &go, None, &junctions).unwrap();
    assert!(!got.pairs.is_empty());
    assert_eq!(got.junctions.len(), 12);
    for p in &got.pairs {
        // 7 bases on the 5' side of the junction and 4 on the 3' side.
        let spans = p.junctions.iter().any(|j| {
            let at = j.position;
            match j.by.as_str() {
                "left" => at + 1 >= p.left_at[0] + 7 && p.left_at[1] >= at + 4,
                "right" => p.right_at[1] >= at + 7 && at + 1 >= p.right_at[0] + 4,
                _ => false,
            }
        });
        assert!(spans, "{p:?}");
    }
    let tsv = export("tsv", &got.id, &got.pairs).unwrap();
    let mut lines = tsv.lines();
    let header = lines.next().unwrap();
    assert!(header.ends_with("\treverse_end_gc\tjunctions"), "{header}");
    let columns = header.split('\t').count();
    for line in lines {
        assert_eq!(line.split('\t').count(), columns);
        let last = line.rsplit('\t').next().unwrap();
        assert!(last.contains("left:") || last.contains("right:"), "{last}");
    }

    let asked = request.junctions.as_mut().unwrap();
    asked.mode = Mode::Intron;
    let got = design(&request, &go, None, &junctions).unwrap();
    assert!(!got.pairs.is_empty());
    for p in &got.pairs {
        // Only the introns after 1016 and 2024 are long enough.
        let long = |j: usize| p.left_at[1] <= j && p.right_at[0] > j;
        assert!(long(1016) || long(2024), "{p:?}");
    }

    // A genome that lacks the cDNA is what is expected here.
    let genome = primerdesign_masker::Genome::read(
        format!(">chr\n{}\n", "ACGT".repeat(500)).as_bytes(),
        None,
    )
    .unwrap();
    let got = design(&request, &go, Some(&genome), &junctions).unwrap();
    assert!(!got.pairs.is_empty());
    assert!(
        !got.warnings
            .iter()
            .any(|w| w.contains("not in the reference"))
    );

    // No pair: the other mode is suggested, and no rule gives way.
    request.targets = "2300-2336".into();
    let got = design(&request, &go, None, &junctions).unwrap();
    assert!(got.pairs.is_empty());
    assert!(
        got.warnings
            .iter()
            .any(|w| w.contains("A primer spans a junction")),
        "{:?}",
        got.warnings
    );

    // The long intron is suggested only to a gene that has one.
    for (min_intron, advice) in [(1000, "Long intron"), (5000, "a wider range")] {
        let asked = request.junctions.as_mut().unwrap();
        (asked.mode, asked.min_intron) = (Mode::Span, min_intron);
        let got = design(&request, &go, None, &junctions).unwrap();
        assert!(got.pairs.is_empty());
        assert!(
            got.warnings.iter().any(|w| w.contains(advice)),
            "{:?}",
            got.warnings
        );
    }
}
