//! The built-in genomes against a small server of their own.

use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::PathBuf;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use primerdesign_gui::genomes::{GenomeStatus, Options, Source, Spec, State, Store, built_ins};
use primerdesign_masker::Genome;

#[derive(Clone, Copy)]
enum Serve {
    /// Honours `Range`.
    Whole,
    /// Breaks the first answer off half way.
    Cut,
    /// Answers 200 from the start whatever is asked, after one cut.
    NoRange,
    /// Sends half and then nothing.
    Stall,
}

struct Server {
    url: String,
    /// The `Range` of each request.
    seen: Arc<Mutex<Vec<Option<u64>>>>,
}

fn serve(body: Vec<u8>, how: Serve) -> Server {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let url = format!("http://{}/g.fna.gz", listener.local_addr().unwrap());
    let seen = Arc::new(Mutex::new(Vec::new()));
    let (log, count) = (Arc::clone(&seen), Arc::new(AtomicUsize::new(0)));
    std::thread::spawn(move || {
        for stream in listener.incoming() {
            let mut stream = stream.unwrap();
            let mut from = None;
            for line in BufReader::new(stream.try_clone().unwrap()).lines() {
                let line = line.unwrap().to_ascii_lowercase();
                if let Some(value) = line.strip_prefix("range: bytes=") {
                    from = value.trim_end_matches('-').parse::<u64>().ok();
                }
                if line.is_empty() {
                    break;
                }
            }
            log.lock().unwrap().push(from);
            let first = count.fetch_add(1, Ordering::Relaxed) == 0;
            let start = match how {
                Serve::NoRange => 0,
                _ => from.unwrap_or(0) as usize,
            };
            let status = if start > 0 {
                format!(
                    "206 Partial Content\r\nContent-Range: bytes {start}-{}/{}",
                    body.len() - 1,
                    body.len()
                )
            } else {
                "200 OK".into()
            };
            let rest = &body[start..];
            let head = format!(
                "HTTP/1.1 {status}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                rest.len()
            );
            let half = matches!(how, Serve::Stall)
                || (first && matches!(how, Serve::Cut | Serve::NoRange));
            let sent = if half { &rest[..rest.len() / 2] } else { rest };
            let _ = stream.write_all(head.as_bytes());
            let _ = stream.write_all(sent);
            if matches!(how, Serve::Stall) {
                // Kept open, on a thread of its own.
                std::thread::spawn(move || {
                    std::thread::sleep(Duration::from_secs(60));
                    drop(stream);
                });
            }
        }
    });
    Server { url, seen }
}

const FASTA: &str = ">a\nACGTACGGTTAACCGGATCGNNNACGTGCATGCAAGT\n>b\nTTGACGTAGCTAGCTAACG\n";

fn gzip(text: &str) -> Vec<u8> {
    let mut out = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    out.write_all(text.repeat(200).as_bytes()).unwrap();
    out.finish().unwrap()
}

fn spec(url: &str, body: &[u8]) -> Spec {
    let genome = Genome::read(FASTA.repeat(200).as_bytes(), None).unwrap();
    Spec {
        id: "test",
        name: "Test",
        what: "test genome",
        url: url.into(),
        size: body.len() as u64,
        checksum: genome.checksum(),
        transcripts: None,
    }
}

fn options() -> Options {
    Options {
        first_pause: Duration::from_millis(5),
        connect: Duration::from_secs(5),
        stall: Duration::from_secs(20),
        recheck: Duration::from_millis(20),
        proxy: false,
    }
}

struct Dir(PathBuf);

impl Dir {
    fn new(name: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("pd-store-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        Self(dir)
    }

    fn store(&self, spec: Spec) -> Store {
        Store::with(self.0.clone(), vec![spec], options())
    }
}

impl Drop for Dir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn wait(store: &Store, seconds: u64, done: impl Fn(&GenomeStatus) -> bool) -> GenomeStatus {
    let since = Instant::now();
    loop {
        let status = store.status().remove(0);
        if done(&status) {
            return status;
        }
        assert!(since.elapsed() < Duration::from_secs(seconds), "{status:?}");
        std::thread::sleep(Duration::from_millis(5));
    }
}

fn finished(s: &GenomeStatus) -> bool {
    matches!(s.state, State::Ready | State::Failed)
}

fn check_ready(dir: &Dir, store: &Store) {
    let status = wait(store, 20, finished);
    assert_eq!(status.state, State::Ready, "{status:?}");
    assert_eq!(status.done, status.total);
    let genome = Genome::open(&store.path("test").unwrap(), None).unwrap();
    let wanted = Genome::read(FASTA.repeat(200).as_bytes(), None).unwrap();
    assert!(genome == wanted);
    for left in ["test.fna.gz.part", "test.pdg.tmp"] {
        assert!(!dir.0.join(left).exists(), "{left}");
    }
}

#[test]
fn downloads_once() {
    let body = gzip(FASTA);
    let server = serve(body.clone(), Serve::Whole);
    let dir = Dir::new("once");
    let store = dir.store(spec(&server.url, &body));
    check_ready(&dir, &store);
    drop(store);
    // A ready genome asks for nothing, and a leftover goes.
    std::fs::write(dir.0.join("test.pdg.tmp"), "x").unwrap();
    drop(dir.store(spec(&server.url, &body))); // joins its thread
    let store = dir.store(spec(&server.url, &body));
    check_ready(&dir, &store);
    assert_eq!(*server.seen.lock().unwrap(), [None]);
    // A discarded one is fetched again.
    store.discard("test");
    check_ready(&dir, &store);
    assert_eq!(server.seen.lock().unwrap().len(), 2);
}

#[test]
fn resumes_after_a_cut() {
    let body = gzip(FASTA);
    let server = serve(body.clone(), Serve::Cut);
    let dir = Dir::new("cut");
    check_ready(&dir, &dir.store(spec(&server.url, &body)));
    let half = body.len() as u64 / 2;
    assert_eq!(*server.seen.lock().unwrap(), [None, Some(half)]);
}

#[test]
fn starts_over_if_range_is_ignored() {
    let body = gzip(FASTA);
    let server = serve(body.clone(), Serve::NoRange);
    let dir = Dir::new("norange");
    check_ready(&dir, &dir.store(spec(&server.url, &body)));
    assert_eq!(server.seen.lock().unwrap().len(), 2);
}

#[test]
fn damaged_files_are_tried_twice() {
    let good = gzip(FASTA);
    let mut garbled = good.clone();
    let middle = garbled.len() / 2;
    garbled[middle] ^= 0x55;
    let cut = good[..good.len() - 12].to_vec();
    let other = gzip(">a\nACGT\n");
    for (name, body) in [("garbled", garbled), ("truncated", cut), ("other", other)] {
        let server = serve(body.clone(), Serve::Whole);
        let dir = Dir::new(name);
        let store = dir.store(spec(&server.url, &body));
        let status = wait(&store, 20, finished);
        assert_eq!(status.state, State::Failed, "{name}");
        assert!(status.error.unwrap().contains("damaged"), "{name}");
        assert_eq!(server.seen.lock().unwrap().len(), 2, "{name}");
        assert!(!dir.0.join("test.pdg").exists());
    }
}

#[test]
fn no_server_fails_and_can_be_retried() {
    // A port that nothing listens on.
    let port = TcpListener::bind("127.0.0.1:0")
        .unwrap()
        .local_addr()
        .unwrap()
        .port();
    let body = gzip(FASTA);
    let dir = Dir::new("none");
    let store = dir.store(spec(&format!("http://127.0.0.1:{port}/g"), &body));
    let status = wait(&store, 20, finished);
    assert_eq!(status.state, State::Failed);
    assert!(status.error.is_some());
    assert_eq!(
        store.path("test").unwrap_err(),
        "The test genome has not been downloaded yet."
    );
    store.start("test");
    assert_eq!(wait(&store, 20, finished).state, State::Failed);
}

#[test]
fn stop_lasts_until_start() {
    let body = gzip(FASTA);
    let stalled = serve(body.clone(), Serve::Stall);
    let dir = Dir::new("stop");
    let half = body.len() as u64 / 2;
    let store = dir.store(spec(&stalled.url, &body));
    wait(&store, 20, |s| s.done == half);
    assert!(
        store
            .path("test")
            .unwrap_err()
            .starts_with("The test genome is still downloading (")
    );
    let since = Instant::now();
    store.stop("test");
    assert_eq!(store.status()[0].state, State::Stopped);
    drop(store); // joins the thread: the stop was prompt
    assert!(since.elapsed() < Duration::from_secs(5));

    let server = serve(body.clone(), Serve::Whole);
    let store = dir.store(spec(&server.url, &body));
    std::thread::sleep(Duration::from_millis(100));
    assert_eq!(store.status()[0].state, State::Stopped);
    assert_eq!(store.status()[0].done, half);
    assert!(server.seen.lock().unwrap().is_empty());
    store.start("test");
    check_ready(&dir, &store);
    assert_eq!(*server.seen.lock().unwrap(), [Some(half)]);
}

#[test]
fn a_second_window_waits() {
    let body = gzip(FASTA);
    let stalled = serve(body.clone(), Serve::Stall);
    let dir = Dir::new("locked");
    let first = dir.store(spec(&stalled.url, &body));
    wait(&first, 20, |s| s.state == State::Downloading && s.done > 0);
    let server = serve(body.clone(), Serve::Whole);
    let second = dir.store(spec(&server.url, &body));
    let status = wait(&second, 20, |s| s.error.is_some());
    assert_eq!(status.state, State::Waiting);
    assert!(status.error.unwrap().contains("another window"));
    assert!(server.seen.lock().unwrap().is_empty());
    // Once the first is gone the second takes over.
    drop(first);
    check_ready(&dir, &second);
}

/// Downloads the real genome `id` and reports the times.
fn from_ncbi(id: &str) {
    let dir = Dir::new(&format!("ncbi-{id}"));
    let specs: Vec<Spec> = built_ins().into_iter().filter(|s| s.id == id).collect();
    let since = Instant::now();
    let store = Store::with(dir.0.clone(), specs, Options::default());
    wait(&store, 3600, |s| {
        matches!(s.state, State::Preparing) || finished(s)
    });
    println!("download {:?}", since.elapsed());
    let converting = Instant::now();
    let status = wait(&store, 600, finished);
    println!("conversion {:?}", converting.elapsed());
    assert_eq!(status.state, State::Ready, "{status:?}");
    let path = store.path(id).unwrap();
    let loading = Instant::now();
    Genome::open(&path, None).unwrap();
    println!(
        "load {:?}, file {} bytes",
        loading.elapsed(),
        std::fs::metadata(path).unwrap().len()
    );
    if let Some(found) = store.transcripts(id) {
        let path = found.unwrap();
        let loading = Instant::now();
        Genome::open_transcripts(&path, None).unwrap();
        println!(
            "transcripts: load {:?}, file {} bytes",
            loading.elapsed(),
            std::fs::metadata(path).unwrap().len()
        );
    }
}

/// The transcripts alone, as an existing installation gets them.
#[test]
#[ignore = "downloads 136 MB from NCBI"]
fn human_transcripts_from_ncbi() {
    let dir = Dir::new("ncbi-rna");
    let specs: Vec<Spec> = built_ins()
        .into_iter()
        .filter(|s| s.id == "human")
        .collect();
    std::fs::create_dir_all(&dir.0).unwrap();
    std::fs::write(dir.0.join("human.pdg"), "not read").unwrap();
    let since = Instant::now();
    let store = Store::with(dir.0.clone(), specs, Options::default());
    wait(&store, 3600, |s| {
        matches!(s.state, State::Preparing) || finished(s)
    });
    println!("download {:?}", since.elapsed());
    let converting = Instant::now();
    let status = wait(&store, 600, finished);
    println!("conversion {:?}", converting.elapsed());
    assert_eq!(status.state, State::Ready, "{status:?}");
    let path = store.transcripts("human").unwrap().unwrap();
    let loading = Instant::now();
    let genome = Genome::open_transcripts(&path, None).unwrap();
    println!(
        "load {:?}, checksum {:#x}, file {} bytes",
        loading.elapsed(),
        genome.checksum(),
        std::fs::metadata(path).unwrap().len()
    );
}

#[test]
#[ignore = "downloads 1.4 MB from NCBI"]
fn ecoli_from_ncbi() {
    from_ncbi("ecoli");
}

#[test]
#[ignore = "downloads 873 MB from NCBI"]
fn human_from_ncbi() {
    from_ncbi("human");
}

const RNA: &str = ">NM_1.1 Homo sapiens a (AAA), mRNA\nACGGTTAACCGGATCGACGTGCATGCAAGT\n";

#[test]
fn transcripts_follow_the_genome_which_works_without_them() {
    let (body, rna) = (gzip(FASTA), gzip(RNA));
    let server = serve(body.clone(), Serve::Whole);
    let dir = Dir::new("rna");
    // Installed before there were transcripts.
    let mut spec = spec(&server.url, &body);
    check_ready(&dir, &dir.store(spec.clone()));

    let stalled = serve(rna.clone(), Serve::Stall);
    let wanted = Genome::read_transcripts(RNA.repeat(200).as_bytes(), None).unwrap();
    spec.transcripts = Some(Source {
        url: stalled.url,
        size: rna.len() as u64,
        checksum: wanted.checksum(),
    });
    let store = dir.store(spec.clone());
    let half = rna.len() as u64 / 2;
    let status = wait(&store, 20, |s| s.done == half);
    assert!(status.transcripts);
    assert_eq!(status.total, rna.len() as u64);
    assert!(store.path("test").is_ok());
    let why = store.transcripts("test").unwrap().unwrap_err();
    assert!(why.contains("still downloading"), "{why}");
    store.stop("test");
    assert!(store.path("test").is_ok());
    drop(store);

    let rna_server = serve(rna.clone(), Serve::Whole);
    spec.transcripts.as_mut().unwrap().url = rna_server.url;
    let store = dir.store(spec);
    assert_eq!(store.status()[0].state, State::Stopped);
    store.start("test");
    assert_eq!(wait(&store, 20, finished).state, State::Ready);
    assert!(!store.status()[0].transcripts);
    let path = store.transcripts("test").unwrap().unwrap();
    assert!(Genome::open_transcripts(&path, None).unwrap() == wanted);
    // Only the transcripts were asked for, and resumed.
    assert_eq!(server.seen.lock().unwrap().len(), 1);
    assert_eq!(*rna_server.seen.lock().unwrap(), [Some(half)]);

    store.discard_transcripts("test");
    assert_eq!(wait(&store, 20, finished).state, State::Ready);
    assert_eq!(rna_server.seen.lock().unwrap().len(), 2);
}
