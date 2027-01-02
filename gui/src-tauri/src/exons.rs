//! Exon junctions for a design: typed by hand, read from an annotation file, or
//! looked up by accession at NCBI (`RefSeq`) or Ensembl. Only the accession
//! ever leaves the computer.

use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::time::{Duration, Instant};

use primerdesign_core::{Junction, JunctionMode, PrimerError, Result};
use primerdesign_masker::{
    Transcript, accession, check_length, from_exons, missing, open_annotation, read_annotation,
};
use serde::Deserialize;
use serde_json::Value;
use ureq::Agent;
use ureq::tls::{RootCerts, TlsConfig};

use crate::DesignRequest;

const EUTILS: &str = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/";
const ENSEMBL: &str = "https://rest.ensembl.org/";
/// NCBI accepts three requests a second.
const PAUSE: Duration = Duration::from_millis(350);
const CONNECT: Duration = Duration::from_secs(10);
const TOTAL: Duration = Duration::from_secs(30);
/// Largest answer read.
const MAX_ANSWER: u64 = 20 << 20;
/// Tries for a request the server turns down for being too frequent.
const TRIES: u32 = 3;
/// How often a wait looks at the stop flag.
const TICK: Duration = Duration::from_millis(50);

/// What the window asks about exon junctions.
#[derive(Debug, Clone, Deserialize)]
pub struct JunctionRequest {
    /// What a pair must do with them.
    pub mode: Mode,
    /// Shortest intron that counts in the intron mode, in bp.
    pub min_intron: usize,
    /// Where they come from.
    pub source: Source,
}

/// [`JunctionMode`] as the window names it.
#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum Mode {
    /// A primer covers a junction.
    Span,
    /// A long intron lies between the primers.
    Intron,
}

impl From<Mode> for JunctionMode {
    fn from(mode: Mode) -> Self {
        match mode {
            Mode::Span => Self::Span,
            Mode::Intron => Self::Intron,
        }
    }
}

/// Where the junctions come from.
#[derive(Debug, Clone, Default, Deserialize)]
pub struct Source {
    /// An accession, or `position:intron` items; empty takes the accession of
    /// the FASTA header.
    pub text: String,
    /// A GFF3, GenBank or feature table file to look the accession up in,
    /// instead of asking a server.
    pub file: Option<PathBuf>,
}

/// The servers asked about accessions, and the last transcript they gave.
pub struct Lookup {
    eutils: String,
    ensembl: String,
    proxy: bool,
    pause: Duration,
    /// When the last request left.
    sent: Mutex<Option<Instant>>,
    last: Mutex<Option<(String, Transcript)>>,
}

impl Default for Lookup {
    fn default() -> Self {
        Self::new(EUTILS, ENSEMBL, true, PAUSE)
    }
}

fn invalid(reason: impl Into<String>) -> PrimerError {
    PrimerError::InvalidParameter {
        name: "junctions",
        reason: reason.into(),
    }
}

const OTHERWISE: &str =
    "Choose a GFF3 or GenBank file, or type the junctions (e.g. 157:801, 390:384).";

/// Typed junctions: `position` or `position:intron`, separated by commas or
/// blanks. `None` if the text is empty or does not start with a digit, as no
/// accession does.
fn typed(text: &str) -> Option<Result<Vec<Junction>>> {
    if !text.starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let items = text
        .split(|c: char| c == ',' || c == ';' || c.is_whitespace())
        .filter(|item| !item.is_empty());
    let one = |item: &str| {
        let bad = || {
            invalid(format!(
                "{item:?} is not a junction: give the last base of the exon, and the intron \
                 length if known, as 157:801"
            ))
        };
        let (position, intron) = match item.split_once(':') {
            Some((position, intron)) => (position, Some(intron)),
            None => (item, None),
        };
        Ok(Junction {
            position: position.parse().map_err(|_| bad())?,
            intron_len: intron.map(str::parse).transpose().map_err(|_| bad())?,
        })
    };
    Some(items.map(one).collect())
}

/// The junctions `request` asks to respect, none if it asks nothing. A
/// transcript found by accession must have the length of the sequence.
pub fn resolve(
    request: &DesignRequest,
    lookup: &Lookup,
    cancel: &AtomicBool,
) -> Result<Vec<Junction>> {
    let Some(asked) = &request.junctions else {
        return Ok(Vec::new());
    };
    let text = asked.source.text.trim();
    if let Some(junctions) = typed(text) {
        return junctions;
    }
    let (header, sequence) = crate::read_template(&request.sequence)?;
    let named = request.sequence.trim_start().starts_with('>');
    let id = accession(match text {
        "" if named => &header,
        _ => text,
    });
    if id.is_empty() {
        return Err(invalid(format!(
            "no accession in a FASTA header: type one (NM_004994.3, ENST00000372330). {OTHERWISE}"
        )));
    }
    let transcript = match &asked.source.file {
        Some(path) => from_file(path, id, cancel)?,
        None => lookup.transcript(id, cancel)?,
    };
    check_length(&transcript, &sequence)?;
    if transcript.junctions.is_empty() {
        return Err(invalid(format!(
            "{} has a single exon: no primer can tell its cDNA from genomic DNA",
            transcript.id
        )));
    }
    Ok(transcript.junctions)
}

fn from_file(path: &Path, id: &str, cancel: &AtomicBool) -> Result<Transcript> {
    open_annotation(path, &[id], Some(cancel))?
        .remove(id)
        .ok_or_else(|| missing(id))
}

/// `NM_004994.3` into `NM_004994` and 3.
fn versioned(id: &str) -> (&str, Option<u32>) {
    id.rsplit_once('.')
        .and_then(|(name, v)| Some((name, Some(v.parse().ok()?))))
        .unwrap_or((id, None))
}

/// Whether `text` may go into an address.
fn plain(text: &str) -> bool {
    !text.is_empty()
        && text.len() <= 40
        && text
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || c == '_' || c == '.')
}

fn digits(text: &str) -> bool {
    !text.is_empty() && text.bytes().all(|b| b.is_ascii_digit())
}

fn is_refseq(name: &str) -> bool {
    ["NM_", "NR_", "XM_", "XR_"]
        .iter()
        .any(|p| name.strip_prefix(p).is_some_and(digits))
}

/// `ENST…`, or with the letters of a species before the `T`.
fn is_ensembl(name: &str) -> bool {
    name.strip_prefix("ENS").is_some_and(|rest| {
        let letters = rest.trim_end_matches(|c: char| c.is_ascii_digit());
        letters.len() < rest.len()
            && letters.ends_with('T')
            && letters.bytes().all(|b| b.is_ascii_uppercase())
    })
}

fn unexpected(server: &str) -> PrimerError {
    invalid(format!("{server} sent an unexpected answer. {OTHERWISE}"))
}

fn json(server: &str, body: &str) -> Result<Value> {
    serde_json::from_str(body).map_err(|_| unexpected(server))
}

/// What Ensembl says of a transcript.
#[derive(Deserialize)]
struct Looked {
    version: Option<u32>,
    strand: i8,
    #[serde(rename = "Exon")]
    exons: Vec<Exon>,
}

#[derive(Deserialize)]
struct Exon {
    start: u64,
    end: u64,
}

impl Lookup {
    /// Servers at `eutils` and `ensembl` (base addresses ending in `/`), asked
    /// no more often than every `pause`.
    #[must_use]
    pub fn new(eutils: &str, ensembl: &str, proxy: bool, pause: Duration) -> Self {
        Self {
            eutils: eutils.to_owned(),
            ensembl: ensembl.to_owned(),
            proxy,
            pause,
            sent: Mutex::new(None),
            last: Mutex::new(None),
        }
    }

    fn transcript(&self, id: &str, cancel: &AtomicBool) -> Result<Transcript> {
        let id = id.to_ascii_uppercase();
        let last = self.last.lock().unwrap_or_else(|p| p.into_inner()).clone();
        if let Some((asked, transcript)) = last {
            if asked == id {
                return Ok(transcript);
            }
        }
        let name = versioned(&id).0;
        let transcript = match (plain(&id), is_refseq(name), is_ensembl(name)) {
            (true, true, _) => self.refseq(&id, cancel)?,
            (true, _, true) => self.ensembl(&id, cancel)?,
            _ => {
                return Err(invalid(format!(
                    "{id:?} is not a RefSeq (NM_, NR_, XM_, XR_) or Ensembl (ENST) transcript \
                     accession: type one. {OTHERWISE}"
                )));
            }
        };
        *self.last.lock().unwrap_or_else(|p| p.into_inner()) = Some((id, transcript.clone()));
        Ok(transcript)
    }

    /// The gene of the accession, where it lies on its chromosome, and the
    /// features annotated there.
    fn refseq(&self, id: &str, cancel: &AtomicBool) -> Result<Transcript> {
        const NCBI: &str = "NCBI";
        let (name, version) = versioned(id);
        let found = self.get_ok(
            NCBI,
            &format!(
                "{}esearch.fcgi?db=gene&term={name}%5Baccn%5D&retmode=json",
                self.eutils
            ),
            cancel,
        )?;
        let found = json(NCBI, &found)?;
        let list = found["esearchresult"]["idlist"]
            .as_array()
            .ok_or_else(|| unexpected(NCBI))?;
        let Some(gene) = list.first() else {
            return Err(invalid(format!("NCBI has no gene for {id}. {OTHERWISE}")));
        };
        let gene = gene
            .as_str()
            .filter(|g| digits(g))
            .ok_or_else(|| unexpected(NCBI))?;
        let summary = self.get_ok(
            NCBI,
            &format!(
                "{}esummary.fcgi?db=gene&id={gene}&retmode=json",
                self.eutils
            ),
            cancel,
        )?;
        let summary = json(NCBI, &summary)?;
        let place = &summary["result"][gene]["genomicinfo"][0];
        // 0-based, the start after the stop on the minus strand.
        let (Some(chromosome), Some(a), Some(b)) = (
            place["chraccver"].as_str().filter(|c| plain(c)),
            place["chrstart"].as_u64(),
            place["chrstop"].as_u64(),
        ) else {
            return Err(invalid(format!(
                "NCBI does not place the gene of {id} on a genome. {OTHERWISE}"
            )));
        };
        let table = self.get_ok(
            NCBI,
            &format!(
                "{}efetch.fcgi?db=nuccore&id={chromosome}&seq_start={}&seq_stop={}&rettype=ft&retmode=text",
                self.eutils,
                a.min(b).saturating_add(1),
                a.max(b).saturating_add(1),
            ),
            cancel,
        )?;
        if !table.trim_start().starts_with(">Feature") {
            return Err(unexpected(NCBI));
        }
        let mut read = read_annotation(table.as_bytes(), &[id, name], Some(cancel))?;
        if let Some(transcript) = read.remove(id) {
            return Ok(transcript);
        }
        Err(match (version, read.remove(name)) {
            (Some(_), Some(current)) => invalid(format!(
                "you asked for {id} but NCBI's current annotation has {}: paste that version \
                 and name it",
                current.id
            )),
            _ => invalid(format!(
                "{id} is not in NCBI's annotation of its gene. {OTHERWISE}"
            )),
        })
    }

    fn ensembl(&self, id: &str, cancel: &AtomicBool) -> Result<Transcript> {
        const SERVER: &str = "Ensembl";
        let (name, version) = versioned(id);
        let url = format!("{}lookup/id/{name}?expand=1", self.ensembl);
        let (status, body) = self.get(SERVER, &url, cancel)?;
        match status {
            200 => {}
            400 | 404 => {
                let why = json(SERVER, &body)?;
                let why = why["error"].as_str().ok_or_else(|| unexpected(SERVER))?;
                return Err(invalid(format!("Ensembl: {why}. {OTHERWISE}")));
            }
            _ => {
                return Err(invalid(format!("Ensembl answered {status}. {OTHERWISE}")));
            }
        }
        let found: Looked = serde_json::from_str(&body).map_err(|_| unexpected(SERVER))?;
        if let (Some(asked), Some(current)) = (version, found.version) {
            if asked != current {
                return Err(invalid(format!(
                    "you asked for {id} but Ensembl has {name}.{current}: paste that version \
                     and name it"
                )));
            }
        }
        let full = found
            .version
            .map_or_else(|| name.to_owned(), |v| format!("{name}.{v}"));
        let exons = found.exons.iter().map(|e| (e.start, e.end)).collect();
        from_exons(&full, exons, found.strand < 0)
    }

    fn get_ok(&self, server: &str, url: &str, cancel: &AtomicBool) -> Result<String> {
        match self.get(server, url, cancel)? {
            (200, body) => Ok(body),
            (status, _) => Err(invalid(format!("{server} answered {status}. {OTHERWISE}"))),
        }
    }

    /// Status and body of `url`, asked again if turned down as too frequent.
    fn get(&self, server: &str, url: &str, cancel: &AtomicBool) -> Result<(u16, String)> {
        let mut tries = 1;
        loop {
            self.wait(tries, cancel)?;
            let (status, body) = self.once(server, url, cancel)?;
            if status != 429 && !body.contains("API rate limit exceeded") {
                return Ok((status, body));
            }
            if tries == TRIES {
                return Err(invalid(format!(
                    "{server} is busy: try again in a moment. {OTHERWISE}"
                )));
            }
            tries += 1;
        }
    }

    /// Waits until `times` pauses have passed since the last request.
    fn wait(&self, times: u32, cancel: &AtomicBool) -> Result<()> {
        let mut sent = self.sent.lock().unwrap_or_else(|p| p.into_inner());
        let until = sent.map(|at| at + self.pause * times);
        loop {
            if cancel.load(Ordering::Relaxed) {
                return Err(PrimerError::Cancelled);
            }
            let left = until.map_or(Duration::ZERO, |u| {
                u.saturating_duration_since(Instant::now())
            });
            if left.is_zero() {
                break;
            }
            std::thread::sleep(left.min(TICK));
        }
        *sent = Some(Instant::now());
        Ok(())
    }

    /// One request, on a thread of its own so that a stop never waits for the
    /// server.
    fn once(&self, server: &str, url: &str, cancel: &AtomicBool) -> Result<(u16, String)> {
        let mut config = Agent::config_builder()
            .http_status_as_error(false)
            .timeout_connect(Some(CONNECT))
            .timeout_global(Some(TOTAL))
            .tls_config(
                TlsConfig::builder()
                    .root_certs(RootCerts::PlatformVerifier)
                    .build(),
            );
        if !self.proxy {
            config = config.proxy(None);
        }
        let agent: Agent = config.build().into();
        let (send, receive) = mpsc::sync_channel(1);
        let url = url.to_owned();
        std::thread::spawn(move || {
            let answer = || {
                let response = agent
                    .get(&url)
                    .header("Accept", "application/json")
                    .call()
                    .map_err(|e| e.to_string())?;
                let status = response.status().as_u16();
                let mut body = String::new();
                response
                    .into_body()
                    .into_reader()
                    .take(MAX_ANSWER + 1)
                    .read_to_string(&mut body)
                    .map_err(|e| e.to_string())?;
                if body.len() as u64 > MAX_ANSWER {
                    return Err("the answer is too large".to_owned());
                }
                Ok((status, body))
            };
            // Nobody listens after a stop.
            let _ = send.send(answer());
        });
        let lost = |why: &str| {
            invalid(format!(
                "cannot get an answer from {server}: {why}. {OTHERWISE}"
            ))
        };
        loop {
            if cancel.load(Ordering::Relaxed) {
                return Err(PrimerError::Cancelled);
            }
            match receive.recv_timeout(TICK) {
                Ok(answer) => return answer.map_err(|why| lost(&why)),
                Err(RecvTimeoutError::Timeout) => {}
                Err(RecvTimeoutError::Disconnected) => return Err(lost("the request failed")),
            }
        }
    }
}
