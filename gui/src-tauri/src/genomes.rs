//! The built-in genomes: downloaded from NCBI once, on a background thread,
//! and kept on disk in the packed form of [`Genome::write_packed`].
//!
//! For each genome `ID` the directory holds `ID.pdg` once ready, before that
//! `ID.fna.gz.part`, and `ID.stopped` if the user does not want it to start by
//! itself.

use std::fs::{self, File, OpenOptions};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver, RecvTimeoutError};
use std::sync::{Arc, Condvar, Mutex, MutexGuard};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use primerdesign_core::PrimerError;
use primerdesign_masker::Genome;
use serde::Serialize;
use ureq::Agent;
use ureq::tls::{RootCerts, TlsConfig};

/// Failures in a row, with no new byte kept, before giving up.
const MAX_FAILURES: u32 = 5;
/// How often a waiting thread looks at its stop flag.
const TICK: Duration = Duration::from_millis(100);
const ELSEWHERE: &str = "Being downloaded in another window";

/// A genome the application knows how to get.
#[derive(Debug, Clone)]
pub struct Spec {
    /// Short identifier, also the file name.
    pub id: &'static str,
    /// Name shown to the user.
    pub name: &'static str,
    /// How a sentence calls it, after "The".
    pub what: &'static str,
    /// The gzip compressed FASTA.
    pub url: String,
    /// Its size in bytes.
    pub size: u64,
    /// [`Genome::checksum`] of its sequences.
    pub checksum: u64,
}

/// E. coli first: it is ready in seconds.
#[must_use]
pub fn built_ins() -> Vec<Spec> {
    const NCBI: &str = "https://ftp.ncbi.nlm.nih.gov/genomes/all";
    vec![
        Spec {
            id: "ecoli",
            name: "E. coli K-12 (ASM584v2)",
            what: "E. coli genome",
            url: format!(
                "{NCBI}/GCF/000/005/845/GCF_000005845.2_ASM584v2/\
                 GCF_000005845.2_ASM584v2_genomic.fna.gz"
            ),
            size: 1_379_902,
            checksum: ECOLI_CHECKSUM,
        },
        Spec {
            id: "human",
            name: "Human (GRCh38)",
            what: "human genome",
            url: format!(
                "{NCBI}/GCA/000/001/405/GCA_000001405.15_GRCh38/\
                 seqs_for_alignment_pipelines.ucsc_ids/\
                 GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz"
            ),
            size: 872_949_833,
            checksum: HUMAN_CHECKSUM,
        },
    ]
}

// Of the files whose MD5 NCBI publishes, downloaded on 2027-01-01.
const ECOLI_CHECKSUM: u64 = 0x2b9b_be15_328e_2540;
const HUMAN_CHECKSUM: u64 = 0xf279_1ae8_d9a9_9f68;

/// Timing and network choices; tests shorten the waits.
#[derive(Debug, Clone)]
pub struct Options {
    /// Pause after the first failure; it doubles after each one.
    pub first_pause: Duration,
    /// Longest wait for a connection.
    pub connect: Duration,
    /// Longest silence of the server.
    pub stall: Duration,
    /// How often to look again while another window downloads.
    pub recheck: Duration,
    /// Whether the proxy variables of the environment apply.
    pub proxy: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            first_pause: Duration::from_secs(2),
            connect: Duration::from_secs(30),
            stall: Duration::from_secs(60),
            recheck: Duration::from_secs(3),
            proxy: true,
        }
    }
}

/// Where a genome stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum State {
    /// On disk.
    Ready,
    /// Queued.
    Waiting,
    /// Being fetched.
    Downloading,
    /// Being converted to the packed form.
    Preparing,
    /// Stopped by the user.
    Stopped,
    /// Given up until a retry or the next launch.
    Failed,
}

/// What the window shows of one genome.
#[derive(Debug, Clone, Serialize)]
pub struct GenomeStatus {
    /// Identifier.
    pub id: &'static str,
    /// Name.
    pub name: &'static str,
    /// State.
    pub state: State,
    /// Bytes downloaded.
    pub done: u64,
    /// Bytes to download.
    pub total: u64,
    /// Why it failed, or why it waits.
    pub error: Option<String>,
}

struct Entry {
    state: State,
    done: u64,
    error: Option<String>,
    /// Replaced at every restart, so that an old run changes nothing.
    stop: Arc<AtomicBool>,
}

struct Shared {
    dir: PathBuf,
    specs: Vec<Spec>,
    options: Options,
    entries: Mutex<Vec<Entry>>,
    wake: Condvar,
    quit: AtomicBool,
}

enum Halt {
    Stopped,
    Failed(String),
}

/// What the thread that reads from the server sends.
enum Message {
    Head {
        status: u16,
        /// First byte of a partial answer.
        from: Option<u64>,
        length: Option<u64>,
    },
    Data(Vec<u8>),
    End,
    Lost(String),
}

/// The genomes of one directory and the thread that gets them.
pub struct Store {
    shared: Arc<Shared>,
    worker: Option<JoinHandle<()>>,
}

impl Store {
    /// The built-in genomes in `dir`, which is created only when needed.
    /// Missing ones start downloading at once, on another thread.
    #[must_use]
    pub fn new(dir: PathBuf) -> Self {
        Self::with(dir, built_ins(), Options::default())
    }

    /// As [`Store::new`], with other genomes and timing.
    #[must_use]
    pub fn with(dir: PathBuf, specs: Vec<Spec>, options: Options) -> Self {
        let entries = specs
            .iter()
            .map(|spec| {
                let ready = file(&dir, spec.id, "pdg").is_file();
                let state = if ready {
                    State::Ready
                } else if file(&dir, spec.id, "stopped").exists() {
                    State::Stopped
                } else {
                    State::Waiting
                };
                Entry {
                    state,
                    done: if ready {
                        spec.size
                    } else {
                        length(&file(&dir, spec.id, "fna.gz.part"))
                    },
                    error: None,
                    stop: Arc::default(),
                }
            })
            .collect();
        let shared = Arc::new(Shared {
            dir,
            specs,
            options,
            entries: Mutex::new(entries),
            wake: Condvar::new(),
            quit: AtomicBool::new(false),
        });
        let background = Arc::clone(&shared);
        let worker = std::thread::spawn(move || background.work());
        Self {
            shared,
            worker: Some(worker),
        }
    }

    /// Every genome, in download order.
    #[must_use]
    pub fn status(&self) -> Vec<GenomeStatus> {
        let entries = self.shared.entries();
        self.shared
            .specs
            .iter()
            .zip(entries.iter())
            .map(|(spec, entry)| GenomeStatus {
                id: spec.id,
                name: spec.name,
                state: entry.state,
                done: entry.done,
                total: spec.size,
                error: entry.error.clone(),
            })
            .collect()
    }

    /// Stops getting a genome, keeping what was downloaded, until
    /// [`Store::start`].
    pub fn stop(&self, id: &str) {
        let Some(index) = self.shared.index(id) else {
            return;
        };
        let mut entries = self.shared.entries();
        let entry = &mut entries[index];
        if entry.state == State::Ready {
            return;
        }
        entry.stop.store(true, Ordering::Relaxed);
        entry.state = State::Stopped;
        entry.error = None;
        // Without the marker the next launch would merely start again.
        let _ = fs::create_dir_all(&self.shared.dir);
        let _ = File::create(self.shared.file(index, "stopped"));
        drop(entries);
        self.shared.wake.notify_all();
    }

    /// Downloads or resumes a stopped or failed genome.
    pub fn start(&self, id: &str) {
        let Some(index) = self.shared.index(id) else {
            return;
        };
        let mut entries = self.shared.entries();
        if matches!(entries[index].state, State::Stopped | State::Failed) {
            self.shared.queue(index, &mut entries[index]);
        }
    }

    /// Deletes a genome found damaged and gets it again.
    pub fn discard(&self, id: &str) {
        let Some(index) = self.shared.index(id) else {
            return;
        };
        let mut entries = self.shared.entries();
        let _ = fs::remove_file(self.shared.file(index, "pdg"));
        entries[index].done = 0;
        self.shared.queue(index, &mut entries[index]);
    }

    /// The file of a ready genome, or what to tell the user.
    pub fn path(&self, id: &str) -> Result<PathBuf, String> {
        let index = self
            .shared
            .index(id)
            .ok_or_else(|| format!("Unknown genome {id:?}."))?;
        let spec = &self.shared.specs[index];
        let entries = self.shared.entries();
        let entry = &entries[index];
        let what = spec.what;
        Err(match entry.state {
            State::Ready => return Ok(self.shared.file(index, "pdg")),
            State::Downloading => format!(
                "The {what} is still downloading ({}%).",
                entry.done.saturating_mul(100) / spec.size.max(1)
            ),
            State::Preparing => format!("The {what} is still being prepared."),
            State::Waiting | State::Stopped | State::Failed => {
                format!("The {what} has not been downloaded yet.")
            }
        })
    }
}

impl Drop for Store {
    fn drop(&mut self) {
        self.shared.quit.store(true, Ordering::Relaxed);
        for entry in self.shared.entries().iter() {
            entry.stop.store(true, Ordering::Relaxed);
        }
        self.shared.wake.notify_all();
        if let Some(worker) = self.worker.take() {
            let _ = worker.join();
        }
    }
}

fn file(dir: &Path, id: &str, extension: &str) -> PathBuf {
    dir.join(format!("{id}.{extension}"))
}

fn length(path: &Path) -> u64 {
    fs::metadata(path).map_or(0, |m| m.len())
}

fn local(error: std::io::Error) -> Halt {
    Halt::Failed(format!("Cannot write to disk: {error}"))
}

impl Shared {
    fn entries(&self) -> MutexGuard<'_, Vec<Entry>> {
        self.entries
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
    }

    fn index(&self, id: &str) -> Option<usize> {
        self.specs.iter().position(|spec| spec.id == id)
    }

    fn file(&self, index: usize, extension: &str) -> PathBuf {
        file(&self.dir, self.specs[index].id, extension)
    }

    fn queue(&self, index: usize, entry: &mut Entry) {
        let _ = fs::remove_file(self.file(index, "stopped"));
        entry.state = State::Waiting;
        entry.error = None;
        entry.stop = Arc::default();
        self.wake.notify_all();
    }

    /// Changes the entry unless the run that holds `stop` was stopped.
    fn update(&self, index: usize, stop: &Arc<AtomicBool>, change: impl FnOnce(&mut Entry)) {
        let mut entries = self.entries();
        let entry = &mut entries[index];
        if Arc::ptr_eq(&entry.stop, stop) && !stop.load(Ordering::Relaxed) {
            change(entry);
        }
    }

    /// The lock that keeps two windows from writing the same files. Whoever
    /// gets it removes what an interrupted conversion left.
    fn lock(&self) -> std::io::Result<Option<File>> {
        fs::create_dir_all(&self.dir)?;
        let lock = OpenOptions::new()
            .create(true)
            .truncate(false)
            .write(true)
            .open(self.dir.join("lock"))?;
        // By its full name: newer `std` has a method of the same name.
        if fs4::FileExt::try_lock(&lock).is_err() {
            return Ok(None);
        }
        for index in 0..self.specs.len() {
            let _ = fs::remove_file(self.file(index, "pdg.tmp"));
        }
        Ok(Some(lock))
    }

    fn work(&self) {
        // Leftovers go even if there is nothing to download.
        if self.dir.is_dir() {
            drop(self.lock());
        }
        let mut held: Option<File> = None;
        while !self.quit.load(Ordering::Relaxed) {
            let mut entries = self.entries();
            // Again under the mutex, which `drop` takes before its wake-up.
            if self.quit.load(Ordering::Relaxed) {
                return;
            }
            let Some(index) = entries.iter().position(|e| e.state == State::Waiting) else {
                held = None;
                // Checked under the mutex that `queue` holds: no wake is lost.
                let _unused = self.wake.wait_timeout(entries, Duration::from_secs(3600));
                continue;
            };
            if held.is_none() {
                match self.lock() {
                    Ok(Some(lock)) => held = Some(lock),
                    Ok(None) => {
                        for (i, entry) in entries.iter_mut().enumerate() {
                            if entry.state != State::Waiting {
                                continue;
                            }
                            if self.file(i, "pdg").is_file() {
                                entry.state = State::Ready;
                                entry.done = self.specs[i].size;
                                entry.error = None;
                            } else {
                                entry.done = length(&self.file(i, "fna.gz.part"));
                                entry.error = Some(ELSEWHERE.into());
                            }
                        }
                        let _unused = self.wake.wait_timeout(entries, self.options.recheck);
                        continue;
                    }
                    Err(error) => {
                        entries[index].state = State::Failed;
                        entries[index].error = Some(format!("Cannot write to disk: {error}"));
                        continue;
                    }
                }
                for entry in entries.iter_mut() {
                    entry.error = entry.error.take().filter(|e| e != ELSEWHERE);
                }
            }
            // The other window may have finished it, or have been told to stop.
            let entry = &mut entries[index];
            if self.file(index, "pdg").is_file() {
                entry.state = State::Ready;
                entry.done = self.specs[index].size;
                continue;
            }
            if self.file(index, "stopped").exists() {
                entry.state = State::Stopped;
                continue;
            }
            let stop = Arc::clone(&entry.stop);
            drop(entries);
            match self.get(index, &stop) {
                Ok(()) => self.update(index, &stop, |e| {
                    e.state = State::Ready;
                    e.done = self.specs[index].size;
                }),
                Err(Halt::Failed(message)) => self.update(index, &stop, |e| {
                    e.state = State::Failed;
                    e.error = Some(message);
                }),
                Err(Halt::Stopped) => {}
            }
        }
    }

    /// Downloads and converts, with one fresh start if the file is damaged.
    fn get(&self, index: usize, stop: &Arc<AtomicBool>) -> Result<(), Halt> {
        let part = self.file(index, "fna.gz.part");
        let mut again = true;
        loop {
            self.download(index, stop)?;
            self.update(index, stop, |e| e.state = State::Preparing);
            match Genome::open(&part, Some(stop)) {
                Ok(genome) if genome.checksum() == self.specs[index].checksum => {
                    let tmp = self.file(index, "pdg.tmp");
                    let mut out = File::create(&tmp).map_err(local)?;
                    genome.write_packed(&mut out).map_err(local)?;
                    drop(genome); // over a gigabyte for the human one
                    out.sync_all().map_err(local)?;
                    fs::rename(&tmp, self.file(index, "pdg")).map_err(local)?;
                    let _ = fs::remove_file(&part);
                    return Ok(());
                }
                Err(PrimerError::Cancelled) => return Err(Halt::Stopped),
                Ok(_) | Err(_) => {
                    fs::remove_file(&part).map_err(local)?;
                    if !again {
                        return Err(Halt::Failed("The downloaded file is damaged.".into()));
                    }
                    again = false;
                }
            }
        }
    }

    /// Completes the part file, resuming and retrying.
    fn download(&self, index: usize, stop: &Arc<AtomicBool>) -> Result<(), Halt> {
        let part = self.file(index, "fna.gz.part");
        let size = self.specs[index].size;
        let mut config = Agent::config_builder()
            .http_status_as_error(false)
            .timeout_connect(Some(self.options.connect))
            .timeout_global(Some(Duration::from_secs(24 * 3600)))
            .tls_config(
                TlsConfig::builder()
                    .root_certs(RootCerts::PlatformVerifier)
                    .build(),
            );
        if !self.options.proxy {
            config = config.proxy(None);
        }
        let agent: Agent = config.build().into();
        let mut best = length(&part);
        let mut failures = 0;
        loop {
            if stop.load(Ordering::Relaxed) {
                return Err(Halt::Stopped);
            }
            let have = length(&part);
            if have == size {
                return Ok(());
            }
            if have > size {
                fs::remove_file(&part).map_err(local)?;
                continue;
            }
            self.update(index, stop, |e| {
                e.state = State::Downloading;
                e.done = have;
            });
            let reason = match self.attempt(&agent, index, have, stop) {
                Ok(()) => "The download was cut short.".to_owned(),
                Err(Halt::Failed(reason)) => reason,
                Err(Halt::Stopped) => return Err(Halt::Stopped),
            };
            let now = length(&part);
            if now == size {
                return Ok(());
            }
            // Only going further than ever counts: a server that always
            // restarts and breaks off would otherwise be tried for ever.
            if now > best {
                best = now;
                failures = 0;
            } else {
                failures += 1;
                if failures >= MAX_FAILURES {
                    return Err(Halt::Failed(reason));
                }
            }
            let pause = self.options.first_pause * (1 << failures.saturating_sub(1));
            let since = Instant::now();
            while since.elapsed() < pause && !stop.load(Ordering::Relaxed) {
                std::thread::sleep(TICK.min(pause));
            }
        }
    }

    /// One request, appended to the `have` bytes of the part file.
    fn attempt(
        &self,
        agent: &Agent,
        index: usize,
        have: u64,
        stop: &Arc<AtomicBool>,
    ) -> Result<(), Halt> {
        let part = self.file(index, "fna.gz.part");
        let size = self.specs[index].size;
        let failed = |reason: &str| Halt::Failed(reason.to_owned());
        let messages = request(agent.clone(), self.specs[index].url.clone(), have);
        let Message::Head {
            status,
            from,
            length,
        } = self.receive(&messages, stop)?
        else {
            return Err(failed("Cannot reach the server."));
        };
        let offset = match status {
            200 => 0,
            206 if from == Some(have) => have,
            206 | 416 => {
                let _ = fs::remove_file(&part);
                return Err(failed("The server cannot resume the download."));
            }
            _ => return Err(Halt::Failed(format!("The server answered {status}."))),
        };
        let unexpected = "The file on the server is not the expected one.";
        if length.is_some_and(|length| offset.checked_add(length) != Some(size)) {
            return Err(failed(unexpected));
        }
        let mut out = OpenOptions::new()
            .create(true)
            .write(true)
            .append(offset > 0)
            .truncate(offset == 0)
            .open(&part)
            .map_err(local)?;
        let mut written = offset;
        loop {
            match self.receive(&messages, stop)? {
                Message::Data(data) => {
                    written += data.len() as u64;
                    if written > size {
                        drop(out);
                        let _ = fs::remove_file(&part);
                        return Err(failed(unexpected));
                    }
                    out.write_all(&data).map_err(local)?;
                    self.update(index, stop, |e| e.done = written);
                }
                Message::End => return Ok(()),
                Message::Lost(_) | Message::Head { .. } => {
                    return Err(failed("The connection was lost."));
                }
            }
        }
    }

    /// The next message, unless stopped or the server stays silent.
    fn receive(&self, messages: &Receiver<Message>, stop: &AtomicBool) -> Result<Message, Halt> {
        let since = Instant::now();
        loop {
            if stop.load(Ordering::Relaxed) {
                return Err(Halt::Stopped);
            }
            match messages.recv_timeout(TICK) {
                Ok(Message::Lost(reason)) => {
                    return Err(Halt::Failed(format!("Download failed: {reason}")));
                }
                Ok(message) => return Ok(message),
                Err(RecvTimeoutError::Timeout) if since.elapsed() < self.options.stall => {}
                Err(_) => return Err(Halt::Failed("The server stopped responding.".into())),
            }
        }
    }
}

/// Asks for the file from byte `have` on a thread of its own, so that a stop
/// or a silent server never leaves the caller blocked in a read.
fn request(agent: Agent, url: String, have: u64) -> Receiver<Message> {
    let (send, receive) = mpsc::sync_channel(8);
    std::thread::spawn(move || {
        let mut request = agent.get(&url);
        if have > 0 {
            request = request.header("Range", format!("bytes={have}-"));
        }
        let response = match request.call() {
            Ok(response) => response,
            Err(error) => {
                let _ = send.send(Message::Lost(error.to_string()));
                return;
            }
        };
        let header = |name| response.headers().get(name)?.to_str().ok();
        let head = Message::Head {
            status: response.status().as_u16(),
            from: header("content-range")
                .and_then(|v| v.strip_prefix("bytes ")?.split('-').next()?.parse().ok()),
            length: header("content-length").and_then(|v| v.parse().ok()),
        };
        if send.send(head).is_err() {
            return;
        }
        let mut body = response.into_body().into_reader();
        let mut buffer = vec![0; 1 << 18];
        loop {
            let message = match body.read(&mut buffer) {
                Ok(0) => Message::End,
                Ok(n) => Message::Data(buffer[..n].to_vec()),
                Err(error) => Message::Lost(error.to_string()),
            };
            let last = !matches!(message, Message::Data(_));
            if send.send(message).is_err() || last {
                return;
            }
        }
    });
    receive
}
