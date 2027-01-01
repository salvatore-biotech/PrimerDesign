//! List files: opening, writing and importing counts.

use std::fs::File;
use std::io::{BufRead, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

use memmap2::Mmap;
use primerdesign_core::{Base, PrimerError, Result};

use crate::map::map;
use crate::records::{HEADER_LEN, KmerTable, corrupt, header};
use crate::word::{MAX_K, canonical, encode};

/// Longest accepted line of a counts file.
const MAX_LINE: u64 = 1024;

fn io_error(path: &Path) -> impl FnOnce(std::io::Error) -> PrimerError + '_ {
    move |source| PrimerError::Io {
        path: path.to_path_buf(),
        source,
    }
}

fn at_path(path: &Path, error: PrimerError) -> PrimerError {
    match error {
        PrimerError::CorruptIndex { reason, .. } => PrimerError::CorruptIndex {
            path: Some(path.to_path_buf()),
            reason,
        },
        other => other,
    }
}

#[derive(Debug)]
enum Bytes {
    Mapped(Mmap),
    Owned(Vec<u8>),
}

impl std::ops::Deref for Bytes {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        match self {
            Self::Mapped(map) => map,
            Self::Owned(bytes) => bytes,
        }
    }
}

/// A list, memory mapped or loaded. Look-ups do not allocate.
#[derive(Debug)]
pub struct KmerList {
    data: Bytes,
    path: PathBuf,
}

impl KmerList {
    /// Maps `path` and checks header and size only: call [`Self::verify`] on
    /// files of unknown origin, or wrong records give wrong frequencies.
    ///
    /// The file must not be truncated or rewritten in place while the list is
    /// open: the next look-up would end the process with a bus error. Use
    /// [`Self::load`] where that cannot be ruled out. On Windows an open list
    /// cannot be replaced either.
    pub fn open(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let (file, _) = regular_file(path)?;
        let data = Bytes::Mapped(map(&file).map_err(io_error(path))?);
        Self::checked(data, path)
    }

    /// Like [`Self::open`], but reads the whole file into memory.
    pub fn load(path: impl AsRef<Path>) -> Result<Self> {
        let path = path.as_ref();
        let (mut file, len) = regular_file(path)?;
        let mut bytes = Vec::new();
        usize::try_from(len)
            .ok()
            .and_then(|len| bytes.try_reserve_exact(len).ok())
            .ok_or_else(|| io_error(path)(std::io::ErrorKind::OutOfMemory.into()))?;
        file.read_to_end(&mut bytes).map_err(io_error(path))?;
        Self::checked(Bytes::Owned(bytes), path)
    }

    fn checked(data: Bytes, path: &Path) -> Result<Self> {
        KmerTable::parse(&data).map_err(|e| at_path(path, e))?;
        Ok(Self {
            data,
            path: path.to_path_buf(),
        })
    }

    /// The records.
    pub fn table(&self) -> Result<KmerTable<'_>> {
        KmerTable::parse(&self.data).map_err(|e| at_path(&self.path, e))
    }

    /// Scans every record (see [`KmerTable::verify`]).
    pub fn verify(&self) -> Result<()> {
        self.table()?.verify().map_err(|e| at_path(&self.path, e))
    }

    /// The file the list was opened from.
    #[must_use]
    pub fn path(&self) -> &Path {
        &self.path
    }
}

/// Opens a regular file of at least one header, returning its length.
fn regular_file(path: &Path) -> Result<(File, u64)> {
    let check = |m: std::fs::Metadata| {
        if m.is_file() && m.len() >= HEADER_LEN as u64 {
            Ok(m.len())
        } else {
            Err(at_path(path, corrupt("not a file of at least one header")))
        }
    };
    // Checked before opening, because opening a FIFO blocks.
    check(std::fs::metadata(path).map_err(io_error(path))?)?;
    let file = File::open(path).map_err(io_error(path))?;
    let len = check(file.metadata().map_err(io_error(path))?)?;
    Ok((file, len))
}

/// Writes `(word, frequency)` pairs as a list file. Words may come in any order
/// and orientation: they are made canonical, sorted and summed (saturating).
/// The file is completed under a temporary name and then renamed over `path`.
pub fn write_list(
    path: impl AsRef<Path>,
    k: usize,
    counts: impl IntoIterator<Item = (u64, u32)>,
) -> Result<()> {
    let path = path.as_ref();
    check_k(k)?;
    let mut records = Vec::new();
    for (word, count) in counts {
        if k < MAX_K && word >> (2 * k) != 0 {
            return Err(PrimerError::InvalidParameter {
                name: "word",
                reason: format!("{word} does not fit in {k} bases"),
            });
        }
        if count > 0 {
            records.push((canonical(word, k), count));
        }
    }
    records.sort_unstable_by_key(|r| r.0);
    records.dedup_by(|next, kept| {
        let same = next.0 == kept.0;
        if same {
            kept.1 = kept.1.saturating_add(next.1);
        }
        same
    });

    let name = path
        .file_name()
        .ok_or_else(|| PrimerError::InvalidParameter {
            name: "path",
            reason: format!("{} has no file name", path.display()),
        })?;
    // Short and unique per process and call, whatever the length of `name`.
    static SERIAL: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    let serial = SERIAL.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let temporary = path.with_file_name(format!(
        ".{:.32}.{}.{serial}.tmp",
        name.to_string_lossy(),
        std::process::id()
    ));
    let written = (|| {
        let mut out = BufWriter::new(File::create_new(&temporary)?);
        out.write_all(&header(k, records.len()))?;
        for (word, count) in &records {
            out.write_all(&word.to_le_bytes())?;
            out.write_all(&count.to_le_bytes())?;
        }
        out.into_inner()?.sync_all()?;
        std::fs::rename(&temporary, path)
    })();
    written.map_err(|source| {
        // Best effort: the error worth reporting is the first one.
        let _ = std::fs::remove_file(&temporary);
        io_error(path)(source)
    })
}

fn check_k(k: usize) -> Result<()> {
    if k == 0 || k > MAX_K {
        return Err(PrimerError::InvalidParameter {
            name: "k",
            reason: format!("{k} is not within 1..={MAX_K}"),
        });
    }
    Ok(())
}

/// Reads a text dump with one `WORD FREQUENCY` pair per line, separated by
/// blanks or tabs, as k-mer counters print them. Empty lines are skipped.
pub fn read_counts(reader: impl BufRead, k: usize) -> Result<Vec<(u64, u32)>> {
    check_k(k)?;
    let mut reader = reader;
    let mut counts = Vec::new();
    let mut line = Vec::new();
    for number in 1usize.. {
        line.clear();
        // Bounded, so that a file without newlines cannot exhaust memory.
        let read = (&mut reader)
            .take(MAX_LINE)
            .read_until(b'\n', &mut line)
            .map_err(io_error(Path::new("<counts>")))?;
        if read == 0 {
            break;
        }
        let bad = |what: &str| corrupt(format!("line {number}: {what}"));
        if read as u64 == MAX_LINE && line.last() != Some(&b'\n') {
            return Err(bad("line too long"));
        }
        let mut fields = line
            .split(u8::is_ascii_whitespace)
            .filter(|f| !f.is_empty());
        let Some(text) = fields.next() else {
            continue;
        };
        let word = (text.len() == k)
            .then(|| {
                text.iter()
                    .map(|&b| Base::from_ascii(b))
                    .collect::<Option<Vec<_>>>()
            })
            .flatten()
            .and_then(|bases| encode(&bases))
            .ok_or_else(|| bad("expected a word of k bases A, C, G or T"))?;
        let count = fields
            .next()
            .and_then(|f| std::str::from_utf8(f).ok())
            .and_then(|f| f.parse::<u32>().ok())
            .ok_or_else(|| bad("expected a frequency that fits 32 bits"))?;
        if fields.next().is_some() {
            return Err(bad("unexpected third field"));
        }
        counts.push((word, count));
    }
    Ok(counts)
}
