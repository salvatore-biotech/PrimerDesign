//! Exon junctions of transcripts, from an annotation: GFF3, a GenBank flat
//! file or an NCBI feature table.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

use primerdesign_core::{Junction, PrimerError, Result};

/// Longest line accepted.
const MAX_LINE: usize = 1 << 20;
/// Most exons kept, over all transcripts asked for; also the most transcript
/// versions remembered.
const MAX_EXONS: usize = 1 << 20;
/// A shorter "intron" is a gap in the alignment of the transcript to the
/// genome, as `RefSeq` annotates them: the exons around it are one.
const MIN_INTRON: u64 = 30;

/// Where the exons of one transcript meet.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Transcript {
    /// Accession, with its version where the annotation has one.
    pub id: String,
    /// Sum of the exon lengths.
    pub len: usize,
    /// Junctions in the order of the transcript.
    pub junctions: Vec<Junction>,
}

fn invalid(reason: impl Into<String>) -> PrimerError {
    PrimerError::InvalidParameter {
        name: "annotation",
        reason: reason.into(),
    }
}

/// The error for a transcript that the annotation does not hold.
#[must_use]
pub fn missing(id: &str) -> PrimerError {
    invalid(format!("{id} is not in the annotation"))
}

/// The identifier in a FASTA header or record name: its first word, up to `|`.
/// `ref|NM_x.1|` is accepted too.
#[must_use]
pub fn accession(header: &str) -> &str {
    let word = header.split_ascii_whitespace().next().unwrap_or_default();
    let word = word.strip_prefix("ref|").unwrap_or(word);
    word.split('|').next().unwrap_or_default()
}

/// Splits `NM_000546.6` into the accession and the version.
fn versioned(id: &str) -> (&str, Option<u32>) {
    id.rsplit_once('.')
        .and_then(|(name, v)| Some((name, Some(v.parse().ok()?))))
        .unwrap_or((id, None))
}

/// Refuses a `sequence` that is not the whole of `transcript`: it must have the
/// length of the exons, or be longer by a poly-A tail only.
pub fn check_length(transcript: &Transcript, sequence: &str) -> Result<()> {
    let tail = sequence.as_bytes().get(transcript.len..);
    if tail.is_some_and(|t| t.iter().all(|b| b.eq_ignore_ascii_case(&b'A'))) {
        return Ok(());
    }
    Err(PrimerError::InvalidParameter {
        name: "junctions",
        reason: format!(
            "the sequence has {} bases but the exons of {} add up to {}: paste the whole \
             transcript",
            sequence.len(),
            transcript.id,
            transcript.len
        ),
    })
}

/// The junctions of a transcript from the genomic intervals of its exons,
/// 1-based and inclusive, in any order. `reverse` is the minus strand.
pub fn from_exons(id: &str, mut exons: Vec<(u64, u64)>, reverse: bool) -> Result<Transcript> {
    let bad = |what: &str| invalid(format!("{id}: {what}"));
    if exons.iter().any(|&(start, end)| start == 0 || end < start) {
        return Err(bad("an exon with no bases"));
    }
    exons.sort_unstable();
    let mut introns = Vec::new();
    let mut total = 0u64;
    let mut previous: Option<u64> = None;
    for &(start, end) in &exons {
        if let Some(last) = previous {
            if start <= last {
                return Err(bad("overlapping exons"));
            }
            let gap = start - last - 1;
            if gap >= MIN_INTRON {
                introns.push((total, gap));
            }
        }
        total = total
            .checked_add(end - start + 1)
            .ok_or_else(|| bad("too long"))?;
        previous = Some(end);
    }
    if total == 0 {
        return Err(bad("no exons"));
    }
    if reverse {
        introns.reverse();
        for (position, _) in &mut introns {
            *position = total - *position;
        }
    }
    let size = |n: u64| usize::try_from(n).map_err(|_| bad("too long"));
    let junctions = introns
        .into_iter()
        .map(|(position, gap)| {
            Ok(Junction {
                position: size(position)?,
                intron_len: Some(size(gap)?),
            })
        })
        .collect::<Result<_>>()?;
    Ok(Transcript {
        id: id.to_owned(),
        len: size(total)?,
        junctions,
    })
}

/// The junctions of a transcript record that annotates its own exons: they are
/// contiguous, and the introns unknown.
fn from_own_exons(id: &str, mut exons: Vec<(u64, u64)>) -> Result<Transcript> {
    exons.sort_unstable();
    let mut end = 0u64;
    let mut junctions = Vec::new();
    for &(start, last) in &exons {
        if Some(start) != end.checked_add(1) || last < start {
            return Err(invalid(format!("{id}: its exons are not contiguous")));
        }
        if end > 0 {
            junctions.push(Junction {
                position: usize::try_from(end).map_err(|_| missing(id))?,
                intron_len: None,
            });
        }
        end = last;
    }
    Ok(Transcript {
        id: id.to_owned(),
        len: usize::try_from(end).map_err(|_| missing(id))?,
        junctions,
    })
}

/// The transcripts looked for and what has been read of them.
struct Search<'a> {
    wanted: &'a [&'a str],
    /// Indices in `wanted` by accession without version.
    by_name: HashMap<&'a str, Vec<usize>>,
    found: HashMap<String, Transcript>,
    /// Exons kept so far.
    exons: usize,
}

impl<'a> Search<'a> {
    fn new(wanted: &'a [&'a str]) -> Self {
        let mut by_name: HashMap<&str, Vec<usize>> = HashMap::new();
        for (index, id) in wanted.iter().enumerate() {
            by_name.entry(versioned(id).0).or_default().push(index);
        }
        Self {
            wanted,
            by_name,
            found: HashMap::new(),
            exons: 0,
        }
    }

    /// The entries of `wanted` that `id` answers: where both have a version
    /// it must be the same.
    fn matching(&self, id: &str, version: Option<u32>) -> impl Iterator<Item = usize> + '_ {
        let (name, own) = versioned(id);
        let version = own.or(version);
        let list = self.by_name.get(name).map_or(&[][..], Vec::as_slice);
        list.iter().copied().filter(move |&i| {
            let asked = versioned(self.wanted[i]).1;
            asked.zip(version).is_none_or(|(a, b)| a == b)
        })
    }

    fn keep(&mut self, count: usize) -> Result<()> {
        self.exons = self.exons.saturating_add(count);
        if self.exons > MAX_EXONS {
            return Err(invalid("too many exons"));
        }
        Ok(())
    }

    /// Records a transcript for every entry it answers that has none yet.
    fn put(&mut self, id: &str, build: impl Fn() -> Result<Transcript>) -> Result<()> {
        let matches: Vec<usize> = self.matching(id, None).collect();
        for index in matches {
            let key = self.wanted[index];
            if !self.found.contains_key(key) {
                self.found.insert(key.to_owned(), build()?);
            }
        }
        Ok(())
    }
}

/// Lines of a text, one at a time, none longer than [`MAX_LINE`].
struct Lines<'a, R> {
    reader: R,
    line: Vec<u8>,
    cancel: Option<&'a AtomicBool>,
}

impl<R: BufRead> Lines<'_, R> {
    /// The next line without its end, or `None` at the end of the text.
    fn next(&mut self) -> Result<Option<&str>> {
        if self.cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
            return Err(PrimerError::Cancelled);
        }
        self.line.clear();
        let read = self
            .reader
            .by_ref()
            .take(MAX_LINE as u64 + 1)
            .read_until(b'\n', &mut self.line)
            .map_err(|source| PrimerError::Io {
                path: "<annotation>".into(),
                source,
            })?;
        if read == 0 {
            return Ok(None);
        }
        if self.line.len() > MAX_LINE {
            return Err(invalid("line too long"));
        }
        // Only descriptions hold other than ASCII.
        if std::str::from_utf8(&self.line).is_err() {
            for byte in &mut self.line {
                if !byte.is_ascii() {
                    *byte = b'?';
                }
            }
        }
        let text = std::str::from_utf8(&self.line).map_err(|_| invalid("not text"))?;
        Ok(Some(text.trim_end()))
    }
}

/// The exons of one GFF3 parent.
struct Group {
    parent: String,
    sequence: String,
    reverse: bool,
    id: String,
    exons: Vec<(u64, u64)>,
}

fn attribute<'a>(attributes: &'a str, name: &str) -> Option<&'a str> {
    attributes
        .split(';')
        .find_map(|a| a.trim_start().strip_prefix(name)?.strip_prefix('='))
}

/// One GFF3 line. `versions` holds the versions that transcript lines give for
/// identifiers without one (Ensembl); `groups` the parents taken, by entry of
/// `wanted`.
fn gff_line(
    search: &mut Search<'_>,
    versions: &mut HashMap<String, u32>,
    groups: &mut HashMap<usize, Group>,
    line: &str,
) -> Result<()> {
    if line.starts_with('#') || line.is_empty() {
        return Ok(());
    }
    let mut columns = line.split('\t');
    let fields: [Option<&str>; 9] = std::array::from_fn(|_| columns.next());
    let [
        Some(sequence),
        Some(_),
        Some(kind),
        Some(start),
        Some(end),
        Some(_),
        Some(strand),
        Some(_),
        Some(attributes),
    ] = fields
    else {
        return Err(invalid("a GFF3 line without 9 columns"));
    };
    if kind != "exon" {
        let (Some(id), Some(version)) = (
            attribute(attributes, "ID"),
            attribute(attributes, "version").and_then(|v| v.parse().ok()),
        ) else {
            return Ok(());
        };
        let name = id.strip_prefix("transcript:");
        if name.is_some_and(|name| search.by_name.contains_key(versioned(name).0)) {
            search.keep(1)?;
            versions.insert(id.to_owned(), version);
        }
        return Ok(());
    }
    let Some(parents) = attribute(attributes, "Parent") else {
        return Ok(());
    };
    let own = attribute(attributes, "transcript_id").filter(|_| !parents.contains(','));
    for parent in parents.split(',') {
        let id = own.unwrap_or_else(|| {
            let bare = parent.strip_prefix("rna-");
            bare.or_else(|| parent.strip_prefix("transcript:"))
                .unwrap_or(parent)
        });
        let version = versions.get(parent).copied();
        let matches: Vec<usize> = search.matching(id, version).collect();
        for index in matches {
            let (Ok(start), Ok(end)) = (start.parse(), end.parse()) else {
                return Err(invalid(format!("{id}: a position is not a number")));
            };
            let group = groups.entry(index).or_insert_with(|| Group {
                parent: parent.to_owned(),
                sequence: sequence.to_owned(),
                reverse: strand == "-",
                id: match (versioned(id).1, version) {
                    (None, Some(v)) => format!("{id}.{v}"),
                    _ => id.to_owned(),
                },
                exons: Vec::new(),
            });
            // The same transcript placed again, on another sequence: the first
            // one of the file counts.
            if group.parent == parent && group.sequence == sequence {
                search.keep(1)?;
                group.exons.push((start, end));
            }
        }
    }
    Ok(())
}

/// The intervals of a GenBank location such as `complement(join(1..5,9..12))`,
/// or `None` if it points into another record.
fn location(text: &str) -> Option<Vec<(u64, u64)>> {
    let mut intervals = Vec::new();
    for part in text.split(['(', ')', ',']) {
        let part = part.trim();
        if matches!(part, "" | "join" | "order" | "complement") || part.contains('^') {
            continue;
        }
        let (start, end) = part.split_once("..").unwrap_or((part, part));
        let number = |n: &str| n.trim_start_matches(['<', '>']).parse().ok();
        intervals.push((number(start)?, number(end)?));
    }
    Some(intervals)
}

fn is_transcript(key: &str) -> bool {
    matches!(
        key,
        "mRNA" | "ncRNA" | "misc_RNA" | "tRNA" | "rRNA" | "precursor_RNA"
    )
}

/// The feature being read in a GenBank or feature table record.
#[derive(Default)]
struct Feature {
    transcript: bool,
    location: String,
    intervals: Vec<(u64, u64)>,
    reverse: bool,
    id: Option<String>,
}

impl Feature {
    /// Records the transcript read, and forgets the feature.
    fn finish(&mut self, search: &mut Search<'_>) -> Result<()> {
        let feature = std::mem::take(self);
        let Some(id) = feature.id.filter(|_| feature.transcript) else {
            return Ok(());
        };
        if search.matching(&id, None).next().is_none() {
            return Ok(());
        }
        let (intervals, reverse) = if feature.location.is_empty() {
            (feature.intervals, feature.reverse)
        } else {
            let intervals = location(&feature.location)
                .ok_or_else(|| invalid(format!("{id}: its location cannot be read")))?;
            (intervals, feature.location.contains("complement("))
        };
        search.put(&id, || from_exons(&id, intervals.clone(), reverse))
    }
}

fn genbank<R: BufRead>(search: &mut Search<'_>, lines: &mut Lines<'_, R>) -> Result<()> {
    let mut feature = Feature::default();
    // The record's own accession and the exons it annotates.
    let mut version = String::new();
    let mut exons = Vec::new();
    let mut in_features = false;
    // Whether the location of the current feature may go on.
    let mut open = false;
    let mut exon = false;
    while let Some(line) = lines.next()? {
        let header = !line.starts_with(' ');
        if header {
            feature.finish(search)?;
            in_features = line.starts_with("FEATURES");
            open = false;
            if let Some(rest) = line.strip_prefix("VERSION") {
                accession(rest).clone_into(&mut version);
            } else if line.starts_with("//") {
                if !version.is_empty() && !exons.is_empty() {
                    search.put(&version, || from_own_exons(&version, exons.clone()))?;
                }
                version.clear();
                exons.clear();
            }
            continue;
        }
        if !in_features {
            continue;
        }
        let text = line.trim_start();
        let indent = line.len() - text.len();
        if indent == 5 {
            feature.finish(search)?;
            let (key, place) = text.split_once(' ').unwrap_or((text, ""));
            feature.transcript = is_transcript(key);
            exon = key == "exon";
            if exon {
                if let Some(found) = location(place) {
                    if exons.len().saturating_add(found.len()) > MAX_EXONS {
                        return Err(invalid("too many exons"));
                    }
                    exons.extend(found);
                }
            }
            if feature.transcript {
                place.trim().clone_into(&mut feature.location);
            }
            open = true;
        } else if let Some(qualifier) = text.strip_prefix('/') {
            open = false;
            if let Some(id) = qualifier.strip_prefix("transcript_id=") {
                feature.id = Some(accession(id.trim_matches('"')).to_owned());
            }
        } else if open && feature.transcript && !exon {
            if feature.location.len() > MAX_LINE {
                return Err(invalid("a location is too long"));
            }
            feature.location.push_str(text);
        }
    }
    // The last feature of a record cut short may be partial: it is not used.
    Ok(())
}

fn feature_table<R: BufRead>(search: &mut Search<'_>, lines: &mut Lines<'_, R>) -> Result<()> {
    let mut feature = Feature::default();
    while let Some(line) = lines.next()? {
        if line.starts_with(">Feature") {
            feature.finish(search)?;
            continue;
        }
        if line.starts_with('[') || line.is_empty() {
            continue;
        }
        let mut columns = line.split('\t');
        let (first, second) = (columns.next().unwrap_or_default(), columns.next());
        let key = columns.next().filter(|k| !k.is_empty());
        if first.is_empty() {
            // A qualifier: three tabs, its name, its value.
            if key.is_none() && columns.next() == Some("transcript_id") {
                feature.id = columns.next().map(|id| accession(id).to_owned());
            }
            continue;
        }
        let number = |n: &str| n.trim_start_matches(['<', '>']).parse::<u64>().ok();
        let (Some(a), Some(b)) = (number(first), second.and_then(number)) else {
            // A site between two bases, `12^13`, is no interval.
            if first.contains('^') {
                continue;
            }
            return Err(invalid("a feature table line without two positions"));
        };
        if let Some(key) = key {
            feature.finish(search)?;
            feature.transcript = is_transcript(key);
        }
        if feature.transcript {
            if feature.intervals.len() >= MAX_EXONS {
                return Err(invalid("too many exons"));
            }
            feature.reverse |= a > b;
            feature.intervals.push((a.min(b), a.max(b)));
        }
    }
    feature.finish(search)
}

/// Reads the transcripts `wanted` from an annotation: GFF3 (NCBI or Ensembl), a
/// GenBank flat file or an NCBI feature table, told apart by the first line.
/// The text is read once; the map, keyed by the strings of `wanted`, holds
/// those found. A transcript placed more than once is taken where it comes
/// first. Setting `cancel` stops with [`PrimerError::Cancelled`].
pub fn read_annotation(
    reader: impl BufRead,
    wanted: &[&str],
    cancel: Option<&AtomicBool>,
) -> Result<HashMap<String, Transcript>> {
    let mut search = Search::new(wanted);
    let mut lines = Lines {
        reader,
        line: Vec::new(),
        cancel,
    };
    let first = loop {
        match lines.next()? {
            Some("") => {}
            Some(line) => break line.trim_start_matches('\u{feff}').to_owned(),
            None => return Err(invalid("the file is empty")),
        }
    };
    if first.starts_with("LOCUS") {
        genbank(&mut search, &mut lines)?;
    } else if first.starts_with(">Feature") {
        feature_table(&mut search, &mut lines)?;
    } else if first.starts_with('#') || first.split('\t').count() == 9 {
        let mut versions = HashMap::new();
        let mut groups = HashMap::new();
        gff_line(&mut search, &mut versions, &mut groups, &first)?;
        while let Some(line) = lines.next()? {
            if line.starts_with("##FASTA") {
                break;
            }
            gff_line(&mut search, &mut versions, &mut groups, line)?;
        }
        for (index, group) in groups {
            let transcript = from_exons(&group.id, group.exons, group.reverse)?;
            search.found.insert(wanted[index].to_owned(), transcript);
        }
    } else {
        return Err(invalid(
            "not GFF3, a GenBank flat file or an NCBI feature table",
        ));
    }
    Ok(search.found)
}

/// [`read_annotation`] on a file, plain or gzip compressed.
pub fn open_annotation(
    path: &Path,
    wanted: &[&str],
    cancel: Option<&AtomicBool>,
) -> Result<HashMap<String, Transcript>> {
    let io = |source| PrimerError::Io {
        path: path.to_path_buf(),
        source,
    };
    let mut file = BufReader::new(File::open(path).map_err(io)?);
    let plain: Box<dyn Read> = if file.fill_buf().map_err(io)?.starts_with(&[0x1f, 0x8b]) {
        Box::new(flate2::bufread::MultiGzDecoder::new(file))
    } else {
        Box::new(file)
    };
    read_annotation(BufReader::with_capacity(1 << 16, plain), wanted, cancel).map_err(|e| match e {
        PrimerError::Io { source, .. } => io(source),
        other => other,
    })
}
