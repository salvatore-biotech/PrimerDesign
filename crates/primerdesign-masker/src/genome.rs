//! Bit-parallel search of primer binding sites and amplicons in a whole
//! genome, without an index (pair specificity as in Ye et al. 2012).

use std::fs::File;
use std::io::{BufRead, BufReader, Read, Write};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use primerdesign_core::{Base, PrimerError, Result};
use rayon::prelude::*;

use crate::specificity::Strand;

/// Bases at a primer's 3' end among which at most one may mismatch.
pub const THREE_PRIME: usize = 5;
/// Largest `max_mismatches`: beyond, almost every pair has some product.
const MAX_SEARCH_MISMATCHES: u8 = 5;
/// Shortest and longest primer searched.
const PRIMER_LEN: std::ops::RangeInclusive<usize> = 6..=64;
/// Largest genome, separators included.
const MAX_BASES: u64 = 1 << 36;
/// Words scanned side by side, so that the compiler vectorizes the loops.
const W: usize = 16;
/// First bytes of a packed genome file.
const MAGIC: [u8; 8] = *b"PDGENOM1";
/// Bytes converted at once when a packed file is read or written.
const CHUNK: usize = 1 << 20;
/// Blocks of `W` words in one parallel task (32 Ki words).
const TASK_BLOCKS: usize = (32 << 10) / W;

/// Where each part of a search by parts ends, in 64ths of the genome: most
/// of what rules a primer out shows early.
const PARTS: [usize; 11] = [1, 2, 4, 8, 16, 24, 32, 40, 48, 56, 64];

/// A reference held as three bit planes, all sequences one after another with
/// one invalid base between them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Genome {
    hi: Vec<u64>,
    lo: Vec<u64>,
    /// Set for anything but A, C, G and T, including all the padding.
    bad: Vec<u64>,
    /// First position of each sequence.
    contigs: Vec<usize>,
    len: usize,
}

/// A place where a primer binds.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Site {
    /// Leftmost position, counted over the whole genome.
    pub start: u64,
    /// Orientation.
    pub strand: Strand,
    /// Mismatching bases.
    pub mismatches: u8,
}

/// Which sites count as binding.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SiteSearch {
    /// Most mismatches over the whole primer, 0 to 5.
    pub max_mismatches: u8,
    /// A primer with more sites than this is reported as unspecific.
    pub max_sites: usize,
}

impl Default for SiteSearch {
    fn default() -> Self {
        Self {
            max_mismatches: 4,
            max_sites: 65_536,
        }
    }
}

impl SiteSearch {
    /// Checks the limits.
    pub fn validate(&self) -> Result<()> {
        if self.max_mismatches > MAX_SEARCH_MISMATCHES {
            return Err(invalid("max_mismatches", "must be within 0..=5"));
        }
        if self.max_sites == 0 {
            return Err(invalid("max_sites", "must be at least 1"));
        }
        Ok(())
    }
}

/// The sites of one primer, found over as much of the genome as was searched.
#[derive(Debug, Clone, Default)]
pub struct Progress {
    sites: Vec<Site>,
    /// Parts searched.
    parts: usize,
    /// More than `SiteSearch::max_sites` were found.
    overflowed: bool,
}

impl Progress {
    /// The sites found so far, in order of position; `None` if too many.
    #[must_use]
    pub fn sites(&self) -> Option<&[Site]> {
        (!self.overflowed).then_some(&self.sites)
    }

    /// Whether searching further would tell nothing more.
    #[must_use]
    pub fn is_complete(&self) -> bool {
        self.overflowed || self.parts == PARTS.len()
    }
}

/// A product that two binding sites could amplify.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Amplicon {
    /// First position, counted over the whole genome.
    pub start: u64,
    /// Position after the last one.
    pub end: u64,
    /// Mismatches of both sites together.
    pub mismatches: u8,
    /// Both sites match exactly.
    pub perfect: bool,
}

fn invalid(name: &'static str, reason: impl Into<String>) -> PrimerError {
    PrimerError::InvalidParameter {
        name,
        reason: reason.into(),
    }
}

fn check(cancel: Option<&AtomicBool>) -> Result<()> {
    if cancel.is_some_and(|c| c.load(Ordering::Relaxed)) {
        return Err(PrimerError::Cancelled);
    }
    Ok(())
}

fn check_search(primers: &[Vec<Base>], search: &SiteSearch) -> Result<()> {
    search.validate()?;
    for primer in primers {
        if primer.len() < *PRIMER_LEN.start() {
            return Err(PrimerError::SequenceTooShort {
                len: primer.len(),
                min: *PRIMER_LEN.start(),
            });
        }
        if primer.len() > *PRIMER_LEN.end() {
            return Err(PrimerError::SequenceTooLong {
                len: primer.len(),
                max: *PRIMER_LEN.end(),
            });
        }
        if let Some(position) = primer.iter().position(|&b| b == Base::N) {
            return Err(PrimerError::AmbiguousBase { position });
        }
    }
    Ok(())
}

/// Four independent multiply-rotate lanes over 64-bit words.
struct Digest([u64; 4]);

impl Digest {
    const MULTIPLIER: u64 = 0x9e37_79b9_7f4a_7c15;

    fn new() -> Self {
        Self([1, 2, 3, 4])
    }

    fn step(lane: u64, word: u64) -> u64 {
        (lane ^ word).wrapping_mul(Self::MULTIPLIER).rotate_left(29)
    }

    /// Adds a whole array: the values depend on where it ends.
    fn add(&mut self, words: &[u64]) {
        let mut quads = words.chunks_exact(4);
        for quad in &mut quads {
            for (lane, &word) in self.0.iter_mut().zip(quad) {
                *lane = Self::step(*lane, word);
            }
        }
        for (lane, &word) in self.0.iter_mut().zip(quads.remainder()) {
            *lane = Self::step(*lane, word);
        }
    }

    fn finish(self) -> u64 {
        self.0.into_iter().fold(0, Self::step)
    }

    fn of(len: usize, contigs: &[usize], runs: &[u64], hi: &[u64], lo: &[u64]) -> u64 {
        let starts: Vec<u64> = contigs.iter().map(|&c| c as u64).collect();
        let mut digest = Self::new();
        digest.add(&[len as u64, starts.len() as u64, runs.len() as u64 / 2]);
        digest.add(&starts);
        digest.add(runs);
        digest.add(hi);
        digest.add(lo);
        digest.finish()
    }
}

fn damaged(what: &str) -> PrimerError {
    invalid("reference", format!("damaged packed genome: {what}"))
}

/// Reads `count` little-endian words.
fn read_words(
    reader: &mut impl Read,
    count: usize,
    capacity: usize,
    cancel: Option<&AtomicBool>,
) -> Result<Vec<u64>> {
    let mut words = Vec::with_capacity(capacity);
    let mut buffer = vec![0; CHUNK.min(count * 8)];
    let mut left = count * 8;
    while left > 0 {
        check(cancel)?;
        let size = left.min(buffer.len());
        let bytes = &mut buffer[..size];
        reader.read_exact(bytes).map_err(|source| PrimerError::Io {
            path: "<reference>".into(),
            source,
        })?;
        words.extend(
            bytes
                .chunks_exact(8)
                .map(|b| u64::from_le_bytes(b.try_into().unwrap_or_default())),
        );
        left -= size;
    }
    Ok(words)
}

fn write_words(writer: &mut impl Write, words: &[u64]) -> std::io::Result<()> {
    let mut buffer = Vec::with_capacity(CHUNK.min(words.len() * 8));
    for chunk in words.chunks(CHUNK / 8) {
        buffer.clear();
        buffer.extend(chunk.iter().flat_map(|w| w.to_le_bytes()));
        writer.write_all(&buffer)?;
    }
    Ok(())
}

/// Reads a packed genome of `size` bytes. Every count is checked against the
/// size before anything is allocated.
fn read_packed(reader: &mut impl Read, size: u64, cancel: Option<&AtomicBool>) -> Result<Genome> {
    let header = read_words(reader, 3, 3, cancel)?;
    let [magic, len, contigs] = header[..] else {
        return Err(damaged("header"));
    };
    if magic != u64::from_le_bytes(MAGIC) || len == 0 || len > MAX_BASES {
        return Err(damaged("header"));
    }
    let planes = len.div_ceil(64);
    // Header, run count and checksum, then the arrays.
    let fixed = 40 + 16 * planes;
    let room = size.checked_sub(fixed).ok_or_else(|| damaged("size"))?;
    if contigs == 0 || contigs > room / 8 {
        return Err(damaged("sequence count"));
    }
    let len = len as usize;
    let planes = planes as usize;
    let starts = read_words(reader, contigs as usize, contigs as usize, cancel)?;
    if starts[0] != 0
        || starts.windows(2).any(|w| w[0] >= w[1])
        || starts.last().is_some_and(|&s| s >= len as u64)
    {
        return Err(damaged("sequence starts"));
    }
    let count = read_words(reader, 1, 1, cancel)?[0];
    if count.checked_mul(16) != Some(room - 8 * contigs) {
        return Err(damaged("size"));
    }
    let runs = read_words(reader, 2 * count as usize, 2 * count as usize, cancel)?;
    let padded = planes.div_ceil(W) * W + 1;
    let mut hi = read_words(reader, planes, padded, cancel)?;
    let mut lo = read_words(reader, planes, padded, cancel)?;
    let stored = read_words(reader, 1, 1, cancel)?[0];
    let starts: Vec<usize> = starts.into_iter().map(|s| s as usize).collect();
    if Digest::of(len, &starts, &runs, &hi, &lo) != stored {
        return Err(damaged("checksum mismatch"));
    }
    hi.resize(padded, 0);
    lo.resize(padded, 0);
    let mut bad = vec![0; padded];
    let mut free = 0;
    for run in runs.chunks_exact(2) {
        let (start, length) = (run[0], run[1]);
        let end = start.checked_add(length).filter(|&e| e <= len as u64);
        let Some(end) = end.filter(|_| length > 0 && start >= free) else {
            return Err(damaged("invalid bases"));
        };
        set_bits(&mut bad, start as usize, end as usize);
        // Runs that touch would be one.
        free = end + 1;
    }
    set_bits(&mut bad, len, padded * 64);
    Ok(Genome {
        hi,
        lo,
        bad,
        contigs: starts,
        len,
    })
}

/// Sets the bits `from..to`.
fn set_bits(words: &mut [u64], from: usize, to: usize) {
    let mut at = from;
    while at < to {
        let bit = at % 64;
        let take = (64 - bit).min(to - at);
        words[at / 64] |= (!0 >> (64 - take)) << bit;
        at += take;
    }
}

// Byte classes: 0..=3 are A C G T, then the values below.
const BAD: u8 = 4;
const BLANK: u8 = 8;
const NEWLINE: u8 = 9;
const OTHER: u8 = 10;

const CLASS: [u8; 256] = {
    let mut table = [OTHER; 256];
    let ambiguous = b"NRYSWKMBDHVU";
    let mut i = 0;
    while i < ambiguous.len() {
        table[ambiguous[i] as usize] = BAD;
        table[ambiguous[i].to_ascii_lowercase() as usize] = BAD;
        i += 1;
    }
    let bases = b"ACGT";
    let mut i = 0;
    while i < 4 {
        table[bases[i] as usize] = i as u8;
        table[bases[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    table[b' ' as usize] = BLANK;
    table[b'\t' as usize] = BLANK;
    table[b'\r' as usize] = BLANK;
    table[b'\n' as usize] = NEWLINE;
    table
};

/// Streaming FASTA parser that fills the planes word by word.
struct Builder {
    genome: Genome,
    /// The word being filled and its number of bases.
    word: [u64; 3],
    filled: u32,
    line_start: bool,
    in_header: bool,
    any_header: bool,
    /// A header was read and its sequence has not started.
    new_record: bool,
}

impl Builder {
    fn new() -> Self {
        Self {
            genome: Genome {
                hi: Vec::new(),
                lo: Vec::new(),
                bad: Vec::new(),
                contigs: Vec::new(),
                len: 0,
            },
            word: [0; 3],
            filled: 0,
            line_start: true,
            in_header: false,
            any_header: false,
            // So that a base before any header is refused.
            new_record: true,
        }
    }

    #[inline]
    fn push(&mut self, class: u8) {
        let class = u64::from(class);
        self.word[0] |= ((class >> 1) & 1) << self.filled;
        self.word[1] |= (class & 1) << self.filled;
        self.word[2] |= (class >> 2) << self.filled;
        self.filled += 1;
        if self.filled == 64 {
            self.genome.hi.push(self.word[0]);
            self.genome.lo.push(self.word[1]);
            self.genome.bad.push(self.word[2]);
            self.word = [0; 3];
            self.filled = 0;
        }
    }

    /// Takes the bases that start `data`, up to the end of the word being
    /// filled, in registers; returns how many.
    #[inline]
    fn run(&mut self, data: &[u8]) -> usize {
        let space = (63 - self.filled) as usize;
        let [mut hi, mut lo, mut bad] = self.word;
        let mut at = self.filled;
        // The last bit is left to `push`, which stores the word.
        for &byte in &data[..data.len().min(space)] {
            let class = u64::from(CLASS[usize::from(byte)]);
            if class > u64::from(BAD) {
                break;
            }
            hi |= ((class >> 1) & 1) << at;
            lo |= (class & 1) << at;
            bad |= (class >> 2) << at;
            at += 1;
        }
        self.word = [hi, lo, bad];
        let taken = at - self.filled;
        self.filled = at;
        taken as usize
    }

    fn position(&self) -> usize {
        self.genome.bad.len() * 64 + self.filled as usize
    }

    fn feed(&mut self, data: &[u8]) -> Result<()> {
        let mut rest = data;
        while let Some((&byte, tail)) = rest.split_first() {
            if self.in_header {
                match rest.iter().position(|&b| b == b'\n') {
                    Some(at) => {
                        self.in_header = false;
                        self.line_start = true;
                        rest = &rest[at + 1..];
                    }
                    None => rest = &[],
                }
                continue;
            }
            rest = tail;
            let class = CLASS[usize::from(byte)];
            if class <= BAD {
                if self.new_record {
                    self.start_record()?;
                }
                self.line_start = false;
                self.push(class);
                rest = &rest[self.run(rest)..];
            } else if class == NEWLINE {
                self.line_start = true;
            } else if class == BLANK {
                self.line_start = false;
            } else if byte == b'>' && self.line_start {
                self.in_header = true;
                self.any_header = true;
                self.new_record = true;
            } else if !self.any_header {
                return Err(invalid("reference", "text before the first '>' header"));
            } else {
                return Err(invalid(
                    "reference",
                    format!("byte 0x{byte:02x} is not a DNA code"),
                ));
            }
        }
        Ok(())
    }

    fn start_record(&mut self) -> Result<()> {
        if !self.any_header {
            return Err(invalid("reference", "text before the first '>' header"));
        }
        if !self.genome.contigs.is_empty() {
            self.push(BAD);
        }
        self.genome.contigs.push(self.position());
        self.new_record = false;
        Ok(())
    }

    fn finish(mut self) -> Result<Genome> {
        if self.genome.contigs.is_empty() {
            return Err(invalid("reference", "no sequence"));
        }
        let len = self.position();
        if len as u64 > MAX_BASES {
            return Err(invalid("reference", "more than 2^36 bases"));
        }
        // Whole blocks, plus the word the last one reads past its end.
        let words = len.div_ceil(64).div_ceil(W) * W + 1;
        while self.genome.bad.len() * 64 + (self.filled as usize) < words * 64 {
            self.push(BAD);
        }
        let mut genome = self.genome;
        genome.len = len;
        genome.hi.shrink_to_fit();
        genome.lo.shrink_to_fit();
        genome.bad.shrink_to_fit();
        Ok(genome)
    }
}

/// A primer as the genome's planes show one of its sites, leftmost base in the
/// lowest bit: a minus site in the low bits of its words, a plus site in the
/// high ones, so that the 3' end stays put whatever the length.
struct Query {
    /// Index of the primer.
    primer: usize,
    len: usize,
    hi: u64,
    lo: u64,
    /// The bits in use.
    mask: u64,
}

/// Primers with the same bases at the 3' end on one strand, which share the
/// search for it.
struct Seed {
    strand: Strand,
    /// The 3' end as the genome shows it, from left to right.
    codes: [usize; THREE_PRIME],
    queries: Vec<Query>,
}

fn seeds(primers: &[&[Base]]) -> Vec<Seed> {
    let mut seeds: Vec<Seed> = Vec::new();
    for (primer, bases) in primers.iter().enumerate() {
        let len = bases.len();
        for strand in [Strand::Plus, Strand::Minus] {
            let shown: Vec<usize> = match strand {
                Strand::Plus => bases.iter().map(|&b| b as usize).collect(),
                Strand::Minus => (bases.iter().rev().map(|b| b.complement() as usize)).collect(),
            };
            let (shift, end, mask) = match strand {
                Strand::Plus => (64 - len, len - THREE_PRIME, !0 << (64 - len)),
                Strand::Minus => (0, 0, !0 >> (64 - len)),
            };
            let plane = |bit: usize| {
                let codes = shown.iter().enumerate();
                codes.fold(0, |plane, (at, &code)| {
                    plane | (((code as u64 >> bit) & 1) << (at + shift))
                })
            };
            let query = Query {
                primer,
                len,
                hi: plane(1),
                lo: plane(0),
                mask,
            };
            let mut codes = [0; THREE_PRIME];
            codes.copy_from_slice(&shown[end..end + THREE_PRIME]);
            let known = seeds
                .iter_mut()
                .find(|s| s.strand == strand && s.codes == codes);
            match known {
                Some(seed) => seed.queries.push(query),
                None => seeds.push(Seed {
                    strand,
                    codes,
                    queries: vec![query],
                }),
            }
        }
    }
    seeds
}

/// Set bits that `positions` lists without a branch.
const AT_ONCE: usize = 4;

/// Lists the set bits of a block in `out`; returns how many. Most words have
/// one or none, at random: a loop over each would be mispredicted every time.
#[inline(always)]
fn positions(block: &[u64; W], out: &mut [u16; W * 64 + AT_ONCE]) -> usize {
    let mut count = 0;
    for (word, &bits) in block.iter().enumerate() {
        let mut left = bits;
        let total = bits.count_ones() as usize;
        for group in (0..total.max(1)).step_by(AT_ONCE) {
            for slot in 0..AT_ONCE {
                out[count + group + slot] = (word * 64) as u16 + left.trailing_zeros() as u16;
                left &= left.wrapping_sub(1);
            }
        }
        count += total;
    }
    count
}

/// [`Genome::scan`] with the best instructions this processor has.
#[allow(unsafe_code)]
fn scan_fastest(
    genome: &Genome,
    seeds: &[Seed],
    range: std::ops::Range<usize>,
    allowed: u32,
    report: &mut impl FnMut(usize, Site),
) {
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2")
        && is_x86_feature_detected!("bmi1")
        && is_x86_feature_detected!("bmi2")
        && is_x86_feature_detected!("lzcnt")
        && is_x86_feature_detected!("popcnt")
    {
        // SAFETY: the processor has every feature that the function enables.
        return unsafe { genome.scan_avx2(seeds, range, allowed, report) };
    }
    genome.scan(seeds, range, allowed, report);
}

/// The indices in `Table::pairs` of a 3' end.
#[inline(always)]
fn pair_codes(codes: &[usize; THREE_PRIME]) -> [usize; 2] {
    [0, 2].map(|at| ((codes[at] & 3) << 2) | (codes[at + 1] & 3))
}

/// Where a block has at least one mismatch, and at least two.
type Wrong = [[u64; W]; 2];

/// What the seeds share in one block: the comparisons with every pair of bases
/// at offsets 0 and 1 and at offsets 2 and 3, and with every base at offset 4.
struct Table {
    pairs: [[Wrong; 16]; 2],
    last: [[u64; W]; 4],
}

impl Table {
    const EMPTY: Self = Self {
        pairs: [[[[0; W]; 2]; 16]; 2],
        last: [[0; W]; 4],
    };

    /// Fills the table from the planes of a block, but for the pairs of bases
    /// whose bit in `used` is not set.
    #[inline(always)]
    #[allow(clippy::needless_range_loop)] // fixed indices vectorize
    fn fill(&mut self, hi: &[u64; W + 1], lo: &[u64; W + 1], bad: &[u64; W + 1], used: [u16; 2]) {
        let mut single = [[[0u64; W]; 4]; THREE_PRIME];
        for (offset, x) in single.iter_mut().enumerate() {
            let (down, up) = (offset & 63, 63 - (offset & 63));
            let shifted = |p: &[u64; W + 1], i: usize| (p[i] >> down) | ((p[i + 1] << 1) << up);
            for i in 0..W {
                let (h, l, b) = (shifted(hi, i), shifted(lo, i), shifted(bad, i));
                x[0][i] = h | l | b;
                x[1][i] = h | !l | b;
                x[2][i] = !h | l | b;
                x[3][i] = !h | !l | b;
            }
        }
        for (half, pairs) in self.pairs.iter_mut().enumerate() {
            for (code, [one, two]) in pairs.iter_mut().enumerate() {
                if (used[half] >> code) & 1 == 0 {
                    continue;
                }
                let (a, b) = (
                    &single[2 * half][code >> 2],
                    &single[2 * half + 1][code & 3],
                );
                for i in 0..W {
                    one[i] = a[i] | b[i];
                    two[i] = a[i] & b[i];
                }
            }
        }
        self.last = single[4];
    }

    /// The places of the block with at most one mismatch to `codes`.
    #[inline(always)]
    #[allow(clippy::needless_range_loop)] // fixed indices vectorize
    fn places(&self, codes: &[usize; THREE_PRIME]) -> [u64; W] {
        let [first, second] = pair_codes(codes);
        let [a, b] = &self.pairs[0][first];
        let [c, d] = &self.pairs[1][second];
        let e = &self.last[codes[4] & 3];
        let mut places = [0; W];
        for i in 0..W {
            places[i] = !(b[i] | d[i] | (a[i] & c[i]) | ((a[i] | c[i]) & e[i]));
        }
        places
    }
}

/// The 64 bits of `plane` from position `start`, which may lie up to 64 before
/// the first one (as a wrapped number): what is outside reads as zero.
#[inline(always)]
fn bits(plane: &[u64], start: usize) -> u64 {
    let (word, down) = ((start as isize >> 6) as usize, start % 64);
    let get = |index: usize| plane.get(index).copied().unwrap_or(0);
    (get(word) >> down) | ((get(word.wrapping_add(1)) << 1) << (63 - down))
}

impl Genome {
    /// Reads FASTA, ignoring case. IUPAC ambiguity codes, `N` and `U` never
    /// match. Setting `cancel` stops with [`PrimerError::Cancelled`].
    pub fn read(mut reader: impl BufRead, cancel: Option<&AtomicBool>) -> Result<Self> {
        let mut builder = Builder::new();
        loop {
            check(cancel)?;
            let chunk = match reader.fill_buf() {
                Ok(chunk) => chunk,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(source) => {
                    return Err(PrimerError::Io {
                        path: "<reference>".into(),
                        source,
                    });
                }
            };
            if chunk.is_empty() {
                break;
            }
            let used = chunk.len().min(1 << 20);
            builder.feed(&chunk[..used])?;
            reader.consume(used);
            if builder.position() as u64 > MAX_BASES {
                return Err(invalid("reference", "more than 2^36 bases"));
            }
        }
        builder.finish()
    }

    /// Reads a file: FASTA, plain or gzip compressed, or one written by
    /// [`Genome::write_packed`].
    pub fn open(path: &Path, cancel: Option<&AtomicBool>) -> Result<Self> {
        let io = |source| PrimerError::Io {
            path: path.to_path_buf(),
            source,
        };
        let file = File::open(path).map_err(io)?;
        let size = file.metadata().map_err(io)?.len();
        let mut file = BufReader::with_capacity(CHUNK, file);
        let start = file.fill_buf().map_err(io)?;
        let read = if start.starts_with(&MAGIC) {
            read_packed(&mut file, size, cancel)
        } else if start.starts_with(&[0x1f, 0x8b]) {
            let decoder = flate2::bufread::MultiGzDecoder::new(file);
            Self::read(BufReader::with_capacity(CHUNK, decoder), cancel)
        } else {
            Self::read(file, cancel)
        };
        read.map_err(|e| match e {
            PrimerError::Io { source, .. } => io(source),
            other => other,
        })
    }

    /// Maximal runs of invalid bases, as (start, length) one after the other.
    fn runs(&self) -> Vec<u64> {
        let mut runs: Vec<u64> = Vec::new();
        let mut end = u64::MAX;
        for (index, &word) in self.bad.iter().take(self.len.div_ceil(64)).enumerate() {
            let base = index as u64 * 64;
            let valid = self.len as u64 - base;
            let mut left = if valid < 64 {
                word & !(!0 << valid)
            } else {
                word
            };
            while left != 0 {
                let first = left.trailing_zeros();
                let length = (!(left >> first)).trailing_zeros();
                let start = base + u64::from(first);
                let length = u64::from(length);
                match runs.last_mut() {
                    Some(last) if start == end => *last += length,
                    _ => runs.extend([start, length]),
                }
                end = start + length;
                left = if u64::from(first) + length >= 64 {
                    0
                } else {
                    left & (!0 << (u64::from(first) + length))
                };
            }
        }
        runs
    }

    /// A 64-bit fingerprint of the sequences, the same on every system.
    #[must_use]
    pub fn checksum(&self) -> u64 {
        let planes = self.len.div_ceil(64);
        let (hi, lo) = (&self.hi[..planes], &self.lo[..planes]);
        Digest::of(self.len, &self.contigs, &self.runs(), hi, lo)
    }

    /// Writes the compact form, about a quarter of a byte per base, which
    /// [`Genome::open`] reads back without parsing.
    pub fn write_packed(&self, mut writer: impl Write) -> std::io::Result<()> {
        let planes = self.len.div_ceil(64);
        let (hi, lo) = (&self.hi[..planes], &self.lo[..planes]);
        let runs = self.runs();
        let starts: Vec<u64> = self.contigs.iter().map(|&c| c as u64).collect();
        writer.write_all(&MAGIC)?;
        write_words(&mut writer, &[self.len as u64, starts.len() as u64])?;
        write_words(&mut writer, &starts)?;
        write_words(&mut writer, &[runs.len() as u64 / 2])?;
        write_words(&mut writer, &runs)?;
        write_words(&mut writer, hi)?;
        write_words(&mut writer, lo)?;
        let checksum = Digest::of(self.len, &self.contigs, &runs, hi, lo);
        write_words(&mut writer, &[checksum])?;
        writer.flush()
    }

    /// Index of the sequence that holds `position`.
    fn contig(&self, position: usize) -> usize {
        self.contigs
            .partition_point(|&start| start <= position)
            .saturating_sub(1)
    }

    /// Whether `len` bases from `start` lie within one sequence.
    fn inside(&self, start: usize, len: usize) -> bool {
        let next = self.contig(start) + 1;
        let end = self.contigs.get(next).map_or(self.len, |&s| s - 1);
        start + len <= end
    }

    /// Reports the sites of `seeds` whose 3' end begins in the blocks `range`.
    #[inline(always)]
    fn scan(
        &self,
        seeds: &[Seed],
        range: std::ops::Range<usize>,
        allowed: u32,
        report: &mut impl FnMut(usize, Site),
    ) {
        let mut used = [0u16; 2];
        for seed in seeds {
            for (used, code) in used.iter_mut().zip(pair_codes(&seed.codes)) {
                *used |= 1 << code;
            }
        }
        let mut table = Table::EMPTY;
        let mut places = [0; W * 64 + AT_ONCE];
        for block in range {
            let first = block * W;
            let window = |plane: &[u64]| {
                plane
                    .get(first..first + W + 1)
                    .and_then(|s| <[u64; W + 1]>::try_from(s).ok())
            };
            let (Some(hi), Some(lo), Some(bad)) =
                (window(&self.hi), window(&self.lo), window(&self.bad))
            else {
                break;
            };
            // No place in a block that is invalid as far as it reads.
            if bad.iter().all(|&w| w == !0) {
                continue;
            }
            table.fill(&hi, &lo, &bad, used);
            for seed in seeds {
                let count = positions(&table.places(&seed.codes), &mut places);
                for &at in &places[..count] {
                    let place = first * 64 + usize::from(at);
                    let from = match seed.strand {
                        Strand::Plus => place.wrapping_add(THREE_PRIME).wrapping_sub(64),
                        Strand::Minus => place,
                    };
                    let (hi, lo) = (bits(&self.hi, from), bits(&self.lo, from));
                    for query in &seed.queries {
                        let wrong = ((hi ^ query.hi) | (lo ^ query.lo)) & query.mask;
                        if wrong.count_ones() <= allowed {
                            self.confirm(seed.strand, query, place, allowed, report);
                        }
                    }
                }
            }
        }
    }

    /// [`Genome::scan`] for processors with 256-bit vectors.
    ///
    /// # Safety
    ///
    /// The processor must have all the features listed.
    #[cfg(target_arch = "x86_64")]
    #[allow(unsafe_code)]
    #[target_feature(enable = "avx2,bmi1,bmi2,lzcnt,popcnt")]
    unsafe fn scan_avx2(
        &self,
        seeds: &[Seed],
        range: std::ops::Range<usize>,
        allowed: u32,
        report: &mut impl FnMut(usize, Site),
    ) {
        self.scan(seeds, range, allowed, report);
    }

    /// Reports `query` at the 3' end `place` if it really is a site: invalid
    /// bases and the ends of sequences count too.
    #[cold]
    fn confirm(
        &self,
        strand: Strand,
        query: &Query,
        place: usize,
        allowed: u32,
        report: &mut impl FnMut(usize, Site),
    ) {
        let start = match strand {
            Strand::Plus => (place + THREE_PRIME).checked_sub(query.len),
            Strand::Minus => Some(place),
        };
        let Some(start) = start.filter(|&s| self.inside(s, query.len)) else {
            return;
        };
        // To the low bits, where the window read from `start` has its first.
        let down = query.mask.trailing_zeros();
        let wrong = (bits(&self.hi, start) ^ (query.hi >> down))
            | (bits(&self.lo, start) ^ (query.lo >> down))
            | bits(&self.bad, start);
        let mismatches = (wrong & (query.mask >> down)).count_ones();
        if mismatches <= allowed {
            let site = Site {
                start: start as u64,
                strand,
                mismatches: mismatches as u8,
            };
            report(query.primer, site);
        }
    }

    /// The stretches around `places`, each widened by `margin` on both sides
    /// within its sequence and merged where they overlap, as a small genome of
    /// their own: what amplifies there amplifies here. `None` without places.
    #[must_use]
    pub fn around(&self, places: &[Amplicon], margin: usize) -> Option<Self> {
        let mut spans: Vec<(usize, usize)> = places
            .iter()
            .map(|place| {
                let index = self.contig(place.start as usize);
                let end = self.contigs.get(index + 1).map_or(self.len, |&s| s - 1);
                (
                    (place.start as usize)
                        .saturating_sub(margin)
                        .max(self.contigs[index]),
                    (place.end as usize).saturating_add(margin).min(end),
                )
            })
            .collect();
        spans.sort_unstable();
        spans.dedup_by(|next, last| {
            let joined = next.0 <= last.1;
            if joined {
                last.1 = last.1.max(next.1);
            }
            joined
        });
        let mut builder = Builder::new();
        builder.any_header = true;
        for (from, to) in spans {
            builder.new_record = true;
            builder.start_record().ok()?;
            for at in from..to {
                let bit = |plane: &[u64]| ((plane[at / 64] >> (at % 64)) & 1) as u8;
                // An invalid base has its own class.
                let class = (bit(&self.hi) << 1) | bit(&self.lo);
                builder.push(if bit(&self.bad) == 1 { BAD } else { class });
            }
        }
        builder.finish().ok()
    }

    /// For each primer, every site on both strands with at most one mismatch
    /// among its last [`THREE_PRIME`] bases and at most
    /// `search.max_mismatches` in all, in order of position; `None` if there
    /// are more than `search.max_sites`.
    pub fn sites(
        &self,
        primers: &[Vec<Base>],
        search: &SiteSearch,
        cancel: Option<&AtomicBool>,
    ) -> Result<Vec<Option<Vec<Site>>>> {
        check_search(primers, search)?;
        let mut progress = vec![Progress::default(); primers.len()];
        let all: Vec<usize> = (0..primers.len()).collect();
        self.search_blocks(
            primers,
            &all,
            &mut progress,
            0..self.blocks(),
            search,
            cancel,
        )?;
        Ok(progress
            .into_iter()
            .map(|p| (!p.overflowed).then_some(p.sites))
            .collect())
    }

    /// [`Genome::sites`] one part of the genome after another, for the primers
    /// that `wanted` still asks for, as judged from what was found so far.
    /// `progress`, one for each primer, may come from an earlier call with the
    /// same `search`: each primer goes on from where it stopped.
    pub fn sites_while(
        &self,
        primers: &[Vec<Base>],
        progress: &mut [Progress],
        search: &SiteSearch,
        cancel: Option<&AtomicBool>,
        mut wanted: impl FnMut(&[Progress]) -> Vec<bool>,
    ) -> Result<()> {
        check_search(primers, search)?;
        if progress.len() != primers.len() {
            return Err(invalid("progress", "one is needed for each primer"));
        }
        loop {
            let wanted = wanted(progress);
            let open = |i: &usize| wanted.get(*i) == Some(&true) && !progress[*i].is_complete();
            let behind = (0..primers.len()).filter(open).map(|i| progress[i].parts);
            let Some(part) = behind.min() else {
                return Ok(());
            };
            // Those further on wait until the others catch up.
            let group: Vec<usize> = (0..primers.len())
                .filter(|i| open(i) && progress[*i].parts == part)
                .collect();
            let end = |parts: usize| match parts {
                0 => 0,
                _ => self.blocks() * PARTS[parts - 1] / 64,
            };
            let range = end(part)..end(part + 1);
            self.search_blocks(primers, &group, progress, range, search, cancel)?;
            for &i in &group {
                progress[i].parts += 1;
            }
        }
    }

    /// Number of blocks of `W` words.
    fn blocks(&self) -> usize {
        self.len.div_ceil(64).div_ceil(W)
    }

    /// Adds to `progress` the sites in the blocks `range` of the primers
    /// listed in `group`.
    fn search_blocks(
        &self,
        primers: &[Vec<Base>],
        group: &[usize],
        progress: &mut [Progress],
        range: std::ops::Range<usize>,
        search: &SiteSearch,
        cancel: Option<&AtomicBool>,
    ) -> Result<()> {
        let chosen: Vec<&[Base]> = group.iter().map(|&i| primers[i].as_slice()).collect();
        let seeds = seeds(&chosen);
        let found: Vec<AtomicUsize> = group
            .iter()
            .map(|&i| AtomicUsize::new(progress[i].sites.len()))
            .collect();
        let allowed = u32::from(search.max_mismatches);
        let parts: Vec<Vec<(usize, Site)>> = (0..range.len().div_ceil(TASK_BLOCKS))
            .into_par_iter()
            .map(|task| {
                check(cancel)?;
                let mut out = Vec::new();
                let from = range.start + task * TASK_BLOCKS;
                let blocks = from..range.end.min(from + TASK_BLOCKS);
                scan_fastest(self, &seeds, blocks, allowed, &mut |primer, site| {
                    // One more than allowed tells that there are too many.
                    if found[primer].fetch_add(1, Ordering::Relaxed) <= search.max_sites {
                        out.push((primer, site));
                    }
                });
                Ok(out)
            })
            .collect::<Result<_>>()?;
        for (index, site) in parts.into_iter().flatten() {
            progress[group[index]].sites.push(site);
        }
        for &i in group {
            let one = &mut progress[i];
            one.overflowed = one.sites.len() > search.max_sites;
            one.sites.sort_unstable_by_key(|s| (s.start, s.strand));
        }
        Ok(())
    }

    /// Up to `limit` products of at most `max_size` bases from a plus site and
    /// a minus site downstream of it in the same sequence, each of either
    /// primer. `a` and `b` are sites in order of position, as [`Genome::sites`]
    /// returns them, of primers of `a_len` and `b_len` bases.
    #[must_use]
    pub fn amplicons(
        &self,
        a_len: usize,
        a: &[Site],
        b_len: usize,
        b: &[Site],
        max_size: usize,
        limit: usize,
    ) -> Vec<Amplicon> {
        let mut out = Vec::new();
        let both = [(a_len, a), (b_len, b)];
        // The same primer twice is counted once.
        let distinct = if a_len == b_len && a == b { 1 } else { 2 };
        for &(plus_len, plus) in &both[..distinct] {
            for &(minus_len, minus) in &both[..distinct] {
                let mut first = 0;
                for p in plus.iter().filter(|s| s.strand == Strand::Plus) {
                    let after = p.start + plus_len as u64;
                    while minus.get(first).is_some_and(|m| m.start < after) {
                        first += 1;
                    }
                    let contig = self.contig(p.start as usize);
                    for m in &minus[first..] {
                        let end = m.start + minus_len as u64;
                        if end - p.start > max_size as u64
                            || self.contig(m.start as usize) != contig
                        {
                            break;
                        }
                        if m.strand != Strand::Minus {
                            continue;
                        }
                        if out.len() == limit {
                            return out;
                        }
                        out.push(Amplicon {
                            start: p.start,
                            end,
                            mismatches: p.mismatches.saturating_add(m.mismatches),
                            perfect: p.mismatches == 0 && m.mismatches == 0,
                        });
                    }
                }
            }
        }
        out
    }
}
