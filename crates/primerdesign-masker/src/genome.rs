//! Bit-parallel search of primer binding sites and amplicons in a whole
//! genome, without an index (pair specificity as in Ye et al. 2012).

use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

use primerdesign_core::{Base, PrimerError, Result};
use rayon::prelude::*;

use crate::specificity::Strand;

/// Bases at a primer's 3' end among which at most one may mismatch.
pub const THREE_PRIME: usize = 5;
/// Largest `max_mismatches`: what the 3-bit counter of the kernel can hold
/// with room to spare.
const MAX_SEARCH_MISMATCHES: u8 = 5;
/// Shortest and longest primer searched.
const PRIMER_LEN: std::ops::RangeInclusive<usize> = 6..=64;
/// Largest genome, separators included.
const MAX_BASES: u64 = 1 << 36;
/// Words scanned side by side, so that the compiler vectorizes the loops.
const W: usize = 16;
/// Blocks of `W` words in one parallel task (32 Ki words).
const TASK_BLOCKS: usize = (32 << 10) / W;

/// A reference held as three bit planes, all sequences one after another with
/// one invalid base between them.
#[derive(Debug, Clone)]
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
            max_mismatches: 3,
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

/// One base of a primer as the kernel compares it.
#[derive(Clone, Copy)]
struct Step {
    /// Offset from the start of the window.
    offset: usize,
    /// Code the window must have there.
    code: usize,
}

/// The primer on one strand, from its 3' end outward.
fn steps(primer: &[Base], strand: Strand) -> Vec<Step> {
    let len = primer.len();
    let step = |offset: usize, base: Base| Step {
        offset,
        code: base as usize,
    };
    (0..len)
        .map(|from_end| {
            let base = primer[len - 1 - from_end];
            match strand {
                Strand::Plus => step(len - 1 - from_end, base),
                Strand::Minus => step(from_end, base.complement()),
            }
        })
        .collect()
}

/// Mismatch words of one block by window offset and expected code, shared by
/// all primers.
type Table = [[[u64; W]; 4]; *PRIMER_LEN.end()];

/// Fills the first `offsets` entries of `table` from the planes of a block.
#[inline]
#[allow(clippy::needless_range_loop)] // fixed indices vectorize
fn fill(
    table: &mut Table,
    hi: &[u64; W + 1],
    lo: &[u64; W + 1],
    bad: &[u64; W + 1],
    offsets: usize,
) {
    for (offset, x) in table.iter_mut().take(offsets).enumerate() {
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
}

/// Windows of one block: a bit is a window start.
struct Block {
    dead: [u64; W],
    /// Bit `n` of the counter of each window.
    count: [[u64; W]; 3],
}

/// Compares the windows starting in the block of `table`, or `None` once all
/// are lost. The counters start at `bias`, 7 minus the mismatches allowed, so
/// that a carry out means too many.
#[inline]
#[allow(clippy::needless_range_loop)] // fixed indices vectorize
fn scan(table: &Table, steps: &[Step], bias: u8) -> Option<Block> {
    let bit = |n: u8| 0u64.wrapping_sub(u64::from((bias >> n) & 1));
    let mut c = [[bit(0); W], [bit(1); W], [bit(2); W]];
    let mut dead = [0u64; W];
    let mut one = [0u64; W];
    for (n, step) in steps.iter().enumerate() {
        let x = &table[step.offset & 63][step.code & 3];
        for i in 0..W {
            let carry = c[0][i] & x[i];
            c[0][i] ^= x[i];
            let second = c[1][i] & carry;
            c[1][i] ^= carry;
            dead[i] |= c[2][i] & second;
            c[2][i] ^= second;
        }
        if n < THREE_PRIME {
            for i in 0..W {
                dead[i] |= one[i] & x[i];
                one[i] |= x[i];
            }
        }
        // From the 12th base on, every 4 bases.
        if n >= 11 && (n - 11) % 4 == 0 && dead.iter().fold(!0, |all, &d| all & d) == !0 {
            return None;
        }
    }
    Some(Block { dead, count: c })
}

impl Genome {
    /// Reads FASTA, ignoring case. IUPAC ambiguity codes, `N` and `U` never
    /// match. Setting `cancel` stops with [`PrimerError::Cancelled`].
    pub fn read(mut reader: impl BufRead, cancel: Option<&AtomicBool>) -> Result<Self> {
        let mut builder = Builder {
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
        };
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

    /// Reads a FASTA file, plain or gzip compressed.
    pub fn open(path: &Path, cancel: Option<&AtomicBool>) -> Result<Self> {
        let io = |source| PrimerError::Io {
            path: path.to_path_buf(),
            source,
        };
        let mut file = BufReader::with_capacity(1 << 20, File::open(path).map_err(io)?);
        let gzip = file.fill_buf().map_err(io)?.starts_with(&[0x1f, 0x8b]);
        let read = if gzip {
            let decoder = flate2::bufread::MultiGzDecoder::new(file);
            Self::read(BufReader::with_capacity(1 << 20, decoder), cancel)
        } else {
            Self::read(file, cancel)
        };
        read.map_err(|e| match e {
            PrimerError::Io { source, .. } => io(source),
            other => other,
        })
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
        let strands = [Strand::Plus, Strand::Minus];
        let queries: Vec<[Vec<Step>; 2]> = primers
            .iter()
            .map(|p| strands.map(|s| steps(p, s)))
            .collect();
        let found: Vec<AtomicUsize> = primers.iter().map(|_| AtomicUsize::new(0)).collect();
        let bias = 7 - search.max_mismatches;
        let longest = primers.iter().map(Vec::len).max().unwrap_or(0);
        let blocks = self.len.div_ceil(64).div_ceil(W);
        let parts: Vec<Vec<(usize, Site)>> = (0..blocks.div_ceil(TASK_BLOCKS))
            .into_par_iter()
            .map(|task| {
                check(cancel)?;
                let mut out = Vec::new();
                let mut table: Table = [[[0; W]; 4]; *PRIMER_LEN.end()];
                for block in task * TASK_BLOCKS..blocks.min((task + 1) * TASK_BLOCKS) {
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
                    // No window of a block that is invalid as far as it reads.
                    if bad.iter().all(|&w| w == !0) {
                        continue;
                    }
                    fill(&mut table, &hi, &lo, &bad, longest);
                    for (index, query) in queries.iter().enumerate() {
                        if found[index].load(Ordering::Relaxed) > search.max_sites {
                            continue;
                        }
                        for (strand, steps) in strands.into_iter().zip(query) {
                            let Some(result) = scan(&table, steps, bias) else {
                                continue;
                            };
                            for i in 0..W {
                                let mut alive = !result.dead[i];
                                while alive != 0 {
                                    let bit = alive.trailing_zeros();
                                    alive &= alive - 1;
                                    let start = (first + i) * 64 + bit as usize;
                                    if !self.inside(start, steps.len()) {
                                        continue;
                                    }
                                    let value = |n: usize| ((result.count[n][i] >> bit) & 1) as u8;
                                    let total = value(0) | (value(1) << 1) | (value(2) << 2);
                                    if found[index].fetch_add(1, Ordering::Relaxed)
                                        < search.max_sites
                                    {
                                        out.push((
                                            index,
                                            Site {
                                                start: start as u64,
                                                strand,
                                                mismatches: total - bias,
                                            },
                                        ));
                                    }
                                }
                            }
                        }
                    }
                }
                Ok(out)
            })
            .collect::<Result<_>>()?;
        let mut sites: Vec<Option<Vec<Site>>> = found
            .iter()
            .map(|n| (n.load(Ordering::Relaxed) <= search.max_sites).then(Vec::new))
            .collect();
        for (index, site) in parts.into_iter().flatten() {
            if let Some(list) = &mut sites[index] {
                list.push(site);
            }
        }
        for list in sites.iter_mut().flatten() {
            list.sort_unstable_by_key(|s| (s.start, s.strand));
        }
        Ok(sites)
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
