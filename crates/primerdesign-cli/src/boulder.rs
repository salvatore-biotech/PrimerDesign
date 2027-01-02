//! Boulder-IO: `TAG=value` lines, a record ends with a line `=`.
//!
//! Every record is read on its own: unlike in Primer3, no tag carries over to
//! the next record. Settings that should apply to all records are given on the
//! command line.

use std::collections::BTreeMap;
use std::io::{BufRead, Read};
use std::ops::{Range, RangeInclusive};

use primerdesign_core::{
    Bounds, Chemistry, DesignConfig, Junction, JunctionMode, JunctionRule, PrimerError, Result,
    SeqTarget,
};

/// Longest line accepted.
const MAX_LINE: usize = 16 << 20;
/// Largest input accepted.
pub const MAX_INPUT: usize = 256 << 20;
/// Most tags in one record.
const MAX_TAGS: usize = 1000;

/// The tags of one record.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Record {
    tags: BTreeMap<String, String>,
    /// Why the record cannot be used.
    error: Option<String>,
}

/// A record turned into a design request.
#[derive(Debug, Clone)]
pub struct Request {
    /// Template and annotations, 0-based.
    pub target: SeqTarget,
    /// The command line settings with the record's tags applied.
    pub config: DesignConfig,
    /// Likewise for the chemistry.
    pub chemistry: Chemistry,
    /// `PRIMER_NUM_RETURN`, if given.
    pub num_return: Option<usize>,
    /// `PRIMER_PAIR_MAX_DIFF_TM`, if given.
    pub max_tm_difference: Option<f64>,
    /// Coordinate of the first base in input and output.
    pub first_base: usize,
    /// Tags that were not understood.
    pub unknown: Vec<String>,
}

fn invalid(reason: impl Into<String>) -> PrimerError {
    PrimerError::InvalidParameter {
        name: "Boulder-IO",
        reason: reason.into(),
    }
}

/// Reads one line into `line`, without the newline. `false` at end of input.
pub(crate) fn read_line(reader: &mut impl BufRead, line: &mut Vec<u8>) -> Result<bool> {
    line.clear();
    let read = reader
        .by_ref()
        .take(MAX_LINE as u64 + 1)
        .read_until(b'\n', line)
        .map_err(|source| PrimerError::Io {
            path: "<input>".into(),
            source,
        })?;
    if line.last() == Some(&b'\n') {
        line.pop();
    } else if line.len() > MAX_LINE {
        return Err(invalid("line too long"));
    }
    Ok(read > 0)
}

/// All records of the input. A malformed line spoils its own record only; a
/// missing final `=` is an error for the whole input, which may be truncated.
pub fn parse(mut reader: impl BufRead) -> Result<Vec<Record>> {
    let mut records = Vec::new();
    let mut current = Record::default();
    let mut line = Vec::new();
    let mut total = 0usize;
    while read_line(&mut reader, &mut line)? {
        total += line.len() + 1;
        if total > MAX_INPUT {
            return Err(invalid("input is too large"));
        }
        let text = line.trim_ascii();
        if text.is_empty() {
            continue;
        }
        if text == b"=" {
            records.push(std::mem::take(&mut current));
            continue;
        }
        if current.error.is_none() {
            current.error = current.add(text).err();
        }
    }
    if !current.tags.is_empty() || current.error.is_some() {
        return Err(invalid("the last record has no terminating '='"));
    }
    Ok(records)
}

fn number<T: std::str::FromStr>(tag: &str, value: &str) -> Result<T> {
    value
        .trim_ascii()
        .parse()
        .map_err(|_| invalid(format!("{tag}: {value:?} is not a valid number")))
}

fn finite(tag: &str, value: &str) -> Result<f64> {
    let parsed: f64 = number(tag, value)?;
    if parsed.is_finite() {
        Ok(parsed)
    } else {
        Err(invalid(format!("{tag}: {value:?} is not finite")))
    }
}

/// The blank-separated items of a list, counted before anything is stored.
fn items<'a>(
    what: &'static str,
    value: &'a str,
    max: usize,
) -> Result<impl Iterator<Item = &'a str>> {
    let count = value.split_ascii_whitespace().count();
    if count > max {
        return Err(PrimerError::TooManyIntervals { what, count, max });
    }
    Ok(value.split_ascii_whitespace())
}

/// `start,length` items.
fn intervals(
    what: &'static str,
    value: &str,
    first_base: usize,
    max: usize,
) -> Result<Vec<Range<usize>>> {
    items(what, value, max)?
        .map(|item| {
            let bad = || invalid(format!("{what}: {item:?} is not start,length"));
            let (start, len) = item.split_once(',').ok_or_else(bad)?;
            let start: usize = start.parse().map_err(|_| bad())?;
            let len: usize = len.parse().map_err(|_| bad())?;
            let start = start
                .checked_sub(first_base)
                .ok_or_else(|| invalid(format!("{what}: {item:?} starts before the first base")))?;
            let end = start.checked_add(len).ok_or_else(bad)?;
            Ok(start..end)
        })
        .collect()
}

/// The junctions of `SEQUENCE_OVERLAP_JUNCTION_LIST`. As in Primer3 each value
/// is the index of the base before the junction.
fn junctions(value: &str, first_base: usize, max: usize) -> Result<Vec<Junction>> {
    items("junction", value, max)?
        .map(|item| {
            let before: usize = number("SEQUENCE_OVERLAP_JUNCTION_LIST", item)?;
            let position = before
                .checked_sub(first_base)
                .and_then(|p| p.checked_add(1))
                .ok_or_else(|| invalid(format!("junction {item} is outside the sequence")))?;
            Ok(Junction {
                position,
                intron_len: None,
            })
        })
        .collect()
}

fn product_ranges(value: &str, max: usize) -> Result<Vec<RangeInclusive<usize>>> {
    items("product size", value, max)?
        .map(|item| {
            let (low, high) = item
                .split_once('-')
                .ok_or_else(|| invalid(format!("product size {item:?} is not min-max")))?;
            Ok(number("product size", low)?..=number("product size", high)?)
        })
        .collect()
}

impl Record {
    fn add(&mut self, text: &[u8]) -> std::result::Result<(), String> {
        let text = std::str::from_utf8(text).map_err(|_| "line is not UTF-8")?;
        let (tag, value) = text.split_once('=').ok_or("line without '='")?;
        if tag.is_empty() || self.tags.len() >= MAX_TAGS {
            return Err("bad tag or too many tags".into());
        }
        if self.tags.insert(tag.to_owned(), value.to_owned()).is_some() {
            return Err(format!("tag {tag} given twice"));
        }
        Ok(())
    }

    /// The value of a tag.
    #[must_use]
    pub fn get(&self, tag: &str) -> Option<&str> {
        self.tags.get(tag).map(String::as_str)
    }

    /// Applies this record on top of the command line settings.
    pub fn request(&self, config: &DesignConfig, chemistry: &Chemistry) -> Result<Request> {
        if let Some(error) = &self.error {
            return Err(invalid(error.clone()));
        }
        let mut config = config.clone();
        let mut chemistry = chemistry.clone();
        let mut target = SeqTarget::default();
        let mut num_return = None;
        let mut max_tm_difference = None;
        let mut unknown = Vec::new();
        let (mut min_five_prime, mut min_three_prime) = (None, None);
        let first_base = match self.get("PRIMER_FIRST_BASE_INDEX") {
            Some(v) => number("PRIMER_FIRST_BASE_INDEX", v)?,
            None => 0,
        };
        let max = config.max_intervals;
        let len_bounds: &mut Bounds<usize> = &mut config.primer_len;
        let tm_bounds = &mut config.tm_c;
        for (tag, value) in &self.tags {
            let tag = tag.as_str();
            // An empty value means "not set", as in Primer3 files.
            if value.trim_ascii().is_empty() {
                continue;
            }
            match tag {
                "PRIMER_FIRST_BASE_INDEX" => {}
                "SEQUENCE_ID" => target.id.clone_from(value),
                "SEQUENCE_TEMPLATE" => target.sequence = value.trim_ascii().to_owned(),
                "SEQUENCE_TARGET" => {
                    target.targets = intervals("target", value, first_base, max)?;
                }
                "SEQUENCE_EXCLUDED_REGION" => {
                    target.excluded = intervals("excluded", value, first_base, max)?;
                }
                "SEQUENCE_INTRON_LIST" => {
                    target.introns = intervals("intron", value, first_base, max)?;
                }
                "SEQUENCE_OVERLAP_JUNCTION_LIST" => {
                    target.junctions = junctions(value, first_base, max)?;
                }
                "PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION" => {
                    min_five_prime = Some(number(tag, value)?);
                }
                "PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION" => {
                    min_three_prime = Some(number(tag, value)?);
                }
                "SEQUENCE_INCLUDED_REGION" => {
                    let mut region = intervals("included", value, first_base, 1)?;
                    target.included_region = region.pop();
                }
                "PRIMER_MIN_SIZE" => len_bounds.min = number(tag, value)?,
                "PRIMER_OPT_SIZE" => len_bounds.opt = number(tag, value)?,
                "PRIMER_MAX_SIZE" => len_bounds.max = number(tag, value)?,
                "PRIMER_MIN_TM" => tm_bounds.min = finite(tag, value)?,
                "PRIMER_OPT_TM" => tm_bounds.opt = finite(tag, value)?,
                "PRIMER_MAX_TM" => tm_bounds.max = finite(tag, value)?,
                "PRIMER_MIN_GC" => config.min_gc_percent = finite(tag, value)?,
                "PRIMER_MAX_GC" => config.max_gc_percent = finite(tag, value)?,
                "PRIMER_OPT_GC_PERCENT" => config.opt_gc_percent = finite(tag, value)?,
                "PRIMER_GC_CLAMP" => config.gc_clamp = number(tag, value)?,
                "PRIMER_MAX_POLY_X" => config.max_poly_x = number(tag, value)?,
                "PRIMER_PRODUCT_SIZE_RANGE" => {
                    config.product_size_ranges = product_ranges(value, max)?;
                }
                "PRIMER_NUM_RETURN" => num_return = Some(number(tag, value)?),
                "PRIMER_PAIR_MAX_DIFF_TM" => max_tm_difference = Some(finite(tag, value)?),
                "PRIMER_PICK_INTERNAL_OLIGO" => match number(tag, value)? {
                    0 => config.probe = None,
                    1 => {
                        config.probe.get_or_insert_default();
                    }
                    other => return Err(invalid(format!("{tag}={other} is not 0 or 1"))),
                },
                "PRIMER_SALT_MONOVALENT" => {
                    chemistry.k_mm = finite(tag, value)?;
                    chemistry.na_mm = 0.0;
                }
                "PRIMER_SALT_DIVALENT" => chemistry.mg_mm = finite(tag, value)?,
                "PRIMER_DNTP_CONC" => chemistry.dntp_mm = finite(tag, value)?,
                "PRIMER_DNA_CONC" => chemistry.dna_nm = finite(tag, value)?,
                "PRIMER_DMSO_CONC" => chemistry.dmso_pct = finite(tag, value)?,
                "PRIMER_DMSO_FACTOR" => chemistry.dmso_factor = finite(tag, value)?,
                _ => unknown.push(tag.to_owned()),
            }
        }
        // A list of junctions asks for primers across them; the two minima alone
        // change only a rule asked for elsewhere.
        if !target.junctions.is_empty() {
            config
                .junction_rule
                .get_or_insert_with(|| JunctionRule::new(JunctionMode::Span))
                .mode = JunctionMode::Span;
        }
        if let Some(rule) = &mut config.junction_rule {
            rule.min_five_prime = min_five_prime.unwrap_or(rule.min_five_prime);
            rule.min_three_prime = min_three_prime.unwrap_or(rule.min_three_prime);
        }
        // An optimum the record does not give follows its bounds.
        if self
            .get("PRIMER_OPT_GC_PERCENT")
            .is_none_or(|v| v.trim_ascii().is_empty())
        {
            config.opt_gc_percent = config
                .opt_gc_percent
                .max(config.min_gc_percent)
                .min(config.max_gc_percent);
        }
        if target.sequence.is_empty() {
            return Err(invalid("SEQUENCE_TEMPLATE is missing"));
        }
        Ok(Request {
            target,
            config,
            chemistry,
            num_return,
            max_tm_difference,
            first_base,
            unknown,
        })
    }
}
