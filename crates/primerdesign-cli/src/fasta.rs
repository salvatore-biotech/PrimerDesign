//! FASTA input.

use std::io::BufRead;

use primerdesign_core::{PrimerError, Result};

/// Longest sequence accepted for one record.
pub const MAX_SEQUENCE: usize = 10_000_000;

/// Records `(name, sequence)` of a FASTA text. Text before the first header is
/// an error, and so is a header without sequence.
pub fn parse(reader: impl BufRead) -> Result<Vec<(String, String)>> {
    parse_with_limits(reader, MAX_SEQUENCE, crate::boulder::MAX_INPUT)
}

/// Like [`parse`], with limits for one sequence and for the whole text.
pub fn parse_with_limits(
    mut reader: impl BufRead,
    max_sequence: usize,
    max_total: usize,
) -> Result<Vec<(String, String)>> {
    let mut records: Vec<(String, String)> = Vec::new();
    let mut line = Vec::new();
    let mut total = 0usize;
    while crate::boulder::read_line(&mut reader, &mut line)? {
        total += line.len();
        if total > max_total {
            return Err(invalid("input is too large"));
        }
        let text = line.trim_ascii();
        if text.is_empty() {
            continue;
        }
        if let Some(header) = text.strip_prefix(b">") {
            let name = String::from_utf8_lossy(header.trim_ascii()).into_owned();
            records.push((name, String::new()));
        } else {
            let Some((_, sequence)) = records.last_mut() else {
                return Err(invalid("sequence before the first '>' header"));
            };
            if sequence.len() + text.len() > max_sequence {
                return Err(PrimerError::SequenceTooLong {
                    len: sequence.len() + text.len(),
                    max: max_sequence,
                });
            }
            // Non-ASCII bytes become characters that sequence parsing rejects.
            sequence.extend(
                text.iter()
                    .filter(|b| !b.is_ascii_whitespace())
                    .map(|&b| char::from(b)),
            );
        }
    }
    if records.iter().any(|(_, s)| s.is_empty()) {
        return Err(invalid("a header has no sequence"));
    }
    if records.is_empty() {
        return Err(invalid("no records"));
    }
    Ok(records)
}

fn invalid(reason: &str) -> PrimerError {
    PrimerError::InvalidParameter {
        name: "FASTA",
        reason: reason.into(),
    }
}
