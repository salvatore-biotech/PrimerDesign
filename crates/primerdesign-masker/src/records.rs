//! The list format, over plain byte slices (no I/O, no `unsafe`).
//!
//! All integers are little endian. A 24-byte header is followed by `count`
//! records of 12 bytes, sorted by strictly increasing word:
//!
//! | bytes | header          | bytes | record                    |
//! |-------|-----------------|-------|---------------------------|
//! | 0..8  | [`MAGIC`]       | 0..8  | canonical k-mer (`u64`)   |
//! | 8..12 | `k` (`u32`)     | 8..12 | frequency (`u32`, `>= 1`) |
//! | 12..16| zero            |       |                           |
//! | 16..24| `count` (`u64`) |       |                           |
//!
//! Records sit at offsets that are not multiples of 8, so fields are read with
//! `from_le_bytes` and never by casting a pointer.

use primerdesign_core::{PrimerError, Result};

use crate::word::{MAX_K, canonical};

/// First eight bytes of a list file, ending with the format version.
pub const MAGIC: [u8; 8] = *b"PDKMER\0\x01";
/// Size of the header in bytes.
pub const HEADER_LEN: usize = 24;
/// Size of one record in bytes.
pub const RECORD_LEN: usize = 12;

pub(crate) fn corrupt(reason: impl Into<String>) -> PrimerError {
    PrimerError::CorruptIndex {
        path: None,
        reason: reason.into(),
    }
}

/// Reads `N` bytes at `at`, if they are there.
fn field<const N: usize>(bytes: &[u8], at: usize) -> Option<[u8; N]> {
    bytes.get(at..at.checked_add(N)?)?.try_into().ok()
}

/// A list whose header and size have been checked.
#[derive(Debug, Clone, Copy)]
pub struct KmerTable<'a> {
    k: usize,
    records: &'a [u8],
}

impl<'a> KmerTable<'a> {
    /// Checks the header and that the size matches it exactly. Record contents
    /// are not scanned: see [`Self::verify`].
    pub fn parse(bytes: &'a [u8]) -> Result<Self> {
        let truncated = || corrupt(format!("{} bytes are shorter than the header", bytes.len()));
        if field::<8>(bytes, 0).ok_or_else(truncated)? != MAGIC {
            return Err(corrupt("not a PrimerDesign k-mer list, or another version"));
        }
        let k = u32::from_le_bytes(field(bytes, 8).ok_or_else(truncated)?);
        let reserved = u32::from_le_bytes(field(bytes, 12).ok_or_else(truncated)?);
        let count = u64::from_le_bytes(field(bytes, 16).ok_or_else(truncated)?);
        if k == 0 || k as usize > MAX_K {
            return Err(corrupt(format!("k = {k} is not within 1..={MAX_K}")));
        }
        if reserved != 0 {
            return Err(corrupt("reserved header field is not zero"));
        }
        let records = bytes.get(HEADER_LEN..).ok_or_else(truncated)?;
        let expected = usize::try_from(count)
            .ok()
            .and_then(|n| n.checked_mul(RECORD_LEN));
        if expected != Some(records.len()) {
            return Err(corrupt(format!(
                "header announces {count} records, file holds {} bytes of records",
                records.len()
            )));
        }
        Ok(Self {
            k: k as usize,
            records,
        })
    }

    /// Word length of the list.
    #[must_use]
    pub fn k(&self) -> usize {
        self.k
    }

    /// Number of records.
    #[must_use]
    pub fn len(&self) -> usize {
        self.records.len() / RECORD_LEN
    }

    /// Whether the list holds no record.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.records.is_empty()
    }

    /// Record `index` as `(word, frequency)`.
    #[must_use]
    pub fn record(&self, index: usize) -> Option<(u64, u32)> {
        let at = index.checked_mul(RECORD_LEN)?;
        let word = u64::from_le_bytes(field(self.records, at)?);
        let count = u32::from_le_bytes(field(self.records, at.checked_add(8)?)?);
        Some((word, count))
    }

    /// Frequency of a k-mer given in either orientation; `None` if not listed.
    #[must_use]
    pub fn frequency(&self, word: u64) -> Option<u32> {
        if self.k < MAX_K && word >> (2 * self.k) != 0 {
            return None;
        }
        let target = canonical(word, self.k);
        let (mut low, mut high) = (0, self.len());
        while low < high {
            let middle = low + (high - low) / 2;
            let (found, count) = self.record(middle)?;
            match found.cmp(&target) {
                std::cmp::Ordering::Less => low = middle + 1,
                std::cmp::Ordering::Greater => high = middle,
                std::cmp::Ordering::Equal => return Some(count),
            }
        }
        None
    }

    /// Full scan: order, word range, canonical form and non-zero frequencies.
    /// A list that fails still cannot cause a crash, only wrong look-ups.
    pub fn verify(&self) -> Result<()> {
        let mut previous = None;
        for index in 0..self.len() {
            let Some((word, count)) = self.record(index) else {
                return Err(corrupt(format!("record {index} is unreadable")));
            };
            let problem = if self.k < MAX_K && word >> (2 * self.k) != 0 {
                "word longer than k"
            } else if previous.is_some_and(|p| p >= word) {
                "words not strictly increasing"
            } else if canonical(word, self.k) != word {
                "word not in canonical orientation"
            } else if count == 0 {
                "zero frequency"
            } else {
                previous = Some(word);
                continue;
            };
            return Err(corrupt(format!("record {index}: {problem}")));
        }
        Ok(())
    }
}

/// The header of a list of `count` records.
pub(crate) fn header(k: usize, count: usize) -> [u8; HEADER_LEN] {
    let mut out = [0; HEADER_LEN];
    out[..8].copy_from_slice(&MAGIC);
    out[8..12].copy_from_slice(&(k as u32).to_le_bytes());
    out[16..].copy_from_slice(&(count as u64).to_le_bytes());
    out
}

#[cfg(test)]
mod tests {
    //! Pure slice logic: these run under `cargo miri test`.
    use super::*;
    use crate::word::{encode, reverse_complement};
    use primerdesign_core::Base;

    fn bytes(k: usize, records: &[(u64, u32)]) -> Vec<u8> {
        let mut out = header(k, records.len()).to_vec();
        for &(word, count) in records {
            out.extend_from_slice(&word.to_le_bytes());
            out.extend_from_slice(&count.to_le_bytes());
        }
        out
    }

    fn sample() -> Vec<(u64, u32)> {
        // AAAA, AAAC, AAAG, AAAT, AACA: all canonical 4-mers.
        (0..5).map(|w| (w, 100 + w as u32)).collect()
    }

    // F19: 12-byte records put odd indices at offsets that are 4 mod 8.
    #[test]
    fn odd_records_are_read_at_unaligned_offsets() {
        let data = bytes(4, &sample());
        // Shift the whole file to every alignment.
        for shift in 0..8 {
            let mut buffer = vec![0; shift];
            buffer.extend_from_slice(&data);
            let table = KmerTable::parse(&buffer[shift..]).unwrap();
            table.verify().unwrap();
            for (index, &expected) in sample().iter().enumerate() {
                assert_eq!(table.record(index), Some(expected), "{shift} {index}");
                assert_eq!(table.frequency(expected.0), Some(expected.1));
            }
            assert_eq!(table.record(5), None);
            assert_eq!(table.record(usize::MAX), None);
            assert_eq!(table.frequency(77), None);
            // Longer than k: not a truncated match.
            assert_eq!(table.frequency((1 << 8) | 1), None);
        }
    }

    #[test]
    fn either_orientation_finds_the_entry() {
        let word = encode(&[Base::A, Base::A, Base::A, Base::C]).unwrap();
        let data = bytes(4, &sample());
        let table = KmerTable::parse(&data).unwrap();
        assert_eq!(table.frequency(reverse_complement(word, 4)), Some(101));
    }

    #[test]
    fn every_truncation_and_extension_is_rejected() {
        let data = bytes(4, &sample());
        for len in 0..data.len() {
            assert!(KmerTable::parse(&data[..len]).is_err(), "{len}");
        }
        let mut longer = data;
        longer.push(0);
        assert!(KmerTable::parse(&longer).is_err());
    }

    #[test]
    fn bad_headers_are_rejected() {
        let good = bytes(4, &sample());
        for (at, value) in [
            (0, b'X'),
            (7, 2),
            (8, 0),
            (8, 33),
            (12, 1),
            (16, 4),
            (23, 0xff),
        ] {
            let mut data = good.clone();
            data[at] = value;
            assert!(KmerTable::parse(&data).is_err(), "byte {at}");
        }
    }

    #[test]
    fn verify_reports_bad_records() {
        for bad in [
            vec![(2, 1), (1, 1)],
            vec![(1, 1), (1, 1)],
            vec![(1, 0)],
            vec![(256, 1)],
            vec![(255, 1)], // TTTT: canonical form is AAAA
        ] {
            let data = bytes(4, &bad);
            assert!(
                KmerTable::parse(&data).unwrap().verify().is_err(),
                "{bad:?}"
            );
        }
    }
}
