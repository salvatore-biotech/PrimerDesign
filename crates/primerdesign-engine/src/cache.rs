//! Bounded cache of duplex checks.

use hashbrown::HashMap;

/// Result of checking two primers against each other: 8 bytes.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct CompactPairEval {
    /// ΔG of the most stable duplex, 0 if none forms.
    pub dg: f32,
    /// Bit 0: any-dimer limit broken; bit 1: 3'-end limit broken; bit 2:
    /// complementarity limit of the quality rules broken.
    pub flags: u32,
}

/// Cache keyed by the two sequence identifiers. When the budget is used up
/// new results are simply not stored: correctness does not depend on it.
#[derive(Debug, Default)]
pub struct PairCache {
    map: HashMap<u64, CompactPairEval>,
    capacity: usize,
}

/// Approximate bytes per entry: key, value and table overhead.
const ENTRY_BYTES: usize = 20;

impl PairCache {
    /// A cache that stays within `bytes`.
    #[must_use]
    pub fn with_budget(bytes: usize) -> Self {
        Self {
            map: HashMap::new(),
            // The table doubles when it grows: keep half in reserve.
            capacity: bytes / (2 * ENTRY_BYTES),
        }
    }

    fn key(left: u32, right: u32) -> u64 {
        (u64::from(left) << 32) | u64::from(right)
    }

    /// The stored result for a pair of sequences.
    #[must_use]
    pub fn get(&self, left: u32, right: u32) -> Option<CompactPairEval> {
        self.map.get(&Self::key(left, right)).copied()
    }

    /// Stores a result if the budget allows.
    pub fn insert(&mut self, left: u32, right: u32, value: CompactPairEval) {
        if self.map.len() < self.capacity {
            self.map.insert(Self::key(left, right), value);
        }
    }

    /// Number of stored results.
    #[must_use]
    pub fn len(&self) -> usize {
        self.map.len()
    }

    /// Whether nothing is stored.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }
}
