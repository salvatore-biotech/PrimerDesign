//! 2-bit encoding of k-mers: A=0, C=1, G=2, T=3, first base most significant.

use primerdesign_core::Base;

/// Longest k-mer that fits one word.
pub const MAX_K: usize = 32;

/// Encodes up to [`MAX_K`] bases; `None` if empty, longer or containing `N`.
#[must_use]
pub fn encode(bases: &[Base]) -> Option<u64> {
    if bases.is_empty() || bases.len() > MAX_K {
        return None;
    }
    bases.iter().try_fold(0u64, |word, &b| {
        (b != Base::N).then_some((word << 2) | b as u64)
    })
}

/// Reverse complement of the `k`-mer in `word`, `1 <= k <= 32`.
#[must_use]
pub fn reverse_complement(word: u64, k: usize) -> u64 {
    let k = k.clamp(1, MAX_K);
    let mut x = !word;
    // Reverse the order of the 32 two-bit groups.
    x = ((x >> 2) & 0x3333_3333_3333_3333) | ((x & 0x3333_3333_3333_3333) << 2);
    x = ((x >> 4) & 0x0f0f_0f0f_0f0f_0f0f) | ((x & 0x0f0f_0f0f_0f0f_0f0f) << 4);
    x = x.swap_bytes();
    x >> (64 - 2 * k)
}

/// The smaller of a k-mer and its reverse complement: the form stored in lists,
/// so that one entry counts both strands.
#[must_use]
pub fn canonical(word: u64, k: usize) -> u64 {
    word.min(reverse_complement(word, k))
}
