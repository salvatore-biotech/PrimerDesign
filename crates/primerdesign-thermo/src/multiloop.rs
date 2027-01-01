//! Multibranch loops: SantaLucia & Hicks (2004), supplementary Table S2.

/// Constant added to every Table S2 entry to get the total multiloop ΔG°37.
pub const MULTILOOP_OFFSET_DG37: f64 = 2.6;

/// Table S2 ΔG°37 (kcal/mol): rows are 3..=7 helices, columns 0..=6 unpaired nt.
pub const MULTILOOP_TABLE_S2: [[f64; 7]; 5] = [
    [2.0, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6],
    [-1.0, -0.4, 0.0, 0.4, 0.8, 1.2, 1.6],
    [2.0, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0],
    [2.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2],
    [2.0, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4],
];

/// Linear form `a + b * unpaired + c * helices` of the total ΔG°37, as needed
/// by the folding recursion. It reproduces Table S2 plus the offset exactly for
/// 3, 5, 6 and 7 helices with at least one unpaired nucleotide; it departs from
/// the table for 4 helices and for loops with no unpaired nucleotide.
pub const MULTILOOP_A_DG37: f64 = 2.4;
/// ΔG°37 per unpaired nucleotide.
pub const MULTILOOP_B_DG37: f64 = 0.2;
/// ΔG°37 per helix, the closing one included.
pub const MULTILOOP_C_DG37: f64 = 0.2;
