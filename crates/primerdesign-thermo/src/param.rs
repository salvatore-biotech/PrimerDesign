//! Basic parameter types and physical constants.

/// Gas constant in cal/(mol·K).
pub const GAS_CONSTANT: f64 = 1.9872;
/// 0 °C in Kelvin.
pub const KELVIN_OFFSET: f64 = 273.15;
/// 37 °C in Kelvin.
pub const T37_KELVIN: f64 = 310.15;

/// An enthalpy/entropy increment.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct NnParam {
    /// ΔH° in kcal/mol.
    pub dh: f64,
    /// ΔS° in cal/(mol·K).
    pub ds: f64,
}

impl NnParam {
    /// Creates an increment.
    #[must_use]
    pub const fn new(dh: f64, ds: f64) -> Self {
        Self { dh, ds }
    }

    /// ΔG° in kcal/mol at `temp_k` Kelvin (ΔCp = 0).
    #[must_use]
    pub fn delta_g(self, temp_k: f64) -> f64 {
        self.dh - temp_k * self.ds / 1000.0
    }
}

impl std::ops::Add for NnParam {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.dh + rhs.dh, self.ds + rhs.ds)
    }
}

/// Duplex initiation.
pub const HELIX_INITIATION: NnParam = NnParam::new(0.2, -5.7);
/// Penalty for each duplex end closed by an A·T pair.
pub const TERMINAL_AT: NnParam = NnParam::new(2.2, 6.9);
/// Symmetry correction for self-complementary duplexes.
pub const SYMMETRY_CORRECTION: NnParam = NnParam::new(0.0, -1.4);

/// A table aligned to a 64-byte cache line.
#[repr(align(64))]
pub struct Aligned<T>(pub T);

impl<T> std::ops::Deref for Aligned<T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.0
    }
}
