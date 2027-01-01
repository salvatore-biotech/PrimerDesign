//! Concrete and IUPAC-degenerate DNA bases.

/// A DNA base; `N` stands for "unknown".
#[repr(u8)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Base {
    /// Adenine.
    A = 0,
    /// Cytosine.
    C = 1,
    /// Guanine.
    G = 2,
    /// Thymine.
    T = 3,
    /// Unknown base.
    N = 4,
}

impl Base {
    /// Parses one ASCII byte (`A C G T N`, any case).
    #[must_use]
    pub const fn from_ascii(byte: u8) -> Option<Self> {
        match byte.to_ascii_uppercase() {
            b'A' => Some(Self::A),
            b'C' => Some(Self::C),
            b'G' => Some(Self::G),
            b'T' => Some(Self::T),
            b'N' => Some(Self::N),
            _ => None,
        }
    }

    /// Watson-Crick complement (`N` stays `N`).
    #[must_use]
    pub const fn complement(self) -> Self {
        match self {
            Self::A => Self::T,
            Self::C => Self::G,
            Self::G => Self::C,
            Self::T => Self::A,
            Self::N => Self::N,
        }
    }
}

/// 4-bit IUPAC code: `A=0b0001`, `C=0b0010`, `G=0b0100`, `T=0b1000`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct IupacBase(u8);

/// IUPAC letters indexed by their 4-bit mask (index 0 is unused).
const LETTERS: [u8; 16] = *b"?ACMGRSVTWYHKDBN";

impl IupacBase {
    /// Parses one ASCII byte, any case. `U` is rejected: templates are DNA.
    #[must_use]
    pub fn from_ascii(byte: u8) -> Option<Self> {
        let upper = byte.to_ascii_uppercase();
        LETTERS
            .iter()
            .skip(1)
            .position(|&l| l == upper)
            .map(|i| Self(i as u8 + 1))
    }

    /// The 4-bit mask (always in `1..=15`).
    #[must_use]
    pub const fn bits(self) -> u8 {
        self.0
    }

    /// Upper-case IUPAC letter.
    #[must_use]
    pub const fn to_ascii(self) -> u8 {
        LETTERS[(self.0 & 0x0f) as usize]
    }

    /// Complement: A<->T and C<->G is a reversal of the four bits.
    #[must_use]
    pub const fn complement(self) -> Self {
        Self(self.0.reverse_bits() >> 4)
    }

    /// Whether `base` is one of the bases this code stands for.
    #[must_use]
    pub const fn matches(self, base: Base) -> bool {
        match base {
            Base::N => self.0 == 0x0f,
            _ => self.0 & (1 << base as u8) != 0,
        }
    }

    /// The single concrete base, if the code is not degenerate.
    #[must_use]
    pub const fn concrete(self) -> Option<Base> {
        match self.0 {
            0b0001 => Some(Base::A),
            0b0010 => Some(Base::C),
            0b0100 => Some(Base::G),
            0b1000 => Some(Base::T),
            _ => None,
        }
    }

    /// Concrete bases covered by this code, in A, C, G, T order.
    pub fn expand(self) -> impl Iterator<Item = Base> {
        [Base::A, Base::C, Base::G, Base::T]
            .into_iter()
            .filter(move |&b| self.matches(b))
    }
}
