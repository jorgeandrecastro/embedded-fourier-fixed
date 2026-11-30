use crate::math::{isqrt_u64, sat_i32};
use core::ops::{Add, Mul, Neg, Sub};
use embedded_trig_fixed::Fixed;

/// Complex number with Q16.16 components.
///
/// `+`, `-`, `*` and unary `-` saturate instead of overflowing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Complex {
    /// Real part.
    pub re: Fixed,
    /// Imaginary part.
    pub im: Fixed,
}

impl Complex {
    /// 0 + 0i
    pub const ZERO: Complex = Complex {
        re: Fixed::ZERO,
        im: Fixed::ZERO,
    };
    /// 1 + 0i
    pub const ONE: Complex = Complex {
        re: Fixed::ONE,
        im: Fixed::ZERO,
    };
    /// 0 + 1i
    pub const I: Complex = Complex {
        re: Fixed::ZERO,
        im: Fixed::ONE,
    };

    /// Builds a complex number from its parts.
    #[inline]
    pub const fn new(re: Fixed, im: Fixed) -> Self {
        Complex { re, im }
    }

    /// Builds a purely real number.
    #[inline]
    pub const fn from_real(re: Fixed) -> Self {
        Complex {
            re,
            im: Fixed::ZERO,
        }
    }

    /// Complex conjugate.
    #[inline]
    pub fn conj(self) -> Self {
        Complex {
            re: self.re,
            im: -self.im,
        }
    }

    /// Squared modulus as a raw `u64` in Q32 (`re² + im²` of the raw values).
    /// Never overflows. Used internally for comparisons.
    #[inline]
    pub(crate) fn norm_sqr_q32(self) -> u64 {
        let r = self.re.to_raw().unsigned_abs() as u64;
        let i = self.im.to_raw().unsigned_abs() as u64;
        r * r + i * i // <= 2 * (2^31)^2 = 2^63, fits in u64
    }

    /// Squared modulus `re² + im²`, saturated to the Q16.16 range.
    #[inline]
    pub fn norm_sqr(self) -> Fixed {
        let v = (self.norm_sqr_q32() >> 16).min(i32::MAX as u64);
        Fixed::from_raw(v as i32)
    }

    /// Modulus `sqrt(re² + im²)`, computed with an exact integer square root
    /// (no precision loss near the extremes), saturated to the Q16.16 range.
    #[inline]
    pub fn magnitude(self) -> Fixed {
        let m = isqrt_u64(self.norm_sqr_q32());
        Fixed::from_raw(sat_i32(m as i64))
    }
}

impl Add for Complex {
    type Output = Complex;
    #[inline]
    fn add(self, rhs: Complex) -> Complex {
        Complex {
            re: self.re + rhs.re,
            im: self.im + rhs.im,
        }
    }
}

impl Sub for Complex {
    type Output = Complex;
    #[inline]
    fn sub(self, rhs: Complex) -> Complex {
        Complex {
            re: self.re - rhs.re,
            im: self.im - rhs.im,
        }
    }
}

impl Neg for Complex {
    type Output = Complex;
    #[inline]
    fn neg(self) -> Complex {
        Complex {
            re: -self.re,
            im: -self.im,
        }
    }
}

impl Mul for Complex {
    type Output = Complex;
    #[inline]
    fn mul(self, rhs: Complex) -> Complex {
        let (ar, ai) = (self.re.to_raw() as i64, self.im.to_raw() as i64);
        let (br, bi) = (rhs.re.to_raw() as i64, rhs.im.to_raw() as i64);
        let re = (ar * br).saturating_sub(ai * bi).saturating_add(1 << 15) >> 16;
        let im = (ar * bi).saturating_add(ai * br).saturating_add(1 << 15) >> 16;
        Complex {
            re: Fixed::from_raw(sat_i32(re)),
            im: Fixed::from_raw(sat_i32(im)),
        }
    }
}

impl Mul<Fixed> for Complex {
    type Output = Complex;
    #[inline]
    fn mul(self, rhs: Fixed) -> Complex {
        Complex {
            re: self.re * rhs,
            im: self.im * rhs,
        }
    }
}
