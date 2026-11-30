use core::fmt;

/// Errors returned by the fallible functions of this crate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum FourierError {
    /// The buffer length is zero or not a power of two (radix-2 FFT).
    InvalidLength,
    /// Input and output buffers do not have the same length.
    LengthMismatch,
    /// A parameter is out of range (sample rate of 0, target above Nyquist, …).
    InvalidParameter,
}

impl fmt::Display for FourierError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            FourierError::InvalidLength => f.write_str("length must be a non-zero power of two"),
            FourierError::LengthMismatch => f.write_str("buffer lengths do not match"),
            FourierError::InvalidParameter => f.write_str("parameter out of range"),
        }
    }
}
